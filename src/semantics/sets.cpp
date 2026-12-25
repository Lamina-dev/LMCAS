#include <lmcas/sets.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>

#include "core/expression_internal.hpp"
#include "equations/inequalities_internal.hpp"
#include "real_order.hpp"
#include "number_domains.hpp"
#include "internal.hpp"
#include "relations_internal.hpp"
#include "scope.hpp"
#include "tasks_internal.hpp"

namespace lmcas::sets {
namespace {
using detail::Execution;
using detail::Kind;
using semantics::Property;
using semantics::Verdict;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
struct Unproved {};

struct Span {
    Expression lower, upper;
    IntervalClosure closure;
    // Borrows the checked input graph until publication; edited spans clear it.
    const Expression *original;
};

class Work {
public:
    explicit Work(Context &context) : execution(context) { take(execution.step()); }
    Context &context() { return execution.context(); }
    void step() { take(execution.step()); }
    void storage(std::size_t count) {
        if (count == std::numeric_limits<std::size_t>::max())
            throw Failure{ErrorCode::ResourceLimit, "interval count overflow"};
        take(execution.terms(count));
        take(execution.nodes(count + 1));
    }
    void check(const Expression &set) {
        step();
        take(detail::measure(set, execution));
        if (!set.shape() || (set.kind() == Kind::Piecewise && set.shape()->kind == ShapeKind::Set))
            throw Unproved{};
        if (set.kind() != Kind::Interval && set.kind() != Kind::IntervalUnion)
            throw Failure{ErrorCode::InvalidArgument, "interval task requires an interval or interval union"};
    }
    void defined(const Expression &set) {
        const auto verdict = take(semantics::query(set, Property::Defined, context())).verdict();
        if (verdict == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "interval has an undefined or non-real endpoint"};
        if (verdict == Verdict::Undetermined) throw Unproved{};
    }
    int compare(const Expression &a, const Expression &b) {
        auto result = take(detail::compare_real_values(a, b, execution));
        if (!result) throw Unproved{};
        return *result;
    }
    Expression preferred(const Expression &a, const Expression &b) {
        return take(detail::structural_compare(a, b, execution)) <= 0 ? a : b;
    }
    Expression infinity_value(bool positive) {
        auto &cached = positive ? positive_infinity : negative_infinity;
        if (!cached) cached = take(infinity(positive ? InfinitySign::Positive : InfinitySign::Negative, context()));
        return *cached;
    }
    bool nonempty(const Span &span) {
        const auto order = compare(span.lower, span.upper);
        return order < 0 || (order == 0 && span.closure.lower_closed && span.closure.upper_closed);
    }
    template<class F> bool any_interval(const Expression &set, F &&predicate) {
        bool unknown = false;
        const auto matches = [&](const Expression &item) {
            step();
            try { return predicate(item); }
            catch (const Unproved &) { unknown = true; return false; }
        };
        if (set.kind() == Kind::Interval) {
            if (matches(set)) return true;
        } else {
            for (const auto &item : detail::compound(*detail::ExpressionAccess::get(set))->children)
                if (matches(item)) return true;
        }
        if (unknown) throw Unproved{};
        return false;
    }
    void append(std::vector<Span> &output, Span span) {
        step();
        if (!nonempty(span)) return;
        storage(output.size() + 1);
        output.push_back(std::move(span));
    }
    std::vector<Span> read(const Expression &set) {
        check(set);
        defined(set);
        const auto count = set.kind() == Kind::Interval ? 1 : set.child_count();
        storage(count);
        std::vector<Span> result;
        result.reserve(count);
        const auto add = [&](const Expression &interval) {
            step();
            const auto &children = detail::compound(*detail::ExpressionAccess::get(interval))->children;
            append(result, {children[0], children[1], *interval.interval_closure(), &interval});
        };
        if (set.kind() == Kind::Interval) add(set);
        else for (const auto &interval : detail::compound(*detail::ExpressionAccess::get(set))->children) add(interval);
        normalize_spans(result);
        return result;
    }
    void normalize_spans(std::vector<Span> &spans) {
        const auto less = [&](const Span &a, const Span &b) {
            step();
            if (const auto order = compare(a.lower, b.lower)) return order < 0;
            if (a.closure.lower_closed != b.closure.lower_closed) return a.closure.lower_closed;
            if (const auto order = compare(a.upper, b.upper)) return order < 0;
            if (a.closure.upper_closed != b.closure.upper_closed) return a.closure.upper_closed;
            if (const auto order = take(detail::structural_compare(a.lower, b.lower, execution))) return order < 0;
            return take(detail::structural_compare(a.upper, b.upper, execution)) < 0;
        };
        if (!std::is_sorted(spans.begin(), spans.end(), less)) std::sort(spans.begin(), spans.end(), less);
        std::size_t count = 0;
        for (std::size_t i = 0; i < spans.size(); ++i) {
            step();
            if (count) {
                auto &previous = spans[count - 1];
                const auto touching = compare(spans[i].lower, previous.upper);
                if (touching < 0 || (touching == 0 &&
                    (previous.closure.upper_closed || spans[i].closure.lower_closed))) {
                    if (compare(previous.lower, spans[i].lower) == 0)
                        assign(previous, true, preferred(previous.lower, spans[i].lower),
                               previous.closure.lower_closed || spans[i].closure.lower_closed);
                    const auto upper = compare(previous.upper, spans[i].upper);
                    if (upper < 0) assign(previous, false, spans[i].upper, spans[i].closure.upper_closed);
                    else if (upper == 0)
                        assign(previous, false, preferred(previous.upper, spans[i].upper),
                               previous.closure.upper_closed || spans[i].closure.upper_closed);
                    continue;
                }
            }
            if (count != i) spans[count] = std::move(spans[i]);
            ++count;
        }
        spans.erase(spans.begin() + static_cast<std::ptrdiff_t>(count), spans.end());
    }
    Expression publish(std::vector<Span> spans, const Expression *original = nullptr) {
        if (original && original->kind() == Kind::IntervalUnion && original->child_count() == spans.size()) {
            const auto &children = detail::compound(*detail::ExpressionAccess::get(*original))->children;
            bool unchanged = true;
            for (std::size_t i = 0; i < spans.size(); ++i) {
                step();
                if (spans[i].original != &children[i]) { unchanged = false; break; }
            }
            if (unchanged) return *original;
        }
        storage(spans.size());
        std::vector<Expression> children;
        children.reserve(spans.size());
        for (auto &span : spans) {
            step();
            if (span.original) children.push_back(*span.original);
            else children.push_back(take(detail::checked_compound(Kind::Interval,
                {std::move(span.lower), std::move(span.upper)}, 0, 0, 0, execution, span.closure)));
        }
        return take(detail::checked_compound(Kind::IntervalUnion, std::move(children), 0, 0, 0, execution));
    }
    Span gap(const std::vector<Span> &spans, std::size_t index) {
        step();
        return {index ? spans[index - 1].upper : infinity_value(false),
                index < spans.size() ? spans[index].lower : infinity_value(true),
                {index != 0 && !spans[index - 1].closure.upper_closed,
                 index < spans.size() && !spans[index].closure.lower_closed}, nullptr};
    }
    template<class F> bool visit_intersection(const std::vector<Span> &left, const std::vector<Span> &right,
                                              bool complement_right, F &&emit) {
        std::size_t a = 0, b = 0;
        const auto count = right.size() + static_cast<std::size_t>(complement_right);
        std::optional<Span> current;
        while (a < left.size() && b < count) {
            step();
            if (!current) {
                current = complement_right ? gap(right, b) : right[b];
                if (!nonempty(*current)) { current.reset(); ++b; continue; }
            }
            const auto &x = left[a], &y = *current;
            const auto lower = compare(x.lower, y.lower), upper = compare(x.upper, y.upper);
            Span candidate = x;
            if (lower <= 0)
                assign(candidate, true, lower < 0 ? y.lower : preferred(x.lower, y.lower),
                    lower < 0 ? y.closure.lower_closed : x.closure.lower_closed && y.closure.lower_closed);
            if (upper >= 0)
                assign(candidate, false, upper > 0 ? y.upper : preferred(x.upper, y.upper),
                    upper > 0 ? y.closure.upper_closed : x.closure.upper_closed && y.closure.upper_closed);
            if (nonempty(candidate) && !emit(std::move(candidate))) return false;
            if (upper <= 0) ++a;
            if (upper >= 0) { ++b; current.reset(); }
        }
        return true;
    }
    std::vector<Span> intersection(const std::vector<Span> &left, const std::vector<Span> &right,
                                   bool complement_right = false) {
        std::vector<Span> result;
        visit_intersection(left, right, complement_right, [&](Span span) {
            storage(result.size() + 1);
            result.push_back(std::move(span));
            return true;
        });
        return result;
    }
    Execution execution;
private:
    void assign(Span &span, bool lower, Expression value, bool closed) {
        auto &endpoint = lower ? span.lower : span.upper;
        auto &closure = lower ? span.closure.lower_closed : span.closure.upper_closed;
        if (closure == closed && take(detail::structural_equal(endpoint, value, execution))) return;
        endpoint = std::move(value);
        closure = closed;
        span.original = nullptr;
    }
    std::optional<Expression> negative_infinity, positive_infinity;
};

template<class F> Outcome<std::optional<Expression>> computed(Context &context, F &&operation) {
    return detail::guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            Work work(context);
            return std::optional<Expression>{operation(work)};
        } catch (const Unproved &) { return std::optional<Expression>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
template<class F> Outcome<semantics::Proof> proved(Context &context, F &&operation) {
    return detail::guarded([&]() -> Outcome<semantics::Proof> {
        try {
            Work work(context);
            return semantics::detail::SemanticAccess::proof(operation(work) ? Verdict::Proven : Verdict::Disproven);
        } catch (const Unproved &) { return semantics::detail::SemanticAccess::proof(Verdict::Undetermined); }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace

Outcome<Expression> number_domain(NumberDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::make_compound(Kind::NumberDomain, {}, 0, 0, 0, execution, domain);
    });
}

Outcome<Expression> interval(Expression lower, Expression upper, bool lower_closed, bool upper_closed,
                             Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::checked_compound(Kind::Interval, {std::move(lower), std::move(upper)},
            0, 0, 0, execution, IntervalClosure{lower_closed, upper_closed});
    });
}
Outcome<Expression> interval_union(std::vector<Expression> intervals, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Work work(context);
            std::size_t count = 0;
            bool nested = false;
            for (const auto &part : intervals) {
                work.check(part);
                const auto size = part.kind() == Kind::Interval ? 1 : part.child_count();
                if (size > std::numeric_limits<std::size_t>::max() - count)
                    throw Failure{ErrorCode::ResourceLimit, "interval count overflow"};
                count += size;
                nested = nested || part.kind() == Kind::IntervalUnion;
            }
            work.storage(count);
            if (nested) {
                std::vector<Expression> flat;
                flat.reserve(count);
                for (auto &part : intervals) {
                    work.step();
                    if (part.kind() == Kind::Interval) flat.push_back(std::move(part));
                    else for (const auto &child : detail::compound(*detail::ExpressionAccess::get(part))->children) {
                        work.step();
                        flat.push_back(child);
                    }
                }
                intervals = std::move(flat);
            }
            return detail::checked_compound(Kind::IntervalUnion, std::move(intervals), 0, 0, 0, work.execution);
        } catch (const Unproved &) {
            return Failure{ErrorCode::InvalidArgument, "interval union requires explicit intervals"};
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::optional<Expression>> normalize(Expression set, Context &context) {
    return computed(context, [&](Work &work) {
        take(detail::measure(set, work.execution));
        if (set.kind() == Kind::FiniteSet || set.kind() == Kind::NumberDomain) return set;
        if (set.kind() != Kind::SetBuilder) return work.publish(work.read(set), &set);
        detail::Recursion recursion(work.execution);
        if (!recursion) throw recursion.error();
        const auto &args = detail::compound(*detail::ExpressionAccess::get(set))->children;
        const auto &variable = *detail::binding_variable(set);
        auto domain = args[1];
        if (domain.kind() == Kind::SetBuilder) {
            auto normalized = take(normalize(domain, context));
            if (!normalized) throw Unproved{};
            domain = std::move(*normalized);
        }
        if (domain.kind() != Kind::FiniteSet) {
            if (domain.number_domain() == NumberDomain::Reals || domain.kind() == Kind::Interval ||
                domain.kind() == Kind::IntervalUnion) {
                auto region = take(solve::inequality_detail::real_builder(set, context));
                if (region) return std::move(*region);
            }
            detail::AssumptionScope scope(context, variable, BindingDomain::Value);
            const auto truth = take(detail::predicate_truth(args[0], context));
            if (truth == Verdict::Proven) return domain;
            if (truth == Verdict::Disproven) return take(collections::finite_set({}, context));
            throw Unproved{};
        }
        std::vector<Expression> elements;
        work.storage(domain.child_count());
        elements.reserve(domain.child_count());
        for (const auto &element : detail::compound(*detail::ExpressionAccess::get(domain))->children) {
            work.step();
            const auto predicate = take(substitute(args[0], take(rule(variable, element, context)), context));
            const auto truth = take(detail::predicate_truth(predicate, context));
            if (truth == Verdict::Undetermined) throw Unproved{};
            if (truth == Verdict::Proven) elements.push_back(element);
        }
        return take(collections::finite_set(std::move(elements), context));
    });
}
Outcome<std::optional<Expression>> unite(Expression left, Expression right, Context &context) {
    return computed(context, [&](Work &work) {
        work.check(left); work.check(right);
        auto a = work.read(left), b = work.read(right);
        if (b.size() > std::numeric_limits<std::size_t>::max() - a.size())
            throw Failure{ErrorCode::ResourceLimit, "interval count overflow"};
        work.storage(a.size() + b.size());
        a.reserve(a.size() + b.size());
        for (auto &span : b) { work.step(); a.push_back(std::move(span)); }
        work.normalize_spans(a);
        return work.publish(std::move(a));
    });
}
Outcome<std::optional<Expression>> intersect(Expression left, Expression right, Context &context) {
    return computed(context, [&](Work &work) {
        work.check(left); work.check(right);
        const auto a = work.read(left), b = work.read(right);
        return work.publish(work.intersection(a, b));
    });
}
Outcome<std::optional<Expression>> difference(Expression left, Expression right, Context &context) {
    return computed(context, [&](Work &work) {
        work.check(left); work.check(right);
        const auto a = work.read(left), b = work.read(right);
        return work.publish(work.intersection(a, b, true));
    });
}
Outcome<std::optional<Expression>> symmetric_difference(Expression left, Expression right, Context &context) {
    return computed(context, [&](Work &work) {
        work.check(left); work.check(right);
        const auto a = work.read(left), b = work.read(right);
        auto result = work.intersection(a, b, true), other = work.intersection(b, a, true);
        if (other.size() > std::numeric_limits<std::size_t>::max() - result.size())
            throw Failure{ErrorCode::ResourceLimit, "interval count overflow"};
        work.storage(result.size() + other.size());
        result.reserve(result.size() + other.size());
        for (auto &span : other) { work.step(); result.push_back(std::move(span)); }
        work.normalize_spans(result);
        return work.publish(std::move(result));
    });
}
Outcome<std::optional<Expression>> complement(Expression set, Context &context) {
    return computed(context, [&](Work &work) {
        const auto spans = work.read(set);
        std::vector<Span> result;
        work.storage(spans.size() + 1);
        result.reserve(spans.size() + 1);
        for (std::size_t i = 0; i <= spans.size(); ++i) work.append(result, work.gap(spans, i));
        return work.publish(std::move(result));
    });
}
Outcome<semantics::Proof> contains(Expression set, Expression value, Context &context) {
    if (set && set.kind() == Kind::FiniteSet) {
        auto predicate = relations::membership(std::move(value), std::move(set), context);
        if (!predicate) return predicate.error();
        return relations::truth(std::move(predicate).value(), context);
    }
    return proved(context, [&](Work &work) {
        take(detail::measure(set, work.execution));
        take(detail::measure(value, work.execution));
        if (set.kind() == Kind::SetBuilder) {
            detail::Recursion recursion(work.execution);
            if (!recursion) throw recursion.error();
            const auto &args = detail::compound(*detail::ExpressionAccess::get(set))->children;
            const auto member = take(contains(args[1], value, context)).verdict();
            if (member == Verdict::Disproven) return false;
            if (member == Verdict::Undetermined) throw Unproved{};
            const auto predicate = take(substitute(args[0],
                take(rule(*detail::binding_variable(set), value, context)), context));
            const auto truth = take(detail::predicate_truth(predicate, context));
            if (truth == Verdict::Undetermined) throw Unproved{};
            return truth == Verdict::Proven;
        }
        if (set && set.kind() == Kind::NumberDomain) {
            take(detail::measure(set, work.execution));
            const auto proof = take(detail::number_domain_contains(*set.number_domain(), value, work.execution));
            if (proof.verdict() == Verdict::Undetermined) throw Unproved{};
            return proof.verdict() == Verdict::Proven;
        }
        work.check(set);
        take(detail::measure(value, work.execution));
        work.defined(set);
        const auto real = take(semantics::query(value, Property::ExtendedReal, context)).verdict();
        if (real == Verdict::Disproven) throw Failure{ErrorCode::Domain, "interval membership requires a real scalar"};
        if (real == Verdict::Undetermined) throw Unproved{};
        if (take(semantics::query(value, Property::Finite, context)).verdict() == Verdict::Disproven) return false;
        return work.any_interval(set, [&](const Expression &item) {
            const auto &children = detail::compound(*detail::ExpressionAccess::get(item))->children;
            const auto closure = *item.interval_closure();
            const auto lower = take(detail::ordered_relation_truth(value, children[0],
                closure.lower_closed ? RelationOp::GreaterEqual : RelationOp::Greater, context));
            if (lower == Verdict::Disproven) return false;
            const auto upper = take(detail::ordered_relation_truth(value, children[1],
                closure.upper_closed ? RelationOp::LessEqual : RelationOp::Less, context));
            if (upper == Verdict::Disproven) return false;
            if (lower == Verdict::Undetermined || upper == Verdict::Undetermined) throw Unproved{};
            return true;
        });
    });
}
Outcome<semantics::Proof> subset(Expression left, Expression right, Context &context) {
    return proved(context, [&](Work &work) {
        take(detail::measure(left, work.execution));
        take(detail::measure(right, work.execution));
        if (left.kind() == Kind::FiniteSet && !right.number_domain()) {
            bool unknown = false;
            for (const auto &member : detail::compound(*detail::ExpressionAccess::get(left))->children) {
                const auto match = take(contains(right, member, context)).verdict();
                if (match == Verdict::Disproven) return false;
                unknown = unknown || match == Verdict::Undetermined;
            }
            if (unknown) throw Unproved{};
            return true;
        }
        if (const auto domain = right.number_domain()) {
            if (const auto source = left.number_domain())
                return *source == *domain || *domain == NumberDomain::Expressions ||
                    (*source != NumberDomain::Expressions &&
                     (*domain == NumberDomain::NumericExpressions || *source <= *domain));
            if (left.kind() == Kind::Interval || left.kind() == Kind::IntervalUnion) {
                work.defined(left);
                if (*domain >= NumberDomain::Reals) return true;
                return !work.any_interval(left, [&](const Expression &item) {
                    const auto &bounds = detail::compound(*detail::ExpressionAccess::get(item))->children;
                    const auto order = work.compare(bounds[0], bounds[1]);
                    const auto closure = *item.interval_closure();
                    if (order > 0 || (order == 0 && !(closure.lower_closed && closure.upper_closed)))
                        return false;
                    // Every nondegenerate real interval contains irrational values.
                    if (order < 0) return true;
                    const auto proof = take(detail::number_domain_contains(*domain, bounds[0], work.execution));
                    if (proof.verdict() == Verdict::Undetermined) throw Unproved{};
                    return proof.verdict() == Verdict::Disproven;
                });
            }
            if (left.kind() == Kind::SetBuilder) {
                detail::Recursion recursion(work.execution);
                if (!recursion) throw recursion.error();
                const auto &parts = detail::compound(*detail::ExpressionAccess::get(left))->children;
                const auto inherited = take(subset(parts[1], right, context)).verdict();
                if (inherited == Verdict::Proven) return true;
                const auto normalized = take(normalize(left, context));
                if (!normalized) throw Unproved{};
                const auto proof = take(subset(*normalized, right, context)).verdict();
                if (proof == Verdict::Undetermined) throw Unproved{};
                return proof == Verdict::Proven;
            }
            if (left.kind() != Kind::FiniteSet) {
                if (!left.shape() || left.shape()->kind == ShapeKind::Set) throw Unproved{};
                throw Failure{ErrorCode::InvalidArgument, "number-domain subset requires a domain, finite set, set builder, or real interval set"};
            }
            bool unknown = false;
            for (const auto &member : detail::compound(*detail::ExpressionAccess::get(left))->children) {
                const auto proof = take(detail::number_domain_contains(*domain, member, work.execution));
                if (proof.verdict() == Verdict::Disproven) return false;
                unknown = unknown || proof.verdict() == Verdict::Undetermined;
            }
            if (unknown) throw Unproved{};
            return true;
        }
        work.check(left); work.check(right);
        const auto a = work.read(left), b = work.read(right);
        return work.visit_intersection(a, b, true, [](Span) { return false; });
    });
}
Outcome<semantics::Proof> is_empty(Expression set, Context &context) {
    return proved(context, [&](Work &work) {
        take(detail::measure(set, work.execution));
        if (set.kind() == Kind::FiniteSet) return set.child_count() == 0;
        if (set.kind() == Kind::SetBuilder) {
            detail::Recursion recursion(work.execution);
            if (!recursion) throw recursion.error();
            const auto normalized = take(normalize(set, context));
            if (!normalized) throw Unproved{};
            const auto proof = take(is_empty(*normalized, context)).verdict();
            if (proof == Verdict::Undetermined) throw Unproved{};
            return proof == Verdict::Proven;
        }
        if (set && set.kind() == Kind::NumberDomain) {
            take(detail::measure(set, work.execution));
            return false;
        }
        work.check(set);
        work.defined(set);
        return !work.any_interval(set, [&](const Expression &item) {
            const auto &children = detail::compound(*detail::ExpressionAccess::get(item))->children;
            const auto order = work.compare(children[0], children[1]);
            const auto closure = *item.interval_closure();
            return order < 0 || (order == 0 && closure.lower_closed && closure.upper_closed);
        });
    });
}
Outcome<semantics::Proof> is_entire_line(Expression set, Context &context) {
    return proved(context, [&](Work &work) {
        if (set && set.kind() == Kind::NumberDomain) {
            take(detail::measure(set, work.execution));
            return *set.number_domain() == NumberDomain::Reals;
        }
        const auto spans = work.read(set);
        return spans.size() == 1 && work.compare(spans[0].lower, work.infinity_value(false)) == 0 &&
               work.compare(spans[0].upper, work.infinity_value(true)) == 0;
    });
}
} // namespace lmcas::sets
