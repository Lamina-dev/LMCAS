#include "inequalities_internal.hpp"
#include <lmcas/extrema.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/solve.hpp>

#include "algebra/rational_projection.hpp"
#include "semantics/real_order.hpp"

namespace lmcas::solve {
namespace {
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::Fraction;
using algebra::polynomial_detail::RationalProjection;
using algebra::polynomial_detail::take;
using inequality_detail::entire_line;
using inequality_detail::resolved;
using inequality_detail::satisfies;
using Kind = ExpressionKind;
using Relation = InequalityRelation;

Relation reversed(Relation relation) {
    switch (relation) {
    case Relation::Greater: return Relation::Less;
    case Relation::GreaterEqual: return Relation::LessEqual;
    case Relation::Less: return Relation::Greater;
    case Relation::LessEqual: return Relation::GreaterEqual;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid inequality relation"};
}

struct Event {
    Expression value;
    bool flip;
    bool zero;
    bool hole;
};

class RationalWork : public RationalProjection {
public:
    using RationalProjection::RationalProjection;

    Expression solution(Fraction fraction, InequalityRelation relation) {
        std::vector<Event> events;
        bool numerator_hole = false;
        for (auto &hole : holes_) {
            work_.step();
            if (identical(hole, fraction.denominator)) continue;
            if (identical(hole, fraction.numerator)) numerator_hole = true;
            else roots(std::move(hole), false, true, false, events);
        }
        int sign = fraction.numerator.empty() ? 0 :
            (fraction.numerator.back().number_properties()->signbit ==
             fraction.denominator.back().number_properties()->signbit ? 1 : -1);
        roots(std::move(fraction.numerator), true, numerator_hole, true, events);
        roots(std::move(fraction.denominator), false, true, true, events);
        std::sort(events.begin(), events.end(), [&](const Event &left, const Event &right) {
            work_.step();
            return take(numeric_compare(left.value, right.value, work_.context())) < 0;
        });
        std::size_t count = 0;
        for (std::size_t i = 0; i < events.size(); ++i) {
            work_.step();
            if (count && take(numeric_compare(events[count - 1].value, events[i].value, work_.context())) == 0) {
                auto &previous = events[count - 1];
                previous.flip = previous.flip != events[i].flip;
                previous.zero = previous.zero || events[i].zero;
                previous.hole = previous.hole || events[i].hole;
            } else {
                if (count != i) events[count] = std::move(events[i]);
                ++count;
            }
        }
        events.erase(events.begin() + static_cast<std::ptrdiff_t>(count), events.end());

        const auto negative_infinity = take(infinity(InfinitySign::Negative, work_.context()));
        auto upper = take(infinity(InfinitySign::Positive, work_.context()));
        std::vector<Expression> intervals;
        const auto append = [&](Expression lower, Expression upper, bool closed) {
            work_.storage(work_.sum(intervals.size(), 1));
            intervals.push_back(take(sets::interval(std::move(lower), std::move(upper),
                closed, closed, work_.context())));
        };
        for (std::size_t i = events.size(); i != 0; --i) {
            work_.step();
            const auto &event = events[i - 1];
            if (satisfies(sign, relation)) append(event.value, upper, false);
            if (!event.hole && (event.zero || !sign) && satisfies(0, relation))
                append(event.value, event.value, true);
            if (event.flip) sign = -sign;
            upper = event.value;
        }
        if (satisfies(sign, relation)) append(negative_infinity, std::move(upper), false);
        auto result = resolved(take(sets::normalize(take(sets::interval_union(std::move(intervals), work_.context())),
            work_.context())));
        work_.measure_output(result);
        return result;
    }

private:
    void roots(Coefficients coefficients, bool zero, bool hole, bool changes_sign,
               std::vector<Event> &events) {
        if (coefficients.size() < 2) return;
        auto points = work_.roots(std::move(coefficients), RootDomain::Real);
        work_.storage(work_.sum(events.size(), points.size()));
        for (auto &root : points) {
            work_.step();
            const bool flip = changes_sign && algebra::polynomial_detail::changes_sign_at(root);
            events.push_back({std::move(root.value), flip, zero, hole});
        }
    }
};

Outcome<std::optional<std::vector<FloorCell>>> step_cells(
    Expression formula, Expression variable, Context &context, Expression *shift);

class RealWork {
public:
    RealWork(PolynomialWork &work, detail::Execution &execution)
        : work_(work), execution_(execution), context_(work.context()) {}

    std::optional<Expression> find(const Expression &value, Function function) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (value.binding_scope()) return {};
        if (value.function() == function) return value;
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (auto result = find(take(value.child(i)), function)) return result;
        return {};
    }

    Expression solve(const Expression &value, Relation relation, const Expression &domain) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (auto answer = rational(value, relation)) return intersection(domain, *answer);
        work_.exact_tree(value);
        if (const auto sign = find(value, Function::Sign)) {
            const auto argument = take(sign->child(0));
            std::vector<Expression> pieces;
            for (int n : {-1, 0, 1}) {
                auto guard = restrict(domain, argument, n < 0 ? Relation::Less :
                    n > 0 ? Relation::Greater : Relation::GreaterEqual);
                if (!n) guard = restrict(guard, argument, Relation::LessEqual);
                if (!guard.child_count()) continue;
                auto replacement = take(rule(*sign, take(integer(n, context_)), context_));
                pieces.push_back(solve(take(substitute(value, replacement, context_)), relation, guard));
            }
            return resolved(take(sets::normalize(take(sets::interval_union(std::move(pieces), context_)), context_)));
        }
        for (const auto function : {Function::Floor, Function::Ceil}) {
            if (auto call = find(value, function)) {
                auto direction = relation;
                try {
                    auto target = isolate(value, *call, direction);
                    auto argument = take(call->child(0));
                    if (function == Function::Ceil) {
                        argument = take(negate(argument, context_));
                        target = take(negate(target, context_));
                        direction = reversed(direction);
                    }
                    const auto n = target.number_properties();
                    if (n && n->finite) {
                        const bool above = satisfies(1, direction);
                        const bool inclusive = satisfies(0, direction);
                        auto edge = above == inclusive ? take(apply(Function::Ceil, target, context_)) :
                            take(add(take(apply(Function::Floor, target, context_)), work_.one(), context_));
                        return restrict(domain, take(subtract(argument, edge, context_)),
                            above ? Relation::GreaterEqual : Relation::Less);
                    }
                } catch (const Unsupported &) {}
                return steps(value, relation, domain);
            }
        }
        if (const auto absolute = find(value, Function::Abs)) {
            const auto argument = take(absolute->child(0));
            const auto branch = [&](bool negative) {
                auto guard = restrict(domain, argument, negative ? Relation::Less : Relation::GreaterEqual);
                if (!guard.child_count()) return guard;
                auto image = negative ? take(negate(argument, context_)) : argument;
                auto replacement = take(rule(*absolute, std::move(image), context_));
                return solve(take(substitute(value, replacement, context_)), relation, guard);
            };
            auto positive = branch(false);
            return resolved(take(sets::unite(std::move(positive), branch(true), context_)));
        }
        for (auto function : {Function::Sqrt, Function::Log, Function::Log10, Function::Tan}) {
            auto call = find(value, function);
            if (!call) continue;
            auto target = isolate(value, *call, relation);
            auto argument = take(call->child(0));
            if (function == Function::Sqrt) {
                // Square only where both sides are nonnegative.
                auto valid = restrict(domain, argument, Relation::GreaterEqual);
                auto positive = restrict(valid, target, Relation::GreaterEqual);
                auto square = take(power(target, take(integer(2, context_)), context_));
                auto answer = restrict(positive, take(subtract(argument, square, context_)), relation);
                if (!satisfies(1, relation)) return answer;
                return resolved(take(sets::unite(std::move(answer), restrict(valid, target, Relation::Less), context_)));
            }
            if (!target.number_properties()) throw Unsupported{};
            if (function == Function::Tan)
                return tangent(argument, target, relation, domain);
            auto base = function == Function::Log ? take(call->child(1)) : take(integer(10, context_));
            if (!base.number_properties() || take(numeric_compare(base, work_.zero(), context_)) <= 0)
                throw Unsupported{};
            const auto order = take(numeric_compare(base, work_.one(), context_));
            if (!order) throw Unsupported{};
            auto threshold = take(power(base, target, context_));
            auto valid = restrict(domain, argument, Relation::Greater);
            return restrict(valid, take(subtract(argument, threshold, context_)),
                order < 0 ? reversed(relation) : relation);
        }
        auto target = isolate(value, work_.variable(), relation);
        if (!detail::half_pi_multiple(target, execution_)) throw Unsupported{};
        const bool above = satisfies(1, relation), closed = satisfies(0, relation);
        return intersection(domain, inequality_detail::ray(std::move(target), above, closed, context_));
    }

private:
    Expression intersection(const Expression &left, const Expression &right) {
        return resolved(take(sets::intersect(left, right, context_)));
    }
    std::optional<Expression> rational(const Expression &value, Relation relation) {
        auto answer = take(rational_inequality(value, work_.variable(), relation, context_));
        if (!answer) return {};
        for (auto &condition : answer->conditions) work_.append(std::move(condition));
        return std::move(answer->intervals);
    }
    Expression restrict(const Expression &domain, const Expression &value, Relation relation) {
        return intersection(domain, resolved(rational(value, relation)));
    }

    // Move terms across the comparison without simplifying away their domains.
    Expression isolate(Expression value, const Expression &atom, Relation &relation) {
        auto target = work_.zero();
        while (!take(detail::structural_equal(value, atom, execution_))) {
            work_.step();
            const auto kind = value.kind();
            if (kind == Kind::Negate) {
                target = take(negate(target, context_));
                relation = reversed(relation);
                value = take(value.child(0));
                continue;
            }
            if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply && kind != Kind::Divide)
                throw Unsupported{};
            auto a = take(value.child(0)), b = take(value.child(1));
            const bool first = atom.function() ? find(a, *atom.function()).has_value() :
                take(detail::occurs_free(a, atom, execution_));
            if (!first) std::swap(a, b);
            if (kind == Kind::Add) target = take(subtract(target, b, context_));
            else if (kind == Kind::Subtract) {
                if (first) target = take(add(target, b, context_));
                else {
                    target = take(subtract(b, target, context_));
                    relation = reversed(relation);
                }
            } else {
                const auto scale = b.number_properties();
                if (!scale || scale->zero || (!first && kind == Kind::Divide)) throw Unsupported{};
                if (scale->signbit) relation = reversed(relation);
                target = kind == Kind::Multiply ? take(divide(target, b, context_)) :
                    take(multiply(target, b, context_));
            }
            value = std::move(a);
        }
        return target;
    }

    Expression steps(const Expression &value, Relation relation, const Expression &domain) {
        auto shift = work_.zero();
        auto cells = take(step_cells(value, work_.variable(), context_, &shift));
        if (!cells) throw Unsupported{};
        const auto period = cells->back().upper;
        std::vector<Expression> pieces;
        const auto append = [&](const FloorCell &cell, const Expression &k) {
            work_.storage(work_.sum(pieces.size(), 1));
            const auto offset = take(multiply(k, period, context_));
            pieces.push_back(take(sets::interval(take(add(offset, cell.lower, context_)),
                take(add(offset, cell.upper, context_)), cell.lower_closed, cell.upper_closed, context_)));
        };
        if (shift.number_properties()->zero) {
            const auto keep = [&](const FloorCell &cell) {
                return satisfies(take(numeric_compare(cell.value, work_.zero(), context_)), relation);
            };
            if (std::all_of(cells->begin(), cells->end(), keep)) return domain;
            if (std::none_of(cells->begin(), cells->end(), keep)) return take(sets::interval_union({}, context_));
            const auto index = [&](const Expression &endpoint) {
                auto n = endpoint.number_properties();
                if (!n || !n->finite) throw Unsupported{};
                return take(apply(Function::Floor, take(divide(endpoint, period, context_)), context_));
            };
            for (std::size_t i = 0; i < domain.child_count(); ++i) {
                const auto span = take(domain.child(i));
                auto k = index(take(span.child(0)));
                const auto last = index(take(span.child(1)));
                for (;; k = take(add(k, work_.one(), context_))) {
                    work_.step();
                    for (const auto &cell : *cells) if (keep(cell)) append(cell, k);
                    if (take(numeric_equal(k, last, context_))) break;
                }
            }
        } else {
            // On cell j translated by k*T the value is h_j + k*shift.
            // Each cell accepts an integer ray. Beyond their common end
            // every cell is accepted, so only the fringe needs enumeration.
            if (shift.number_properties()->signbit) relation = reversed(relation);
            const bool above = satisfies(1, relation), closed = satisfies(0, relation);
            std::optional<Expression> end;
            const auto step = take(integer(above ? 1 : -1, context_));
            for (auto &cell : *cells) {
                const auto bound = take(divide(take(negate(cell.value, context_)), shift, context_));
                auto k = take(apply(above == closed ? Function::Ceil : Function::Floor, bound, context_));
                if (!closed) k = take(add(k, step, context_));
                if (!end || (above ? take(numeric_compare(k, *end, context_)) > 0 :
                    take(numeric_compare(k, *end, context_)) < 0)) end = k;
                cell.value = std::move(k);
            }
            auto edge = above ? *end : take(add(*end, work_.one(), context_));
            pieces.push_back(inequality_detail::ray(take(multiply(edge, period, context_)), above, above, context_));
            for (const auto &cell : *cells)
                for (auto k = cell.value; !take(numeric_equal(k, *end, context_)); k = take(add(k, step, context_))) {
                    work_.step();
                    append(cell, k);
                }
        }
        return intersection(domain, take(sets::interval_union(std::move(pieces), context_)));
    }

    Expression tangent(const Expression &argument, const Expression &target, Relation relation,
                       const Expression &domain) {
        auto affine = take(algebra::coefficients(argument, work_.variable(),
            algebra::CoefficientDomain::Symbolic, context_));
        if (!affine || !affine->conditions.empty() || affine->coefficients.size() != 2) throw Unsupported{};
        const auto &scale = affine->coefficients[1];
        if (!scale.number_properties() || scale.number_properties()->zero) throw Unsupported{};
        const auto multiple = [&](const Expression &angle) {
            auto n = detail::half_pi_multiple(angle, execution_);
            if (!n) throw Unsupported{};
            return take(detail::make_number(std::move(*n), execution_));
        };
        const auto shift = multiple(affine->coefficients[0]);
        const auto threshold = multiple(take(apply(Function::Atan, target, context_)));
        const auto two = take(integer(2, context_));
        const auto pi = take(apply(Function::Acos, take(integer(-1, context_)), context_));
        // In units of pi/2 branch k runs from 2k-1 to 2k+1, both poles excluded.
        const auto index = [&](const Expression &point) {
            auto phase = take(add(take(multiply(scale, multiple(point), context_)), shift, context_));
            return take(apply(Function::Floor, take(divide(take(add(phase, work_.one(), context_)),
                two, context_)), context_));
        };
        const auto point = [&](const Expression &center, const Expression &offset) {
            auto phase = take(subtract(take(add(center, offset, context_)), shift, context_));
            auto factor = take(divide(phase, take(multiply(scale, two, context_)), context_));
            if (factor.number_properties()->zero) return factor;
            if (take(numeric_equal(factor, work_.one(), context_))) return pi;
            return take(multiply(factor, pi, context_));
        };
        const bool above = satisfies(1, relation), closed = satisfies(0, relation);
        const bool decreasing = scale.number_properties()->signbit;
        const auto minus_one = take(integer(-1, context_));
        const auto &left = above ? threshold : minus_one;
        const auto &right = above ? work_.one() : threshold;
        const auto &step = decreasing ? minus_one : work_.one();
        std::vector<Expression> intervals;
        for (std::size_t i = 0; i < domain.child_count(); ++i) {
            auto span = take(domain.child(i));
            auto k = index(take(span.child(0)));
            auto last = index(take(span.child(1)));
            for (;; k = take(add(k, step, context_))) {
                work_.storage(work_.sum(intervals.size(), 1));
                auto center = take(multiply(k, two, context_));
                auto lower = point(center, decreasing ? right : left);
                auto upper = point(center, decreasing ? left : right);
                auto interval = take(sets::interval(std::move(lower), std::move(upper),
                    closed && (above != decreasing), closed && (above == decreasing), context_));
                intervals.push_back(intersection(span, interval));
                if (take(numeric_equal(k, last, context_))) break;
            }
        }
        return take(sets::interval_union(std::move(intervals), context_));
    }

    PolynomialWork &work_;
    detail::Execution &execution_;
    Context &context_;
};
} // namespace

Outcome<std::optional<IntervalCase>> rational_inequality(Expression expression, Expression variable,
    InequalityRelation relation, Context &context) {
    return algebra::polynomial_detail::recognized<IntervalCase>([&] {
        RationalWork projection(std::move(variable), context);
        (void)satisfies(0, relation);
        auto fraction = projection.input(expression);
        return IntervalCase{projection.solution(std::move(fraction), relation), projection.work().conditions()};
    });
}

Outcome<std::optional<IntervalCase>> inequalities(const std::vector<Inequality> &conditions,
    Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<IntervalCase>([&] {
        PolynomialWork work(variable, algebra::CoefficientDomain::Rational, context);
        detail::Execution execution(context);
        work.storage(conditions.size());
        for (const auto &condition : conditions) {
            work.step();
            (void)satisfies(0, condition.relation);
            take(detail::measure(condition.expression, execution));
        }
        detail::AssumptionScope scope(context, variable);
        RealWork solver(work, execution);
        auto result = entire_line(context);
        std::vector<const Inequality *> periodic;
        for (const auto &condition : conditions) {
            if (solver.find(condition.expression, Function::Tan) || solver.find(condition.expression, Function::Floor) ||
                solver.find(condition.expression, Function::Ceil))
                periodic.push_back(&condition);
            else result = solver.solve(condition.expression, condition.relation, result);
        }
        for (const auto *condition : periodic)
            result = solver.solve(condition->expression, condition->relation, result);
        work.measure_output(result);
        return IntervalCase{std::move(result), work.conditions()};
    });
}

namespace {
Outcome<std::optional<std::vector<FloorCell>>> step_cells(
    Expression formula, Expression variable, Context &context, Expression *shift) {
    return algebra::polynomial_detail::recognized<std::vector<FloorCell>>([&] {
        detail::Execution execution(context);
        take(detail::measure(formula, execution));
        if (!variable || variable.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "floor partition requires a coordinate"};
        detail::AssumptionScope scope(context, variable);
        const auto zero = take(integer(0, context)), one = take(integer(1, context));
        auto height = zero, drift = zero, period = one, common = zero;
        struct Term { Expression slope, offset, factor; };
        std::vector<Term> terms;
        const auto collect = [&](const auto &self, Expression term, Expression factor) -> void {
            detail::Recursion recursion(execution);
            if (!recursion) throw recursion.error();
            take(execution.step());
            if (term.precision()) throw Unsupported{};
            if (auto n = term.number_properties(); n && n->finite) {
                height = take(add(height, take(multiply(factor, term, context)), context));
                return;
            }
            if (term.kind() == Kind::Negate)
                return self(self, take(term.child(0)), take(negate(factor, context)));
            if (term.kind() == Kind::Add || term.kind() == Kind::NaryAdd || term.kind() == Kind::Subtract) {
                for (std::size_t i = 0; i < term.child_count(); ++i)
                    self(self, take(term.child(i)), i && term.kind() == Kind::Subtract ? take(negate(factor, context)) : factor);
                return;
            }
            if (term.kind() == Kind::Divide) {
                auto divisor = take(term.child(1));
                auto n = divisor.number_properties();
                if (!n || !n->finite || divisor.precision()) throw Unsupported{};
                return self(self, take(term.child(0)), take(divide(factor, divisor, context)));
            }
            if (term.kind() == Kind::Multiply || term.kind() == Kind::NaryMultiply) {
                std::optional<Expression> body;
                for (std::size_t i = 0; i < term.child_count(); ++i) {
                    auto value = take(term.child(i));
                    if (auto n = value.number_properties(); n && n->finite && !value.precision())
                        factor = take(multiply(factor, value, context));
                    else if (!body) body = std::move(value);
                    else throw Unsupported{};
                }
                if (body) return self(self, std::move(*body), std::move(factor));
                height = take(add(height, factor, context));
                return;
            }
            auto argument = [&] {
                if (term.function() == Function::Floor) return take(term.child(0));
                if (term.function() != Function::Ceil) throw Unsupported{};
                factor = take(negate(factor, context));
                return take(negate(take(term.child(0)), context));
            }();
            auto form = take(algebra::coefficients(argument, variable,
                algebra::CoefficientDomain::Rational, context));
            if (!form || form->coefficients.size() > 2 || !form->conditions.empty()) throw Unsupported{};
            if (form->coefficients.empty()) return;
            const auto &offset = form->coefficients[0];
            auto base = take(apply(Function::Floor, offset, context));
            if (!base.number_properties()) throw Unsupported{};
            height = take(add(height, take(multiply(factor, base, context)), context));
            if (form->coefficients.size() == 1 || factor.number_properties()->zero) return;
            const auto &slope = form->coefficients[1];
            drift = take(add(drift, take(multiply(factor, slope, context)), context));
            const auto parts = take(numbers::rational_parts(slope, context));
            period = take(numbers::lcm(period, parts.denominator, context));
            if (shift) common = take(numbers::gcd(common, parts.numerator, context));
            take(execution.terms(terms.size() + 1));
            terms.push_back({slope, take(subtract(offset, base, context)), std::move(factor)});
        };
        collect(collect, std::move(formula), one);
        if (shift) {
            if (!common.number_properties()->zero) period = take(divide(period, common, context));
            *shift = take(multiply(drift, period, context));
        } else if (!drift.number_properties()->zero) throw Unsupported{};

        // An increasing floor jumps onto its value at the breakpoint; a
        // decreasing floor leaves that value only to the right of the point.
        struct Jump { Expression point, change; bool after; };
        std::vector<Jump> jumps;
        for (const auto &term : terms) {
            const bool down = term.slope.number_properties()->signbit;
            auto speed = down ? take(negate(term.slope, context)) : term.slope;
            auto change = down ? take(negate(term.factor, context)) : term.factor;
            auto distance = down ? term.offset : take(subtract(one, term.offset, context));
            auto count = take(numbers::to_uint64(take(multiply(speed, period, context)), context));
            if (!count) throw Failure{ErrorCode::ResourceLimit, "floor partition is too large"};
            if (!down && term.offset.number_properties()->zero) --*count;
            if (*count > jumps.max_size() - jumps.size())
                throw Failure{ErrorCode::ResourceLimit, "floor partition is too large"};
            take(execution.terms(jumps.size() + *count));
            for (std::uint64_t i = 0; i < *count; ++i) {
                take(execution.step());
                jumps.push_back({take(divide(distance, speed, context)), change, down});
                distance = take(add(distance, one, context));
            }
        }
        std::sort(jumps.begin(), jumps.end(), [&](const Jump &a, const Jump &b) {
            return take(numeric_compare(a.point, b.point, context)) < 0;
        });
        std::vector<FloorCell> cells;
        const auto append = [&](const Expression &lower, const Expression &upper, bool closed) {
            if (!cells.empty() && take(numeric_equal(cells.back().value, height, context))) {
                cells.back().upper = upper;
                cells.back().upper_closed = closed;
                return;
            }
            take(execution.terms(cells.size() + 1));
            take(execution.nodes(3 * (cells.size() + 1)));
            cells.push_back({lower, upper, height, closed, closed});
        };
        auto start = zero;
        std::size_t i = 0;
        for (;;) {
            auto right = height;
            while (i < jumps.size() && take(numeric_equal(start, jumps[i].point, context))) {
                const auto &jump = jumps[i++];
                if (!jump.after) height = take(add(height, jump.change, context));
                right = take(add(right, jump.change, context));
            }
            append(start, start, true);
            height = std::move(right);
            const auto &next = i == jumps.size() ? period : jumps[i].point;
            append(start, next, false);
            if (i == jumps.size()) break;
            start = next;
        }
        return cells;
    });
}
} // namespace

Outcome<std::optional<std::vector<FloorCell>>> floor_partition(
    Expression formula, Expression variable, Context &context) {
    return step_cells(std::move(formula), std::move(variable), context, nullptr);
}

Outcome<std::optional<IntervalCase>> rational_range(
    Expression expression, Expression variable, Expression domain, Context &context, Conditions inherited) {
    return algebra::polynomial_detail::recognized<IntervalCase>([&] {
        RationalWork projection(variable, context);
        auto &work = projection.work();
        detail::Execution execution(context);
        take(detail::measure(domain, execution));
        if (detail::ExpressionAccess::get(domain)->has_approximation ||
            take(detail::occurs_free(domain, variable, execution))) throw Unsupported{};
        detail::AssumptionScope scope(context, variable);
        auto fraction = projection.input(expression);
        // Projection already recorded every divisor, including cancelled factors.
        auto valid = projection.holes().empty() ? entire_line(context) :
            projection.solution({{}, {work.one()}}, Relation::GreaterEqual);
        if (domain.number_domain() != NumberDomain::Reals) {
            if (domain.kind() != Kind::Interval && domain.kind() != Kind::IntervalUnion) throw Unsupported{};
            valid = resolved(take(sets::intersect(std::move(valid), std::move(domain), context)));
        }
        if (!inherited.empty()) {
            auto constraints = take(solution_conditions({variable}, true, std::move(inherited), context));
            std::vector<IntervalCase> branches;
            take(restrict_domain(variable, valid, constraints.restrictions, constraints.premises, branches, context));
            if (!constraints.restrictions.empty()) throw Unsupported{};
            for (auto &condition : constraints.premises) work.append(std::move(condition));
        }
        if (!valid.child_count()) return IntervalCase{std::move(valid), work.conditions()};

        const auto &numerator = fraction.numerator, &denominator = fraction.denominator;
        std::optional<Expression> constant;
        if (numerator.empty()) constant = work.zero();
        else if (numerator.size() == denominator.size()) {
            auto division = work.division(std::move(fraction.numerator), denominator, false, algebra::CoefficientDomain::Rational);
            if (division.remainder.empty()) constant = std::move(division.quotient.front());
        }
        std::vector<Expression> images;
        if (constant) images.push_back(take(sets::interval(*constant, *constant, true, true, context)));
        else {
            // A continuous rational function maps each connected component
            // onto the interval between its bounds, not their global hull.
            work.storage(valid.child_count());
            images.reserve(valid.child_count());
            detail::AssumptionScope premises(context, work.premises());
            for (std::size_t i = 0; i < valid.child_count(); ++i) {
                auto bounds = take(calculus::global_extrema(expression, variable, take(valid.child(i)), context));
                if (!bounds || !bounds->conditions.empty()) throw Unsupported{};
                images.push_back(take(sets::interval(std::move(bounds->infimum.value),
                    std::move(bounds->supremum.value), !bounds->infimum.points.empty(),
                    !bounds->supremum.points.empty(), context)));
            }
        }
        auto result = resolved(take(sets::normalize(take(sets::interval_union(std::move(images), context)), context)));
        work.measure_output(result);
        return IntervalCase{std::move(result), work.conditions()};
    });
}

Outcome<std::optional<semantics::Result>> inverse_branch(
    Expression expression, Expression variable, Expression domain, Expression target, Context &context) {
    return algebra::polynomial_detail::recognized<semantics::Result>([&] {
        detail::Execution execution(context);
        take(detail::measure(target, execution));
        take(detail::measure(domain, execution));
        if (!(target.shape() == Shape{})) throw Failure{ErrorCode::InvalidArgument, "inverse target must be scalar"};
        PolynomialWork work(variable, algebra::CoefficientDomain::Rational, context);
        auto coefficients = work.input(expression);
        if (coefficients.size() != 2 && coefficients.size() != 3) throw Unsupported{};
        if (coefficients.size() == 3 && domain.kind() != Kind::Interval) throw Unsupported{};
        auto image = take(rational_range(expression, variable, domain, context));
        if (!image || !image->intervals.child_count()) throw Unsupported{};
        auto inverse = [&] {
            if (coefficients.size() == 2)
                return take(divide(take(subtract(target, coefficients[0], context)), coefficients[1], context));
            auto vertex = take(divide(take(negate(coefficients[1], context)),
                take(multiply(take(integer(2, context)), coefficients[2], context)), context));
            const auto lower = take(detail::compare_real_values(take(domain.child(0)), vertex, execution));
            const auto upper = take(detail::compare_real_values(take(domain.child(1)), vertex, execution));
            if (!lower || !upper || (*lower < 0 && *upper > 0)) throw Unsupported{};
            auto height = work.evaluated(coefficients, vertex);
            auto square = take(divide(take(subtract(target, height, context)), coefficients[2], context));
            auto distance = take(apply(Function::Sqrt, std::move(square), context));
            return *upper <= 0 ? take(subtract(vertex, distance, context)) : take(add(vertex, distance, context));
        }();
        auto simplified = take(semantics::simplify(inverse, context));
        if (simplified.conditions().empty()) inverse = simplified.expression();
        take(append_conditions(image->conditions, work.conditions(), context));
        auto membership = take(relations::membership(target, image->intervals, context));
        image->conditions.push_back({std::move(membership), semantics::Property::Truth});
        work.measure_output(inverse);
        for (const auto &condition : image->conditions) work.measure_output(condition);
        return semantics::detail::SemanticAccess::result(semantics::ResultKind::Conditional,
            std::move(inverse), std::move(image->conditions));
    });
}

} // namespace lmcas::solve
