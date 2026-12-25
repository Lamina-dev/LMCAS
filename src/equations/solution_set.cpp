#include <lmcas/solution_set.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>

#include "bounded_families.hpp"
#include "semantics/tasks_internal.hpp"
#include "semantics/internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/substitution.hpp"

#include <algorithm>
#include <type_traits>
#include <unordered_map>

namespace lmcas::solve {
namespace {
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using semantics::detail::checked;
using semantics::detail::take;
using Kind = ExpressionKind;
struct Undecided {};

bool has_guarded_points(const SolutionSet &set) {
    const auto *data = set.data.get();
    return data && std::any_of(data->points.begin(), data->points.end(),
        [](const auto &point) { return !point.conditions.empty(); });
}

bool same_symbols(const std::vector<Expression> &left, const std::vector<Expression> &right) {
    return std::equal(left.begin(), left.end(), right.begin(), right.end(),
        [](const auto &a, const auto &b) { return same_structure(a, b); });
}

bool same_guards(const Conditions &left, const Conditions &right) {
    return std::equal(left.begin(), left.end(), right.begin(), right.end(),
        [](const auto &a, const auto &b) { return semantics::same_structure(a, b); });
}

} // namespace

const SolutionPoint *solution_point(const SolutionData *data, const Expression &value) {
    if (data)
        for (const auto &point : data->points)
            if (same_structure(point.value, value)) return &point;
    return nullptr;
}

bool same_solution_data(const SolutionData *a, const SolutionData *b) {
    if (a == b) return true;
    if (!a || !b || a->preimage.has_value() != b->preimage.has_value() ||
        !same_guards(a->restrictions, b->restrictions)) return false;
    if (a->system.has_value() != b->system.has_value()) return false;
    if (a->system) {
        const auto &x = *a->system, &y = *b->system;
        if (!same_symbols(x.variables, y.variables) || !same_symbols(x.parameters, y.parameters) ||
            !same_structure(x.domain, y.domain) || !same_structure(x.predicate, y.predicate) ||
            !std::equal(x.families.begin(), x.families.end(), y.families.begin(), y.families.end(),
                [](const auto &p, const auto &q) {
                    return same_structure(p.value, q.value) && same_symbols(p.parameters, q.parameters) &&
                        same_guards(p.conditions, q.conditions);
                })) return false;
    }
    if (a->preimage && (!same_structure(a->preimage->variable, b->preimage->variable) ||
        !same_structure(a->preimage->predicate, b->preimage->predicate))) return false;
    const auto same_point = [](const auto &x, const auto &y) {
        return x.multiplicity == y.multiplicity && same_structure(x.value, y.value) &&
            same_guards(x.conditions, y.conditions);
    };
    return std::is_permutation(a->points.begin(), a->points.end(), b->points.begin(), b->points.end(), same_point) &&
        std::equal(a->families.begin(), a->families.end(), b->families.begin(), b->families.end(),
            [&](const auto &x, const auto &y) {
                return same_point(x, y) && same_symbols(x.integer_parameters, y.integer_parameters);
            }) &&
        std::equal(a->branches.begin(), a->branches.end(), b->branches.begin(), b->branches.end(),
            [](const auto &x, const auto &y) {
                return same_structure(x.intervals, y.intervals) && same_guards(x.conditions, y.conditions);
            });
}

Outcome<SolutionSet> system_region(SystemRegion region, Conditions restrictions, Context &context) {
    return checked([&]() -> Outcome<SolutionSet> {
        detail::Execution execution(context);
        take(execution.terms(region.variables.size()));
        const auto domain = region.domain.number_domain();
        if (region.variables.empty() || (domain != NumberDomain::Reals && domain != NumberDomain::Complexes &&
            domain != NumberDomain::Integers) || !region.predicate.shape() ||
            region.predicate.shape()->kind != ShapeKind::Proposition)
            return Failure{ErrorCode::InvalidArgument, "invalid system predicate"};
        for (const auto &family : region.families) {
            take(execution.step());
            if (family.value.kind() != Kind::Vector || family.value.child_count() != region.variables.size())
                return Failure{ErrorCode::InvalidArgument, "invalid system coordinates"};
        }
        // {v | exists x_1 ... x_n: v = (x_1,...,x_n) and P(x_1,...,x_n)}.
        // Keep the original scalar binders for inspection and direct substitution.
        auto coordinates = take(vector(region.variables, context));
        auto name = take(detail::fresh_variable("row", {&coordinates, &region.predicate}, execution));
        auto row = take(symbol(name.symbol_name(), SymbolDomain::Value, context));
        while (take(detail::occurs_free(region.predicate, row, execution)))
            row = take(symbol(std::string(row.symbol_name()) + "_", SymbolDomain::Value, context));
        auto predicate = take(relations::logical_and(take(relations::relation(RelationOp::Equal,
            row, std::move(coordinates), context)), region.predicate, context));
        for (auto i = region.variables.rbegin(); i != region.variables.rend(); ++i)
            predicate = take(quantifier(QuantifierType::Exists, *i, region.domain, std::move(predicate), context));
        auto value = take(set_builder(std::move(row), take(sets::number_domain(NumberDomain::Expressions, context)),
            std::move(predicate), context));
        auto data = std::make_shared<SolutionData>();
        data->system = std::move(region);
        data->restrictions = std::move(restrictions);
        return SolutionSet{std::move(value), std::move(data)};
    });
}

namespace {
struct SetWork {
    Context &context;

    Verdict resolve_proof(const semantics::Proof &proof) {
        return take(semantics::resolve(proof, context));
    }

    SolutionSet finite_solutions(std::vector<Expression> values, std::vector<SolutionPoint> points) {
        auto set = take(collections::finite_set(std::move(values), context));
        if (points.empty()) return {std::move(set), {}};
        auto data = std::make_shared<SolutionData>();
        data->points = std::move(points);
        return {std::move(set), std::move(data)};
    }

    Verdict truth(const Expression &predicate) {
        return resolve_proof(take(relations::truth(predicate, context)));
    }

    Verdict equal(const Expression &a, const Expression &b) {
        if (same_structure(a, b)) return Verdict::Proven;
        if (a.shape() && b.shape() && a.shape()->kind != b.shape()->kind) return Verdict::Disproven;
        if ((a.kind() == Kind::Number || a.kind() == Kind::AlgebraicRoot) &&
            (b.kind() == Kind::Number || b.kind() == Kind::AlgebraicRoot))
            return take(numeric_equal(a, b, context)) ? Verdict::Proven : Verdict::Disproven;
        return truth(take(relations::relation(RelationOp::Equal, a, b, context)));
    }

    struct Match {
        Verdict verdict;
        const SolutionPoint *point = nullptr;
    };

    Match find_member(const SolutionSet &set, const Expression &element) {
        const auto *data = set.data.get();
        if (!data || data->points.empty())
            return {resolve_proof(take(sets::contains(set.value, element, context)))};
        if (take(collections::contains(set.value, element, context)))
            return {Verdict::Proven, solution_point(set.data.get(), element)};
        Verdict result = Verdict::Disproven;
        for (std::size_t i = 0; i < set.value.child_count(); ++i) {
            const auto item = take(set.value.child(i));
            const auto verdict = equal(item, element);
            if (verdict == Verdict::Proven) return {verdict, solution_point(set.data.get(), item)};
            if (verdict == Verdict::Undetermined) result = verdict;
        }
        return {result};
    }

    Expression conjunction(const Conditions &conditions, const Rule *replacement = nullptr) {
        std::optional<Expression> predicate;
        for (const auto &fact : conditions) {
            std::optional<Condition> bound;
            if (replacement) bound = take(semantics::substitute(fact, *replacement, context));
            const auto &condition = bound ? *bound : fact;
            auto term = take(solve::condition_predicate(condition, context));
            if (!term) {
                const auto proof = take(semantics::query(condition, context));
                const auto verdict = resolve_proof(proof);
                if (verdict == Verdict::Undetermined) throw Undecided{};
                auto zero = take(integer(0, context));
                term = take(relations::relation(verdict == Verdict::Proven ? RelationOp::Equal :
                    RelationOp::NotEqual, zero, zero, context));
            }
            if (predicate) predicate = take(relations::logical_and(std::move(*predicate),
                std::move(*term), context));
            else predicate = std::move(term);
        }
        return std::move(*predicate);
    }

    void merge_guards(Conditions &left, const Conditions *right) {
        if (left.empty()) return;
        if (!right || right->empty()) left.clear();
        else if (!same_guards(left, *right))
            left = {{take(relations::logical_or(conjunction(left), conjunction(*right), context)), Property::Truth}};
    }

    Expression guarded_member(const SolutionSet &set, const Expression &element) {
        std::optional<Expression> predicate;
        for (std::size_t i = 0; i < set.value.child_count(); ++i) {
            auto item = take(set.value.child(i));
            const auto *point = solution_point(set.data.get(), item);
            if (point && !point->conditions.empty() && equal(item, element) == Verdict::Disproven) continue;
            auto term = take(relations::relation(RelationOp::Equal, element, item, context));
            if ((!point || point->conditions.empty()) && same_structure(item, element)) return term;
            if (point && !point->conditions.empty())
                term = take(relations::logical_and(std::move(term), conjunction(point->conditions), context));
            if (predicate) term = take(relations::logical_or(std::move(*predicate), std::move(term), context));
            predicate = std::move(term);
        }
        if (!predicate) return take(relations::membership(element, set.value, context));
        return std::move(*predicate);
    }

    Expression simplify(Expression expression) {
        auto result = take(semantics::simplify(expression, context));
        if (!result.conditions().empty()) return expression;
        return result.expression();
    }

    std::optional<Expression> family_member(const SolutionData &data, const Expression &element) {
        std::optional<Expression> predicate;
        for (const auto &family : data.families) {
            std::optional<Rule> replacement;
            auto test = [&]() -> std::optional<Expression> {
                if (family.integer_parameters.empty())
                    return take(relations::relation(RelationOp::Equal, element, family.value, context));
                if (family.integer_parameters.size() != 1) return {};
                const auto &parameter = family.integer_parameters.front();
                auto affine = take(algebra::coefficients(family.value, parameter,
                    algebra::CoefficientDomain::Symbolic, context));
                if (!affine || !affine->conditions.empty() || affine->coefficients.size() != 2) return {};
                const auto &c = affine->coefficients;
                auto nonzero = take(semantics::query(c[1], Property::Nonzero, context));
                if (resolve_proof(nonzero) != Verdict::Proven) return {};
                auto offset = simplify(take(subtract(element, c[0], context)));
                auto index = simplify(take(divide(std::move(offset), c[1], context)));
                auto integer = take(sets::number_domain(NumberDomain::Integers, context));
                auto member = take(relations::membership(index, integer, context));
                auto verdict = truth(member);
                if (verdict == Verdict::Undetermined && index.kind() == Kind::Divide) {
                    // A shifted sample and its period can share a factor hidden by the offset.
                    auto reduced = take(algebra::cancel(std::move(index), context));
                    if (reduced.kind() != semantics::ResultKind::Value ||
                        reduced.expression().kind() != Kind::Number || reduced.expression().precision() != 0) return {};
                    index = reduced.expression();
                    member = take(relations::membership(index, std::move(integer), context));
                    verdict = truth(member);
                }
                if (verdict == Verdict::Undetermined) return {};
                if (verdict == Verdict::Proven && !family.conditions.empty())
                    replacement = take(rule(parameter, std::move(index), context));
                return member;
            }();
            if (!test) return {};
            if (!family.conditions.empty() && (replacement || family.integer_parameters.empty())) {
                auto guard = conjunction(family.conditions, replacement ? &*replacement : nullptr);
                test = take(relations::logical_and(std::move(*test), std::move(guard), context));
            }
            if (predicate) test = take(relations::logical_or(std::move(*predicate), std::move(*test), context));
            predicate = std::move(test);
        }
        return predicate;
    }

    Expression system_member(const SystemRegion &region, const Conditions &restrictions, const Expression &element) {
        const auto no = [&] {
            auto zero = take(integer(0, context));
            return take(relations::relation(RelationOp::NotEqual, zero, zero, context));
        };
        if (!element.shape()) throw Undecided{};
        if (element.shape()->kind != ShapeKind::Vector || element.shape()->rows != region.variables.size()) return no();
        if (element.kind() != Kind::Vector) throw Undecided{};
        std::vector<Rule> replacements;
        replacements.reserve(region.variables.size());
        std::optional<Expression> domain;
        for (std::size_t i = 0; i < region.variables.size(); ++i) {
            auto coordinate = take(element.child(i));
            auto test = take(relations::membership(coordinate, region.domain, context));
            if (domain) test = take(relations::logical_and(std::move(*domain), std::move(test), context));
            domain = std::move(test);
            replacements.push_back(take(rule(region.variables[i], std::move(coordinate), context)));
        }
        if (!restrictions.empty()) {
            Conditions local;
            for (const auto &condition : restrictions) {
                auto fact = semantics::substitute(condition, replacements, context);
                if (!fact && fact.error().code == ErrorCode::Domain) return no();
                local.push_back(take(std::move(fact)));
            }
            domain = take(relations::logical_and(std::move(*domain), conjunction(local), context));
        }
        auto predicate = substitute(region.predicate, replacements, context);
        if (!predicate && predicate.error().code == ErrorCode::Domain) return no();
        return take(relations::logical_and(std::move(*domain), take(std::move(predicate)), context));
    }

    Expression membership(const SolutionSet &set, const Expression &element) {
        if (has_guarded_points(set)) return guarded_member(set, element);
        const auto *data = set.data.get();
        if (data && data->system) return system_member(*data->system, data->restrictions, element);
        auto family = data && !data->families.empty() ? family_member(*data, element) : std::nullopt;
        auto predicate = family ? std::move(*family) : take(relations::membership(element, set.value, context));
        if (data && !data->restrictions.empty()) {
            if (!data->preimage) throw Failure{ErrorCode::InvalidArgument, "restrictions need a bound variable"};
            auto replacement = take(rule(data->preimage->variable, element, context));
            predicate = take(relations::logical_and(conjunction(data->restrictions, &replacement),
                std::move(predicate), context));
        }
        return predicate;
    }

    std::optional<Expression> inclusion(const SolutionSet &left, const SolutionSet &right, std::size_t index) {
        const auto item = take(left.value.child(index));
        const auto *point = solution_point(left.data.get(), item);
        if (!point || point->conditions.empty()) return membership(right, item);
        const auto *other = solution_point(right.data.get(), item);
        if (other && same_guards(point->conditions, other->conditions)) return {};
        return take(relations::logical_implies(conjunction(point->conditions),
            membership(right, item), context));
    }

    Verdict subset(const SolutionSet &left, const SolutionSet &right) {
        const auto &a = left.value;
        const auto &b = right.value;
        if (same_structure(a, b) && same_solution_data(left.data.get(), right.data.get())) return Verdict::Proven;
        if (a.kind() == Kind::FiniteSet) {
            Verdict result = Verdict::Proven;
            for (std::size_t i = 0; i < a.child_count(); ++i) {
                const auto test = inclusion(left, right, i);
                if (!test) continue;
                const auto verdict = truth(*test);
                if (verdict == Verdict::Disproven) return verdict;
                if (verdict == Verdict::Undetermined) result = verdict;
            }
            return result;
        }
        if (!b.number_domain() && (b.kind() == Kind::SetBuilder || a.kind() == Kind::SetBuilder ||
            a.number_domain() || b.kind() == Kind::FiniteSet)) {
            // A period's origin and its two neighbours can refute inclusion, but
            // cannot establish it. Check every witness against both branch domains.
            if (const auto *data = left.data.get()) {
                for (const auto &family : data->families) {
                    if (family.integer_parameters.size() != 1) continue;
                    for (const auto index : {0, 1, -1}) {
                        const auto replacement = take(rule(family.integer_parameters.front(),
                            take(integer(index, context)), context));
                        auto point = simplify(take(substitute(family.value, replacement, context)));
                        if (truth(membership(left, point)) == Verdict::Proven &&
                            truth(membership(right, point)) == Verdict::Disproven) return Verdict::Disproven;
                    }
                }
            }
            return Verdict::Undetermined;
        }
        return resolve_proof(take(sets::subset(a, b, context)));
    }

    Expression intervals(const Expression &set) {
        if (set.kind() == Kind::Interval || set.kind() == Kind::IntervalUnion) return set;
        if (set.number_domain() == NumberDomain::Reals) {
            auto lower = take(infinity(InfinitySign::Negative, context));
            auto upper = take(infinity(InfinitySign::Positive, context));
            return take(sets::interval(std::move(lower), std::move(upper), false, false, context));
        }
        if (set.kind() != Kind::FiniteSet) throw Undecided{};
        std::vector<Expression> spans;
        spans.reserve(set.child_count());
        for (std::size_t i = 0; i < set.child_count(); ++i) {
            auto item = take(set.child(i));
            spans.push_back(take(sets::interval(item, item, true, true, context)));
        }
        return take(sets::interval_union(std::move(spans), context));
    }

    // Literal keys remain structural. Only an operation that actually enumerates
    // distinct mathematical points needs to coalesce equivalent representations.
    std::optional<SolutionSet> distinct_points(const SolutionSet &set) {
        const auto &raw = set.value;
        std::vector<Expression> values;
        std::vector<SolutionPoint> points;
        bool exact_numbers = true;
        for (std::size_t i = 0; i < raw.child_count(); ++i) {
            auto item = take(raw.child(i));
            exact_numbers = exact_numbers && item.kind() == Kind::Number && item.precision() == 0;
            if (exact_numbers) continue;
            const auto size = values.empty() ? i : values.size();
            std::size_t j = 0;
            for (; j < size; ++j) {
                const auto prior = values.empty() ? take(raw.child(j)) : values[j];
                if (equal(prior, item) == Verdict::Proven) break;
            }
            const auto *point = solution_point(set.data.get(), item);
            if (j == size) {
                if (!values.empty()) {
                    if (point) points.push_back(*point);
                    values.push_back(std::move(item));
                }
                continue;
            }
            if (values.empty()) {
                for (std::size_t k = 0; k < i; ++k) {
                    values.push_back(take(raw.child(k)));
                    if (const auto *prior = solution_point(set.data.get(), values.back())) points.push_back(*prior);
                }
            }
            auto prior = std::find_if(points.begin(), points.end(),
                [&](const auto &p) { return same_structure(p.value, values[j]); });
            if (prior != points.end()) {
                merge_guards(prior->conditions, point ? &point->conditions : nullptr);
                if (point && point->multiplicity != prior->multiplicity) prior->multiplicity = 0;
                if (prior->multiplicity == 1 && prior->conditions.empty()) points.erase(prior);
            } else if (point && point->multiplicity != 1) points.push_back({values[j], point->multiplicity, {}});
        }
        if (values.empty()) return {};
        return finite_solutions(std::move(values), std::move(points));
    }

    SolutionSet finite_operation(SetOperation op, const SolutionSet &left, const SolutionSet &right) {
        if (same_structure(left.value, right.value) && same_solution_data(left.data.get(), right.data.get())) {
            if (op == SetOperation::Union || op == SetOperation::Intersection) return left;
            return finite_solutions({}, {});
        }
        std::vector<Expression> values;
        std::vector<SolutionPoint> points;
        const auto collect = [&](const SolutionSet &source, const SolutionSet &other, bool reverse) {
            for (std::size_t i = 0; i < source.value.child_count(); ++i) {
                auto item = take(source.value.child(i));
                const auto match = find_member(other, item);
                // A symbolic union can keep both expressions without asserting that
                // they differ. Removing or selecting an element needs a decision.
                if (match.verdict == Verdict::Undetermined && op != SetOperation::Union) throw Undecided{};
                const bool shared = match.verdict == Verdict::Proven;
                if ((!shared && op == SetOperation::Intersection) || (shared && reverse && op == SetOperation::Union)) continue;
                const auto *prior = solution_point(source.data.get(), item);
                auto order = prior ? prior->multiplicity : 1;
                Conditions conditions;
                if (prior) conditions = prior->conditions;
                if (shared) {
                    const auto *other_point = match.point;
                    if (op == SetOperation::Union) {
                        merge_guards(conditions, other_point ? &other_point->conditions : nullptr);
                    } else if (op == SetOperation::Intersection) {
                        if (other_point) {
                            for (const auto &fact : other_point->conditions) {
                                if (std::none_of(conditions.begin(), conditions.end(),
                                        [&](const auto &old) { return semantics::same_structure(fact, old); }))
                                    conditions.push_back(fact);
                            }
                        }
                    } else if (op == SetOperation::SymmetricDifference && !conditions.empty() &&
                        other_point && !other_point->conditions.empty()) {
                        if (reverse || same_guards(conditions, other_point->conditions)) continue;
                        conditions = {{take(relations::relation(RelationOp::NotEqual,
                            conjunction(conditions), conjunction(other_point->conditions), context)), Property::Truth}};
                    } else {
                        if (!other_point || other_point->conditions.empty() ||
                            same_guards(conditions, other_point->conditions)) continue;
                        conditions.push_back({conjunction(other_point->conditions), Property::Truth, false});
                    }
                    if ((op == SetOperation::Union || op == SetOperation::Intersection) && other_point) {
                        if (order == 1) order = other_point->multiplicity;
                        else if (other_point->multiplicity != 1 && order != other_point->multiplicity) order = 0;
                    }
                }
                if (order != 1 || !conditions.empty()) points.push_back({item, order, std::move(conditions)});
                values.push_back(std::move(item));
            }
        };
        collect(left, right, false);
        if (op == SetOperation::Union || op == SetOperation::SymmetricDifference) collect(right, left, true);
        return finite_solutions(std::move(values), std::move(points));
    }

    SolutionSet filter(const SolutionSet &finite, const SolutionSet &other, bool keep_members) {
        const auto &set = finite.value;
        std::vector<Expression> values;
        std::vector<SolutionPoint> points;
        for (std::size_t i = 0; i < set.child_count(); ++i) {
            auto item = take(set.child(i));
            auto test = membership(other, item);
            const auto verdict = truth(test);
            const auto *point = solution_point(finite.data.get(), item);
            if (verdict == Verdict::Undetermined) {
                auto &result = points.emplace_back(point ? *point : SolutionPoint{item, 1, {}});
                result.conditions.push_back({std::move(test), Property::Truth, keep_members});
            } else {
                if ((verdict == Verdict::Proven) != keep_members) continue;
                if (point) points.push_back(*point);
            }
            values.push_back(std::move(item));
        }
        return finite_solutions(std::move(values), std::move(points));
    }
    Verdict equivalence(const SolutionSet &left, const SolutionSet &right) {
        if (has_guarded_points(left) || has_guarded_points(right) ||
            left.value.kind() == Kind::SetBuilder || right.value.kind() == Kind::SetBuilder) {
            const auto forward = subset(left, right);
            const auto backward = forward == Verdict::Disproven ? forward : subset(right, left);
            if (forward == Verdict::Disproven || backward == Verdict::Disproven) return Verdict::Disproven;
            if (forward == Verdict::Proven && backward == Verdict::Proven) return Verdict::Proven;
            return Verdict::Undetermined;
        }
        return truth(take(relations::relation(RelationOp::Equal,
            left.value, right.value, context)));
    }

    Expression equality(const SolutionSet &left, const SolutionSet &right, bool negate) {
        if (left.value.kind() == Kind::FiniteSet && right.value.kind() == Kind::FiniteSet &&
            (has_guarded_points(left) || has_guarded_points(right))) {
            std::optional<Expression> predicate;
                const auto include = [&](const SolutionSet &source, const SolutionSet &target) {
                for (std::size_t i = 0; i < source.value.child_count(); ++i) {
                    auto test = inclusion(source, target, i);
                    if (!test) continue;
                    if (predicate) test = take(relations::logical_and(std::move(*predicate),
                        std::move(*test), context));
                    predicate = std::move(test);
                }
            };
            include(left, right);
            include(right, left);
            if (predicate) {
                if (negate) predicate = take(relations::logical_not(std::move(*predicate), context));
                return std::move(*predicate);
            }
        }
        if (has_guarded_points(left) || has_guarded_points(right) ||
            left.value.kind() == Kind::SetBuilder || right.value.kind() == Kind::SetBuilder) {
            const auto verdict = equivalence(left, right);
            if (verdict == Verdict::Undetermined) throw Undecided{};
            auto zero = take(integer(0, context));
            return take(relations::relation((verdict == Verdict::Proven) != negate ?
                RelationOp::Equal : RelationOp::NotEqual, zero, zero, context));
        }
        return take(relations::relation(negate ? RelationOp::NotEqual : RelationOp::Equal,
            left.value, right.value, context));
    }

    SolutionSet bounded_families(const SolutionData &data, const Expression &domain) {
        if (!data.restrictions.empty() || !data.branches.empty()) throw Undecided{};
        detail::Execution execution(context);
        std::vector<RealSolutionFamily> families;
        for (std::size_t i = 0; i < domain.child_count(); ++i) {
            const auto span = take(domain.child(i));
            const auto closure = *span.interval_closure();
            const auto lower = take(span.child(0)), upper = take(span.child(1));
            for (const auto &family : data.families) {
                take(execution.step());
                if (family.integer_parameters.size() != 1) throw Undecided{};
                const auto &k = family.integer_parameters.front();
                if (take(detail::occurs_free(span, k, execution))) throw Undecided{};
                auto &copy = families.emplace_back(family);
                copy.conditions.push_back({take(subtract(copy.value, lower, context)),
                    closure.lower_closed ? Property::Nonnegative : Property::Positive});
                copy.conditions.push_back({take(subtract(copy.value, upper, context)),
                    closure.upper_closed ? Property::Nonpositive : Property::Negative});
            }
        }
        expand_bounded(families, execution);
        std::vector<Expression> values;
        std::vector<SolutionPoint> points;
        for (auto &family : families) {
            if (!family.integer_parameters.empty()) throw Undecided{};
            values.push_back(family.value);
            if (!family.conditions.empty() || family.multiplicity != 1)
                points.push_back({family.value, family.multiplicity, std::move(family.conditions)});
        }
        return finite_solutions(std::move(values), std::move(points));
    }

    SolutionSet operation(SetOperation op, const SolutionSet &left, const SolutionSet &right) {
        const auto &a = left.value;
        const auto &b = right.value;
        const bool finite_a = a.kind() == Kind::FiniteSet;
        const bool finite_b = b.kind() == Kind::FiniteSet;
        if (finite_a && finite_b) {
            const auto first = distinct_points(left);
            const auto second = distinct_points(right);
            return finite_operation(op, first ? *first : left, second ? *second : right);
        }
        if (finite_a && (op == SetOperation::Intersection || op == SetOperation::Difference)) {
            const auto points = distinct_points(left);
            return filter(points ? *points : left, right, op == SetOperation::Intersection);
        }
        if (finite_b && op == SetOperation::Intersection) {
            const auto points = distinct_points(right);
            return filter(points ? *points : right, left, true);
        }
        if (has_guarded_points(left) || has_guarded_points(right)) throw Undecided{};
        if (left.data && left.data->system && right.data && right.data->system) {
            if (same_structure(a, b) && same_solution_data(left.data.get(), right.data.get())) {
                if (op == SetOperation::Union || op == SetOperation::Intersection) return left;
                return finite_solutions({}, {});
            }
            if (op != SetOperation::Intersection) throw Undecided{};
            const auto &x = *left.data->system, &y = *right.data->system;
            if (x.variables.size() != y.variables.size()) return finite_solutions({}, {});
            detail::Execution execution(context);
            auto variables = x.variables;
            auto row = take(vector(variables, context));
            const auto &other = right.data->restrictions;
            detail::AssumptionScope local(context, left.data->restrictions);
            detail::AssumptionScope reserved(context, other);
            for (auto &symbol : variables) {
                if (!take(detail::occurs_free(y.predicate, symbol, execution)) &&
                    std::none_of(other.begin(), other.end(), [&](const auto &fact) {
                        return take(semantics::detail::condition_occurs_free(fact, symbol, execution));
                    })) continue;
                symbol = take(detail::fresh_variable(symbol.symbol_name(), {&row, &x.predicate, &y.predicate}, execution));
                row = take(vector(variables, context));
            }
            auto predicate = take(relations::logical_and(system_member(x, left.data->restrictions, row),
                system_member(y, other, row), context));
            return take(system_region({std::move(variables), x.domain, std::move(predicate), {}, {}}, {}, context));
        }
        if (op == SetOperation::Intersection && (a.kind() == Kind::SetBuilder || b.kind() == Kind::SetBuilder)) {
            const auto &source = a.kind() == Kind::SetBuilder ? left : right;
            const auto &window = a.kind() == Kind::SetBuilder ? right : left;
            if (!source.data || !source.data->preimage || window.data) throw Undecided{};
            auto domain = take(sets::intersect(intervals(take(source.value.child(1))), intervals(window.value), context));
            if (!domain) throw Undecided{};
            if (!source.data->families.empty()) return bounded_families(*source.data, *domain);
            if (source.data->branches.empty()) {
                if (!domain->child_count()) return finite_solutions({}, {});
                auto value = take(set_builder(source.data->preimage->variable, std::move(*domain),
                    source.data->preimage->predicate, context));
                return {std::move(value), source.data};
            }
            auto branches = take(intersect_cases(source.data->branches, *domain, context));
            if (!branches || branches->empty()) throw Undecided{};
            auto data = std::make_shared<SolutionData>();
            data->preimage = source.data->preimage;
            data->restrictions = source.data->restrictions;
            data->branches = std::move(*branches);
            auto set = take(set_builder(data->preimage->variable, std::move(*domain), data->preimage->predicate, context));
            return {std::move(set), std::move(data)};
        }
        auto call = op == SetOperation::Union ? sets::unite :
            op == SetOperation::Intersection ? sets::intersect :
            op == SetOperation::Difference ? sets::difference : sets::symmetric_difference;
        auto set = take(call(intervals(a), intervals(b), context));
        if (!set) throw Undecided{};
        return {std::move(*set), {}};
    }
};

template<class T, class F>
Outcome<T> decide(Context &context, F &&call) {
    return checked([&]() -> Outcome<T> {
        take(detail::Execution(context).step());
        SetWork work{context};
        try { return T(call(work)); }
        catch (const Undecided &) {
            if constexpr (std::is_same_v<T, Verdict>) return Verdict::Undetermined;
            else return T{};
        }
    });
}
} // namespace

Outcome<std::optional<SolutionSet>> point_set(std::vector<SolutionPoint> points, Context &context) {
    return decide<std::optional<SolutionSet>>(context, [&](SetWork &work) -> SolutionSet {
        detail::Execution execution(context);
        take(execution.terms(points.size()));
        std::vector<Expression> values;
        values.reserve(points.size());
        for (const auto &point : points) values.push_back(point.value);
        auto set = take(collections::finite_set(std::move(values), context));
        if (set.child_count() != points.size()) {
            std::unordered_multimap<std::uint64_t, std::size_t> seen;
            std::size_t size = 0;
            for (auto &point : points) {
                take(execution.step());
                const auto hash = structural_hash(point.value);
                const auto range = seen.equal_range(hash);
                auto prior = std::find_if(range.first, range.second, [&](const auto &entry) {
                    return take(detail::structural_equal(points[entry.second].value, point.value, execution));
                });
                if (prior == range.second) {
                    seen.emplace(hash, size);
                    if (&points[size] != &point) points[size] = std::move(point);
                    ++size;
                } else {
                    auto &other = points[prior->second];
                    work.merge_guards(other.conditions, &point.conditions);
                    if (other.multiplicity != point.multiplicity) other.multiplicity = 0;
                }
            }
            points.erase(points.begin() + size, points.end());
        }
        points.erase(std::remove_if(points.begin(), points.end(), [](const auto &point) {
            return point.multiplicity == 1 && point.conditions.empty();
        }), points.end());
        if (points.empty()) return {std::move(set), {}};
        auto data = std::make_shared<SolutionData>();
        data->points = std::move(points);
        return {std::move(set), std::move(data)};
    });
}

Outcome<bool> unite_guards(Conditions &left, const Conditions &right, Context &context) {
    return decide<bool>(context, [&](SetWork &work) {
        work.merge_guards(left, &right);
        return true;
    });
}

Outcome<std::optional<Expression>> membership(const SolutionSet &set, const Expression &element, Context &context) {
    return decide<std::optional<Expression>>(context, [&](SetWork &work) { return work.membership(set, element); });
}

Outcome<Verdict> subset(const SolutionSet &left, const SolutionSet &right, Context &context) {
    return decide<Verdict>(context, [&](SetWork &work) { return work.subset(left, right); });
}

Outcome<Verdict> equivalent(const SolutionSet &left, const SolutionSet &right, Context &context) {
    return decide<Verdict>(context, [&](SetWork &work) { return work.equivalence(left, right); });
}

Outcome<std::optional<Expression>> set_equality(const SolutionSet &left, const SolutionSet &right,
    bool negate, Context &context) {
    return decide<std::optional<Expression>>(context, [&](SetWork &work) {
        return work.equality(left, right, negate);
    });
}

Outcome<std::optional<SolutionSet>> set_operation(SetOperation operation, const SolutionSet &left,
    const SolutionSet &right, Context &context) {
    return decide<std::optional<SolutionSet>>(context, [&](SetWork &work) {
        return work.operation(operation, left, right);
    });
}

Outcome<std::optional<SolutionPoint>> root_order(const SolutionSet &set, const Expression &element, Context &context) {
    return decide<std::optional<SolutionPoint>>(context, [&](SetWork &work) -> SolutionPoint {
        if (set.value.kind() != Kind::FiniteSet) throw Undecided{};
        const auto match = work.find_member(set, element);
        if (match.verdict == Verdict::Undetermined) throw Undecided{};
        if (!match.point) return {element, match.verdict == Verdict::Proven ? 1u : 0u, {}};
        if (!match.point->multiplicity) throw Undecided{};
        return *match.point;
    });
}

namespace {
struct SetSubstitution {
    const detail::Substitution &rules;
    Context &context;
    detail::Execution &execution;

    std::optional<Conditions> guards(const Conditions &conditions) const {
        if (conditions.empty()) return Conditions{};
        auto result = rules.specialize(conditions, context);
        if (!result && result.error().code == ErrorCode::Domain) return {};
        return take(std::move(result));
    }

    Expression apply(const Expression &original) const {
        auto value = take(rules.apply(original, context));
        const auto *node = detail::ExpressionAccess::get(value);
        if (value.child_count() && !node->has_symbol && !node->has_approximation &&
            node != detail::ExpressionAccess::get(original)) {
            const auto reduced = take(semantics::simplify(value, context));
            if (reduced.kind() == semantics::ResultKind::Value) return reduced.expression();
        }
        return value;
    }

    std::optional<SolutionSet> finite(const SolutionSet &set) const {
        std::vector<Expression> values;
        std::vector<SolutionPoint> points;
        const auto count = set.value.child_count();
        const Conditions unconditional;
        take(execution.terms(count));
        if (set.data) points.reserve(count);
        else values.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            take(execution.step());
            auto member = take(set.value.child(i));
            const auto *point = solution_point(set.data.get(), member);
            auto local = guards(point ? point->conditions : unconditional);
            if (!local) continue;
            auto value = apply(member);
            if (!set.data) {
                values.push_back(std::move(value));
                continue;
            }
            const auto order = point ? point->multiplicity : 1;
            points.push_back({std::move(value), order, std::move(*local)});
        }
        if (set.data) return take(point_set(std::move(points), context));
        return SetWork{context}.finite_solutions(std::move(values), {});
    }

    // A solution's scalar binders live outside the graph. Protect their occurrences
    // in both the body and the guards, restoring the original names when safe.
    bool bound(Expression &body, Conditions &conditions, Expression *variables, std::size_t count) const {
        std::vector<Rule> markers;
        for (std::size_t i = 0; i < count; ++i) {
            const auto &variable = variables[i];
            bool clash = false;
            for (std::size_t j = 0; j < rules.count && !clash; ++j)
                clash = take(detail::occurs_free(rules.entries[j].left(), variable, execution)) ||
                        take(detail::occurs_free(rules.entries[j].right(), variable, execution));
            if (!clash) continue;
            Conditions reserved;
            for (std::size_t j = 0; j < rules.count; ++j) {
                reserved.push_back({rules.entries[j].left(), semantics::Property::Defined});
                reserved.push_back({rules.entries[j].right(), semantics::Property::Defined});
            }
            for (std::size_t j = 0; j < count; ++j)
                reserved.push_back({variables[j], semantics::Property::Defined});
            for (const auto &marker : markers)
                reserved.push_back({marker.right(), semantics::Property::Defined});
            detail::AssumptionScope outer(context, reserved);
            detail::AssumptionScope local(context, conditions);
            auto fresh = take(detail::fresh_variable(variable.symbol_name(), {&body}, execution));
            markers.push_back(take(rule(variable, std::move(fresh), context)));
        }
        if (!markers.empty())
            for (auto &fact : conditions)
                fact = take(semantics::substitute(std::move(fact), markers, context));
        auto local = guards(conditions);
        if (!local) return false;
        conditions = std::move(*local);
        if (!markers.empty()) body = take(substitute(std::move(body), markers, context));
        body = apply(body);
        for (const auto &marker : markers) {
            const auto &original = marker.left();
            if (take(detail::occurs_free(body, original, execution)) ||
                std::any_of(conditions.begin(), conditions.end(), [&](const auto &fact) {
                    return take(semantics::detail::condition_occurs_free(fact, original, execution));
                })) {
                for (std::size_t i = 0; i < count; ++i)
                    if (same_structure(variables[i], original)) variables[i] = marker.right();
            } else {
                auto restore = take(rule(marker.right(), original, context));
                body = take(substitute(std::move(body), restore, context));
                for (auto &fact : conditions)
                    fact = take(semantics::substitute(std::move(fact), restore, context));
            }
        }
        return true;
    }

    std::optional<SolutionSet> system(const SolutionData &data) const {
        auto region = *data.system;
        auto restrictions = data.restrictions;
        if (!bound(region.predicate, restrictions, region.variables.data(), region.variables.size()))
            return SetWork{context}.finite_solutions({}, {});
        for (auto &parameter : region.parameters) parameter = apply(parameter);
        region.parameters.erase(std::remove_if(region.parameters.begin(), region.parameters.end(),
            [](const auto &p) { return p.kind() != Kind::Symbol; }), region.parameters.end());
        if (!region.families.empty()) {
            region.families.erase(std::remove_if(region.families.begin(), region.families.end(), [&](auto &family) {
                return !bound(family.value, family.conditions, family.parameters.data(), family.parameters.size());
            }), region.families.end());
            if (std::none_of(region.families.begin(), region.families.end(),
                    [](const auto &family) { return !family.parameters.empty(); })) {
                std::vector<SolutionPoint> points;
                points.reserve(region.families.size());
                for (auto &family : region.families)
                    points.push_back({std::move(family.value), 0, std::move(family.conditions)});
                return take(point_set(std::move(points), context));
            }
        }
        return take(system_region(std::move(region), std::move(restrictions), context));
    }

    SolutionSet region(const SolutionSet &set) const {
        const auto &source = *set.data;
        auto data = std::make_shared<SolutionData>();
        for (const auto &branch : source.branches) {
            auto local = guards(branch.conditions);
            if (local) data->branches.push_back({apply(branch.intervals), std::move(*local)});
        }
        // Even an empty interval answer has an active case. No active case
        // means the parameters are outside the domain of the inequality.
        if (!source.branches.empty() && data->branches.empty())
            throw Failure{ErrorCode::Domain, "substitution violates the inequality's domain"};
        for (auto family : source.families) {
            if (bound(family.value, family.conditions, family.integer_parameters.data(),
                      family.integer_parameters.size()))
                data->families.push_back(std::move(family));
        }
        data->preimage = source.preimage;
        data->restrictions = source.restrictions;
        auto &predicate = *data->preimage;
        if ((!source.families.empty() && data->families.empty()) ||
            !bound(predicate.predicate, data->restrictions, &predicate.variable, 1))
            return {take(collections::finite_set({}, context)), nullptr};
        auto domain = apply(take(set.value.child(1)));
        auto value = take(set_builder(predicate.variable, std::move(domain), predicate.predicate, context));
        return {std::move(value), std::move(data)};
    }
};
} // namespace

Outcome<std::optional<SolutionSet>> specialize(const SolutionSet &set, const detail::Substitution &rules,
                                               Context &context) {
    return semantics::detail::checked([&]() -> Outcome<std::optional<SolutionSet>> {
        detail::Execution execution(context);
        take(detail::measure(set.value, execution));
        const SetSubstitution substitution{rules, context, execution};
        if (set.value.kind() == ExpressionKind::FiniteSet && set.value.child_count())
            return substitution.finite(set);
        if (set.data && set.data->system) return substitution.system(*set.data);
        if (set.data && set.data->preimage) return std::optional<SolutionSet>{substitution.region(set)};
        return std::optional<SolutionSet>{{take(rules.apply(set.value, context)), nullptr}};
    });
}

} // namespace lmcas::solve
