#include <lmcas/solve.hpp>
#include <lmcas/parametric_system.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>

#include "semantics/tasks_internal.hpp"
#include "inequalities_internal.hpp"
#include <algorithm>

namespace lmcas::solve {
namespace {
using semantics::Property;
using semantics::detail::checked;
using semantics::detail::take;
using algebra::polynomial_detail::Unsupported;
using inequality_detail::entire_line;
using inequality_detail::resolved;
using Cases = std::vector<IntervalCase>;
using Relation = InequalityRelation;

std::optional<IntervalCase> restriction_region(const semantics::Condition &condition,
    const Expression &variable, Context &context) {
    if (condition.scope) return {};
    auto subject = condition.subject;
    auto property = condition.property;
    if (property == Property::Truth && condition.truth && subject.kind() == ExpressionKind::Membership &&
        same_structure(take(subject.child(0)), variable)) {
        auto set = take(subject.child(1));
        if (set.kind() == ExpressionKind::Interval || set.kind() == ExpressionKind::IntervalUnion) {
            auto normalized = take(sets::normalize(std::move(set), context));
            if (normalized) return IntervalCase{std::move(*normalized), {}};
        }
        return {};
    }
    if (property == Property::Truth && !subject.relation_op()) {
        auto cases = take(inequality_detail::guarded_fibers({}, variable, {}, {condition}, context));
        if (!cases || cases->size() != 1 || !cases->front().conditions.empty()) return {};
        return std::move(cases->front());
    }
    if (property == Property::Truth && subject.relation_op()) {
        switch (*subject.relation_op()) {
        case RelationOp::Equal: property = Property::Zero; break;
        case RelationOp::NotEqual: property = Property::Nonzero; break;
        case RelationOp::Greater: property = Property::Positive; break;
        case RelationOp::GreaterEqual: property = Property::Nonnegative; break;
        case RelationOp::Less: property = Property::Negative; break;
        case RelationOp::LessEqual: property = Property::Nonpositive; break;
        }
        auto left = take(subject.child(0));
        auto right = take(subject.child(1));
        if (!(left.shape() == Shape{}) || !(right.shape() == Shape{})) return {};
        subject = take(subtract(std::move(left), std::move(right), context));
    }
    InequalityRelation relation;
    switch (property) {
    case Property::Nonzero: case Property::Zero:
        subject = take(power(std::move(subject),
            take(integer(2, context)), context));
        relation = (property == Property::Nonzero) == condition.truth
            ? InequalityRelation::Greater : InequalityRelation::LessEqual;
        break;
    case Property::Defined: case Property::Finite: case Property::Real: case Property::ExtendedReal:
        if (!condition.truth || !(subject.shape() == Shape{})) return {};
        subject = take(multiply(take(integer(0, context)),
            std::move(subject), context));
        relation = InequalityRelation::GreaterEqual;
        break;
    case Property::Positive: case Property::Nonpositive:
        relation = (property == Property::Positive) == condition.truth
            ? InequalityRelation::Greater : InequalityRelation::LessEqual;
        break;
    case Property::Negative: case Property::Nonnegative:
        relation = (property == Property::Negative) == condition.truth
            ? InequalityRelation::Less : InequalityRelation::GreaterEqual;
        break;
    default: return {};
    }
    return take(rational_inequality(std::move(subject), variable, relation, context));
}

Expression guard_region(const Conditions &guards, const Expression &variable, Context &context) {
    std::optional<Expression> region;
    for (const auto &guard : guards) {
        auto restriction = restriction_region(guard, variable, context);
        if (!restriction || !restriction->conditions.empty()) throw Unsupported{};
        if (!region) region = std::move(restriction->intervals);
        else region = resolved(take(sets::intersect(std::move(*region), std::move(restriction->intervals), context)));
    }
    return region ? std::move(*region) : entire_line(context);
}

// A cell records a parameter set and the ordered spans already clipped there.
struct Cell {
    Expression parameters;
    std::vector<Expression> spans;
};

void clip(std::vector<Cell> &cells, const Expression &source, const Expression &window,
          const Expression &parameter, Context &context) {
    detail::Execution execution(context);
    const auto a = take(source.child(0)), b = take(source.child(1));
    const auto l = take(window.child(0)), r = take(window.child(1));
    const auto x = *source.interval_closure(), y = *window.interval_closure();
    const auto cut = [&](const Expression &end, const Expression &fixed, bool above, bool equal) {
        const auto infinity = [](const Expression &v) {
            auto number = v.number_properties();
            return !number || number->finite ? 0 : (number->signbit ? -1 : 1);
        };
        const auto left = infinity(end), right = infinity(fixed);
        if (left || right) {
            if (left == right ? equal : (left > right) == above)
                return entire_line(context);
            return take(sets::interval_union({}, context));
        }
        auto relation = above ? (equal ? Relation::GreaterEqual : Relation::Greater) :
            (equal ? Relation::LessEqual : Relation::Less);
        auto answer = take(inequalities({{take(subtract(end, fixed, context)), relation}}, parameter, context));
        if (!answer || !answer->conditions.empty()) throw Unsupported{};
        return std::move(answer->intervals);
    };
    const auto overlap = resolved(take(sets::intersect(cut(a, r, false, x.lower_closed && y.upper_closed),
        cut(b, l, true, x.upper_closed && y.lower_closed), context)));
    // On a tie choose the open endpoint, preferring the fixed bound otherwise.
    const auto lower = cut(a, l, true, !x.lower_closed && y.lower_closed);
    const auto upper = cut(b, r, false, !x.upper_closed && y.upper_closed);
    std::vector<Cell> next;
    const auto select = [&](const Expression &domain, const Expression &mask, bool yes) {
        return resolved(yes ? take(sets::intersect(domain, mask, context)) :
            take(sets::difference(domain, mask, context)));
    };
    for (const auto &cell : cells) {
        auto disjoint = select(cell.parameters, overlap, false);
        if (disjoint.child_count()) {
            take(execution.terms(next.size() + 1));
            next.push_back({std::move(disjoint), cell.spans});
        }
        auto active = select(cell.parameters, overlap, true);
        if (!active.child_count()) continue;
        for (bool keep_lower : {false, true}) {
            auto domain = select(active, lower, keep_lower);
            if (!domain.child_count()) continue;
            for (bool keep_upper : {false, true}) {
                auto part = select(domain, upper, keep_upper);
                if (!part.child_count()) continue;
                take(execution.terms(next.size() + 1));
                next.push_back({std::move(part), cell.spans});
                take(execution.terms(cell.spans.size() + 1));
                next.back().spans.push_back(take(sets::interval(keep_lower ? a : l, keep_upper ? b : r,
                    keep_lower ? x.lower_closed : y.lower_closed,
                    keep_upper ? x.upper_closed : y.upper_closed, context)));
            }
        }
    }
    cells = std::move(next);
}

RelationOp relation_op(InequalityRelation relation) {
    switch (relation) {
    case Relation::Less: return RelationOp::Less;
    case Relation::LessEqual: return RelationOp::LessEqual;
    case Relation::Greater: return RelationOp::Greater;
    case Relation::GreaterEqual: return RelationOp::GreaterEqual;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid inequality relation"};
}
} // namespace

Outcome<std::optional<std::vector<IntervalCase>>> intersect_cases(
    const std::vector<IntervalCase> &cases, Expression domain, Context &context) {
    return algebra::polynomial_detail::recognized<Cases>([&] {
        detail::Execution execution(context);
        auto window = resolved(take(sets::normalize(std::move(domain), context)));
        if (window.kind() != ExpressionKind::IntervalUnion) throw Unsupported{};
        std::optional<Expression> parameter;
        bool multiple = false;
        const auto inspect = [&](const Expression &value) {
            for (auto &symbol : take(free_variables(value, context))) {
                if (!parameter) parameter = std::move(symbol);
                else if (!same_structure(symbol, *parameter)) multiple = true;
            }
        };
        for (const auto &branch : cases) inspect(branch.intervals);
        // Clipping fixed intervals preserves each original sign case, even
        // when several cases become the same set after removing a hole.
        const bool fixed = !parameter;
        const bool entire = take(sets::is_entire_line(window, context)).verdict() == semantics::Verdict::Proven;
        for (const auto &branch : cases)
            for (const auto &guard : branch.conditions) inspect(guard.subject);
        Cases result;
        if ((fixed && !entire) || !parameter || multiple || !take(free_variables(window, context)).empty()) {
            for (const auto &branch : cases) {
                detail::AssumptionScope scope(context, branch.conditions);
                auto set = resolved(take(sets::intersect(branch.intervals, window, context)));
                result.push_back({std::move(set), branch.conditions});
            }
            return result;
        }
        detail::AssumptionScope scope(context, *parameter);
        std::vector<std::pair<Expression, Expression>> groups;
        const auto emit = [&](Expression value, Expression parameters) {
            auto group = std::find_if(groups.begin(), groups.end(), [&](const auto &item) {
                return take(detail::structural_equal(value, item.first, execution));
            });
            if (group == groups.end()) {
                take(execution.terms(groups.size() + 1));
                groups.emplace_back(std::move(value), std::move(parameters));
            } else group->second = resolved(take(sets::unite(group->second, parameters, context)));
        };
        for (const auto &branch : cases) {
            auto active = guard_region(branch.conditions, *parameter, context);
            if (!active.child_count()) continue;
            if (branch.intervals.kind() != ExpressionKind::IntervalUnion) throw Unsupported{};
            if (entire) {
                emit(branch.intervals, std::move(active));
                continue;
            }
            std::vector<Cell> cells{{std::move(active), {}}};
            for (std::size_t i = 0; i < branch.intervals.child_count(); ++i)
                for (std::size_t j = 0; j < window.child_count(); ++j)
                    clip(cells, take(branch.intervals.child(i)), take(window.child(j)), *parameter, context);
            for (auto &cell : cells)
                emit(take(sets::interval_union(std::move(cell.spans), context)), std::move(cell.parameters));
        }
        for (auto &group : groups) {
            auto predicate = take(relations::membership(*parameter, std::move(group.second), context));
            result.push_back({std::move(group.first), {{std::move(predicate), Property::Truth}}});
        }
        return result;
    });
}

Outcome<std::optional<IntervalCase>> parameter_values(
    Inequality input, Expression variable, Expression parameter, QuantifierType quantifier, Context &context,
    Conditions inherited) {
    return checked([&]() -> Outcome<std::optional<IntervalCase>> {
        auto predicate = take(relations::relation(relation_op(input.relation), std::move(input.expression),
            take(integer(0, context)), context));
        return parameter_values(std::move(predicate), std::move(variable), std::move(parameter),
            quantifier, context, std::move(inherited));
    });
}

Outcome<void> restrict_domain(const Expression &variable, Expression &domain, Conditions &restrictions,
    Conditions &premises, std::vector<IntervalCase> &branches, Context &context) {
    return checked([&]() -> Outcome<void> {
        detail::Execution execution(context);
        const auto apply = [&](const auto &condition) {
            if (condition.truth && !condition.scope && take(detail::structural_equal(condition.subject, variable, execution))
                && domain.number_domain() == NumberDomain::Reals && branches.empty()
                && (condition.property == Property::Integer || condition.property == Property::Rational)) {
                domain = take(sets::number_domain(condition.property == Property::Integer
                    ? NumberDomain::Integers : NumberDomain::Rationals, context));
                return true;
            }
            if (domain.number_domain() && domain.number_domain() != NumberDomain::Reals) return false;
            auto region = restriction_region(condition, variable, context);
            if (!region) return false;
            take(append_conditions(premises, std::move(region->conditions), context));
            const auto intersect = [&](Expression &set) {
                auto common = take(sets::intersect(set, region->intervals, context));
                if (!common) return false;
                set = std::move(*common);
                return true;
            };
            if (!branches.empty()) {
                auto clipped = take(intersect_cases(branches, region->intervals, context));
                if (!clipped) return false;
                branches = std::move(*clipped);
            }
            if (domain.number_domain()) domain = std::move(region->intervals);
            else if (!intersect(domain)) return false;
            return true;
        };
        restrictions.erase(std::remove_if(restrictions.begin(), restrictions.end(), apply), restrictions.end());
        return {};
    });
}

Outcome<SolutionRegion> inequality_region(const std::vector<Inequality> &inputs,
    const Expression &variable, const std::vector<Expression> *parameters, Conditions &premises, Context &context) {
    return checked([&]() -> Outcome<SolutionRegion> {
        auto constraints = take(solution_conditions({variable}, true, std::move(premises), context));
        premises = std::move(constraints.premises);
        std::vector<IntervalCase> branches;
        std::optional<IntervalCase> answer;
        if (parameters) {
            auto cases = take(parametric_inequalities(inputs, variable, *parameters, context));
            if (cases) branches = std::move(*cases);
        } else answer = take(inequalities(inputs, variable, context));
        auto domain = answer ? std::move(answer->intervals) : take(sets::number_domain(NumberDomain::Reals, context));
        if (answer) take(append_conditions(premises, std::move(answer->conditions), context));
        take(restrict_domain(variable, domain, constraints.restrictions, premises, branches, context));
        if (parameters && !parameters->empty() && !constraints.restrictions.empty() &&
            (!domain.number_domain() || domain.number_domain() == NumberDomain::Reals)) {
            // A moving hole cannot be clipped as a fixed interval. Project it
            // with the original atoms, retaining cuts already made above.
            auto guards = constraints.restrictions;
            if (!domain.number_domain())
                guards.push_back({take(relations::membership(variable, domain, context)), Property::Truth});
            auto cases = take(inequality_detail::guarded_fibers(inputs, variable, *parameters, guards, context));
            if (cases && !cases->empty()) {
                branches = std::move(*cases);
                constraints.restrictions.clear();
            }
        }
        SolutionRegion result{std::move(domain), {}, {}, std::move(branches)};
        if (answer && constraints.restrictions.empty()) return result;
        auto zero = take(integer(0, context));
        for (const auto &input : inputs) {
            auto term = take(relations::relation(relation_op(input.relation), input.expression, zero, context));
            result.predicate = result.predicate ? take(relations::logical_and(std::move(*result.predicate),
                std::move(term), context)) : std::move(term);
        }
        if (!result.predicate) result.predicate = take(relations::relation(RelationOp::Equal, zero, zero, context));
        result.restrictions = take(predicate_restrictions(*result.predicate, std::move(constraints.restrictions),
            !result.branches.empty(), context));
        return result;
    });
}

Outcome<bool> restrict_cases(std::vector<ParametricCase> &cases, const std::vector<Expression> &variables,
    const Conditions &restrictions, bool keep_empty, Context &context) {
    return checked([&]() -> Outcome<bool> {
        detail::Execution execution(context);
        bool finite = true;
        std::vector<ParametricCase> result;
        for (auto &item : cases) {
            const auto first = result.size();
            for (auto &row : item.values) {
                auto guards = item.conditions;
                if (!take(constrain(variables, row, restrictions, guards, context))) continue;
                for (std::size_t i = 0; finite && i < row.size(); ++i)
                    if (take(detail::structural_equal(row[i], variables[i], execution))) finite = false;
                auto found = std::find_if(result.begin() + first, result.end(), [&](const auto &branch) {
                    return std::equal(branch.conditions.begin(), branch.conditions.end(), guards.begin(), guards.end(),
                        [&](const auto &a, const auto &b) { return take(semantics::detail::condition_equal(a, b, execution)); });
                });
                if (found == result.end()) {
                    result.push_back({std::move(guards), {}});
                    found = std::prev(result.end());
                }
                found->values.push_back(std::move(row));
            }
            if (keep_empty && result.size() == first) result.push_back({std::move(item.conditions), {}});
        }
        cases = std::move(result);
        return finite;
    });
}

} // namespace lmcas::solve
