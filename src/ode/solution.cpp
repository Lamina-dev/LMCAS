#include <lmcas/ode_solution.hpp>
#include <lmcas/rules.hpp>
#include "semantics/tasks_internal.hpp"
#include "semantics/substitution.hpp"

#include <algorithm>
#include <type_traits>

namespace lmcas::ode {
namespace {
using semantics::detail::take;
using semantics::Condition;
using semantics::Property;

template<class Rules>
Outcome<SymbolicSolution> specialize_solution(const SymbolicSolution &solution, const Rules &rules, Context &context) {
    return semantics::detail::checked([&]() -> Outcome<SymbolicSolution> {
        take(lmcas::detail::Execution(context).check());
        const auto replace = [&](const Expression &value) {
            if constexpr (std::is_same_v<Rules, lmcas::detail::Substitution>)
                return take(rules.apply(value, context));
            else return take(substitute(value, rules, context));
        };
        const auto guards = [&](const std::vector<Condition> &conditions) {
            if constexpr (std::is_same_v<Rules, lmcas::detail::Substitution>)
                return take(rules.specialize(conditions, context));
            else return take(semantics::specialize_conditions(conditions, rules, context));
        };
        const auto parameters = [&](const std::vector<Expression> &constants) {
            std::vector<Expression> result;
            for (const auto &constant : constants) {
                auto bound = replace(constant);
                if (bound.kind() == ExpressionKind::Symbol &&
                    std::none_of(result.begin(), result.end(), [&](const auto &old) { return same_structure(old, bound); }))
                    result.push_back(std::move(bound));
            }
            return result;
        };
        const auto branch = [&](const ExplicitSolution &item) {
            auto conditions = guards(item.conditions);
            return ExplicitSolution{replace(item.value), parameters(item.parameters), std::move(conditions)};
        };
        const auto survivors = [&](const auto &items) {
            std::decay_t<decltype(items)> result;
            for (const auto &item : items) {
                try {
                    if constexpr (std::is_same_v<std::decay_t<decltype(item)>, InitialCurve>) {
                        auto conditions = guards(item.conditions);
                        result.push_back({replace(item.equation), parameters(item.parameters),
                            std::move(conditions), item.vertical_tangent});
                    } else result.push_back(branch(item));
                } catch (const Failure &failure) {
                    if (failure.code != ErrorCode::Domain) throw;
                }
            }
            return result;
        };
        const auto bind = [&](const Expression &symbol, std::vector<Condition> &conditions) {
            auto value = replace(symbol);
            if (symbol.kind() == ExpressionKind::Symbol && value.kind() != ExpressionKind::Symbol)
                for (auto &condition : guards({{symbol, Property::Finite}}))
                    conditions.push_back(std::move(condition));
            return value;
        };
        if (const auto *linear = std::get_if<LinearSolution>(&solution)) {
            const auto &family = linear->family;
            if (family.basis.size() != linear->parameters.size())
                return Failure{ErrorCode::InvalidArgument, "invalid ODE basis dimension"};
            auto extensions = survivors(family.extensions);
            std::vector<Condition> regular;
            try {
                regular = guards(family.conditions);
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain || extensions.empty()) throw;
                return SymbolicSolution{std::move(extensions)};
            }
            LinearSolution result{{{}, replace(family.particular), std::move(regular), std::move(extensions)}, {}};
            if (linear->transform) {
                const auto &transform = *linear->transform;
                result.transform = analysis::Transform{replace(transform.value), guards(transform.conditions),
                    guards(transform.region)};
            }
            auto &basis = result.family.basis;
            auto &constants = result.parameters;
            const auto normalized = [&](Outcome<Expression> value) {
                return take(semantics::normalize(take(std::move(value)), context));
            };
            for (std::size_t i = 0; i < family.basis.size(); ++i) {
                auto bound = bind(linear->parameters[i], result.family.conditions);
                auto column = replace(family.basis[i]);
                if (bound.kind() != ExpressionKind::Symbol) {
                    auto term = normalized(multiply(std::move(bound), std::move(column), context));
                    result.family.particular = normalized(add(result.family.particular, std::move(term), context));
                    continue;
                }
                const auto existing = std::find_if(constants.begin(), constants.end(),
                    [&](const auto &old) { return same_structure(old, bound); });
                if (existing == constants.end()) {
                    constants.push_back(std::move(bound));
                    basis.push_back(std::move(column));
                } else {
                    auto &combined = basis[static_cast<std::size_t>(existing - constants.begin())];
                    combined = normalized(add(combined, std::move(column), context));
                }
            }
            return SymbolicSolution{std::move(result)};
        }
        if (const auto *item = std::get_if<ExplicitSolution>(&solution)) return SymbolicSolution{branch(*item)};
        if (const auto *factor = std::get_if<IntegratingFactor>(&solution))
            return SymbolicSolution{IntegratingFactor{replace(factor->value), guards(factor->conditions)}};
        if (const auto *conflict = std::get_if<InconsistentInitialData>(&solution))
            return SymbolicSolution{InconsistentInitialData{guards(conflict->conditions)}};
        if (const auto *implicit = std::get_if<ImplicitSolution>(&solution)) {
            const auto &family = implicit->family;
            std::optional<ImplicitSolution> regular;
            try {
                auto conditions = guards(family.conditions);
                auto level = bind(implicit->level, conditions);
                regular = ImplicitSolution{{replace(family.value), std::move(conditions), {}}, std::move(level)};
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
            auto remaining = survivors(family.equilibria);
            if (regular) {
                regular->family.equilibria = std::move(remaining);
                return SymbolicSolution{std::move(*regular)};
            }
            if (!remaining.empty()) return SymbolicSolution{std::move(remaining)};
        } else if (const auto *items = std::get_if<std::vector<InitialCurve>>(&solution)) {
            auto remaining = survivors(*items);
            if (!remaining.empty()) return SymbolicSolution{std::move(remaining)};
        } else {
            auto remaining = survivors(std::get<std::vector<ExplicitSolution>>(solution));
            if (!remaining.empty()) return SymbolicSolution{std::move(remaining)};
        }
        return Failure{ErrorCode::Domain, "substitution excludes every ODE branch"};
    });
}
} // namespace

Outcome<SymbolicSolution> specialize(const SymbolicSolution &solution, const Rule &replacement, Context &context) {
    return specialize_solution(solution, replacement, context);
}

Outcome<SymbolicSolution> specialize(const SymbolicSolution &solution, const std::vector<Rule> &replacements, Context &context) {
    return specialize_solution(solution, replacements, context);
}

Outcome<SymbolicSolution> specialize(const SymbolicSolution &solution, const lmcas::detail::Substitution &rules, Context &context) {
    return specialize_solution(solution, rules, context);
}

} // namespace lmcas::ode
