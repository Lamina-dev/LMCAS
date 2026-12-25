#include <lmcas/numeric_root.hpp>
#include <lmcas/rules.hpp>

#include "core/expression_internal.hpp"
#include "calculus/differentiation_internal.hpp"
#include "semantics/scope.hpp"

namespace lmcas::numeric {
namespace {
template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

Callback derivative_callback(const semantics::Result &result, Expression variable, Context &context) {
    auto function = take(scalar_function(result.expression(), variable, context));
    if (result.conditions().empty()) return function;
    return [function = std::move(function), variable = std::move(variable), conditions = result.conditions()](
        const Expression &argument, Context &invocation) -> Outcome<Expression> {
        return detail::guarded([&]() -> Outcome<Expression> {
            try {
                auto replacement = take(rule(variable, argument, invocation));
                for (const auto &condition : conditions) {
                    auto bound = take(semantics::substitute(condition, replacement, invocation));
                    auto proof = take(semantics::query(bound, invocation));
                    if (proof.verdict() != semantics::Verdict::Proven || !proof.conditions().empty())
                        return Failure{ErrorCode::Domain, "derivative premise is unresolved or violated at the sample"};
                }
                return function(argument, invocation);
            } catch (const Failure &error) {
                return error;
            }
        });
    };
}
} // namespace

Outcome<RootSearch> roots(Expression expression, Expression variable, const RootControls &controls,
    std::optional<Expression> initial, std::optional<std::size_t> maximum_roots,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<RootSearch> {
        try {
            detail::Execution execution(context);
            take(execution.decimal_context(precision));
            take(detail::measure(expression, execution));
            take(detail::measure(variable, execution));
            if (variable.kind() != ExpressionKind::Symbol)
                return Failure{ErrorCode::InvalidArgument, "root variable must be a Symbol"};
            if (maximum_roots && *maximum_roots == 0)
                return RootSearch(FiniteRootApproximations{{}, false});
            auto exact_roots = take(solve::polynomial(expression, variable, solve::RootDomain::Real, context));
            if (exact_roots) {
                if (auto *all = std::get_if<solve::AllPolynomialSolutions>(&*exact_roots))
                    return RootSearch(std::move(*all));
                FiniteRootApproximations result{{}, true, solve::conditions(std::move(*exact_roots))};
                if (const auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*exact_roots)) {
                    auto count = finite->roots.size();
                    if (maximum_roots && count > *maximum_roots) {
                        count = *maximum_roots;
                        result.complete = false;
                    }
                    take(execution.nodes(count));
                    result.roots.reserve(count);
                    for (std::size_t i = 0; i < count; ++i) {
                        const auto &source = finite->roots[i];
                        result.roots.push_back({take(approximate(source.value, precision, context)), source.multiplicity});
                    }
                }
                return RootSearch(std::move(result));
            }
            auto function = take(scalar_function(expression, variable, context));
            auto differentiated = [&]() {
                detail::AssumptionScope scope(context, variable);
                return take(detail::differentiate_with_conditions(expression, variable, context));
            }();
            Callback derivative;
            if (differentiated.kind() != semantics::ResultKind::Unevaluated)
                derivative = derivative_callback(differentiated, variable, context);
            if (!initial) initial = take(integer(0, context));
            RootProblem request{RootMethod::Newton, controls, std::move(function), std::move(derivative),
                std::move(initial), std::nullopt, std::nullopt, std::nullopt};
            return RootSearch(take(root(request, precision, context)));
        } catch (const Failure &error) {
            return error;
        }
    });
}

} // namespace lmcas::numeric
