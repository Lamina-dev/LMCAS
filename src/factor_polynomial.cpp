#include <lmcas/factorization.hpp>
#include <lmcas/numbers.hpp>

#include "expression_internal.hpp"

#include <limits>

namespace lmcas::algebra {
namespace {
using lmcas::detail::Execution;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void require(Outcome<void> result) {
    if (!result) throw result.error();
}
void measure_output(const Expression &value, std::size_t &nodes, Execution &execution) {
    require(lmcas::detail::measure(value, execution));
    const auto count = lmcas::detail::ExpressionAccess::get(value)->occurrences;
    if (count > std::numeric_limits<std::size_t>::max() - nodes)
        throw Failure{ErrorCode::ResourceLimit, "factorization output is too large"};
    nodes += count;
    require(execution.nodes(nodes));
}
} // namespace

Outcome<std::optional<RecombinedFactorization>> factor_polynomial(
    Expression expression, Expression variable, Context &context) {
    return lmcas::detail::guarded([&]() -> Outcome<std::optional<RecombinedFactorization>> {
        try {
            Execution execution(context);
            auto square_free = take(square_free_factor(std::move(expression), variable, context));
            if (!square_free) return std::optional<RecombinedFactorization>{};
            const auto one = take(integer(1, context));
            RecombinedFactorization result{
                {std::move(square_free->coefficient), {}, std::move(square_free->conditions)},
                one, FactorizationCompleteness::Complete};
            for (const auto &component : square_free->factors) {
                require(execution.step());
                auto values = take(coefficients(component.expression, variable, CoefficientDomain::Rational, context));
                if (!values) return std::optional<RecombinedFactorization>{};
                auto denominator = one;
                for (const auto &coefficient : values->coefficients) {
                    require(execution.step());
                    denominator = take(numbers::lcm(denominator,
                        take(numbers::rational_parts(coefficient, context)).denominator, context));
                }
                // Clearing the least common denominator of a monic Q[x]
                // polynomial gives its positive-leading primitive Z[x] associate.
                for (auto &coefficient : values->coefficients) {
                    require(execution.step());
                    coefficient = take(lmcas::multiply(std::move(coefficient), denominator, context));
                }
                const auto integral = take(polynomial(std::move(values->coefficients), variable,
                    CoefficientDomain::Integer, context)).expression;
                auto modular = take(berlekamp_factor(integral, variable, std::nullopt, context));
                if (!modular) return std::optional<RecombinedFactorization>{};
                modular->factors.front() = take(lmcas::multiply(modular->unit,
                    std::move(modular->factors.front()), context));
                auto lifted = take(hensel_lift(integral, modular->factors, variable,
                    modular->prime, std::nullopt, context));
                if (!lifted) return std::optional<RecombinedFactorization>{};
                auto combined = take(zassenhaus_combine(component.expression, *lifted, variable, context));
                if (!combined) return std::optional<RecombinedFactorization>{};
                if (combined->completeness == FactorizationCompleteness::Incomplete) {
                    result.completeness = FactorizationCompleteness::Incomplete;
                    const auto multiplicity = take(numbers::from_unsigned(component.multiplicity, context));
                    result.remaining_cofactor = take(lmcas::multiply(result.remaining_cofactor,
                        take(lmcas::power(combined->remaining_cofactor, multiplicity, context)), context));
                }
                if (combined->factorization.factors.size() >
                    std::numeric_limits<std::size_t>::max() - result.factorization.factors.size())
                    throw Failure{ErrorCode::ResourceLimit, "factorization output is too large"};
                const auto count = result.factorization.factors.size() + combined->factorization.factors.size();
                require(execution.terms(count));
                require(execution.nodes(count));
                for (auto &factor : combined->factorization.factors) {
                    require(execution.step());
                    if (factor.multiplicity > std::numeric_limits<std::size_t>::max() / component.multiplicity)
                        throw Failure{ErrorCode::ResourceLimit, "factor multiplicity overflow"};
                    result.factorization.factors.push_back({std::move(factor.expression),
                        factor.multiplicity * component.multiplicity});
                }
            }
            std::size_t output_nodes = 0;
            measure_output(result.factorization.coefficient, output_nodes, execution);
            measure_output(result.remaining_cofactor, output_nodes, execution);
            for (const auto &factor : result.factorization.factors)
                measure_output(factor.expression, output_nodes, execution);
            return std::optional<RecombinedFactorization>{std::move(result)};
        } catch (const Failure &failure) { return failure; }
    });
}

} // namespace lmcas::algebra
