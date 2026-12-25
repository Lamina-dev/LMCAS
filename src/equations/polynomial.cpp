#include <lmcas/solve.hpp>

#include "algebra/algebraic_root.hpp"
#include "algebra/polynomial_internal.hpp"

namespace lmcas::algebra::polynomial_detail {
namespace {
using solve::RootDomain;

std::vector<Expression> component_roots(Coefficients coefficients, RootDomain domain, PolynomialWork &work) {
    auto &context = work.context();
    if (coefficients.size() == 2) {
        work.storage(1);
        return {take(negate(coefficients.front(), context))};
    }
    if (coefficients.size() == 3) {
        const auto two = take(integer(2, context));
        const auto four = take(integer(4, context));
        auto discriminant = take(subtract(take(multiply(coefficients[1], coefficients[1], context)),
            take(multiply(four, coefficients[0], context)), context));
        const bool nonreal = discriminant.number_properties()->signbit;
        if (nonreal && domain == RootDomain::Real) return {};
        if (nonreal) discriminant = take(negate(discriminant, context));
        const auto parts = take(numbers::rational_parts(discriminant, context));
        const auto numerator = take(numbers::integer_sqrt(parts.numerator, context));
        const auto denominator = take(numbers::integer_sqrt(parts.denominator, context));
        if (take(numeric_equal(take(multiply(numerator, numerator, context)), parts.numerator, context)) &&
            take(numeric_equal(take(multiply(denominator, denominator, context)), parts.denominator, context))) {
            const auto center = take(divide(take(negate(coefficients[1], context)), two, context));
            const auto offset = take(divide(numerator, take(multiply(two, denominator, context)), context));
            work.storage(2);
            if (nonreal) return {take(complex(center, take(negate(offset, context)), context)),
                                 take(complex(center, offset, context))};
            return {take(subtract(center, offset, context)), take(add(center, offset, context))};
        }
    }
    detail::Execution execution(context);
    return take(detail::AlgebraicRoot::create_batch(std::move(coefficients), domain == RootDomain::Real, execution));
}
} // namespace

std::vector<solve::PolynomialRoot> PolynomialWork::roots(Coefficients values, RootDomain domain,
                                                         bool monic_square_free) {
    std::vector<solve::PolynomialRoot> result;
    const auto append = [&](Coefficients factor, std::size_t multiplicity) {
        auto points = component_roots(std::move(factor), domain, *this);
        storage(sum(result.size(), points.size()));
        for (auto &point : points) result.push_back({std::move(point), multiplicity});
    };
    if (monic_square_free) append(std::move(values), 1);
    else square_free_factors(std::move(values), append);
    return result;
}
} // namespace lmcas::algebra::polynomial_detail

namespace lmcas::solve {

Outcome<std::optional<PolynomialSolutions>> polynomial(Expression expression, Expression variable,
                                                        RootDomain domain, Context &context) {
    return algebra::polynomial_detail::recognized<PolynomialSolutions>([&]() -> PolynomialSolutions {
        algebra::polynomial_detail::PolynomialWork work(variable, algebra::CoefficientDomain::Rational, context);
        if (domain != RootDomain::Real && domain != RootDomain::Complex)
            throw Failure{ErrorCode::InvalidArgument, "invalid polynomial root domain"};
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        auto coefficients = work.input(expression);
        if (coefficients.empty()) return AllPolynomialSolutions{domain, work.conditions()};
        auto roots = work.roots(std::move(coefficients), domain);
        if (roots.empty()) return NoPolynomialSolutions{work.conditions()};
        for (const auto &root : roots) work.measure_output(root.value);
        return FinitePolynomialSolutions{std::move(roots), work.conditions()};
    });
}

} // namespace lmcas::solve
