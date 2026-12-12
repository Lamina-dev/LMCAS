#include "polynomial_internal.hpp"
#include <lmcas/solve.hpp>

namespace lmcas::algebra {
using namespace polynomial_detail;

Outcome<PolynomialValue> polynomial(std::vector<Expression> values, Expression variable,
                                     CoefficientDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<PolynomialValue> {
        try {
            PolynomialWork work(std::move(variable), domain, context);
            auto coefficients = work.explicit_coefficients(std::move(values));
            return work.value(work.output(coefficients));
        } catch (const Unsupported &) {
            return Failure{ErrorCode::InvalidArgument, "unsupported polynomial coefficient"};
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::optional<PolynomialCoefficients>> coefficients(Expression expression, Expression variable,
                                                            CoefficientDomain domain, Context &context) {
    return recognized<PolynomialCoefficients>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        auto values = work.input(expression);
        for (const auto &value : values) work.measure_output(value);
        return PolynomialCoefficients{std::move(values), work.conditions()};
    });
}
Outcome<std::optional<PolynomialDivision>> div_mod(Expression dividend, Expression divisor, Expression variable,
                                                   CoefficientDomain domain, Context &context) {
    return recognized<PolynomialDivision>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        auto left = work.input(dividend), right = work.input(divisor);
        auto division = work.division(std::move(left), right, false, domain);
        auto quotient = work.output(division.quotient), remainder = work.output(division.remainder);
        work.measure_output(quotient);
        work.measure_output(remainder);
        return PolynomialDivision{std::move(quotient), std::move(remainder), work.conditions()};
    });
}
Outcome<std::optional<PolynomialPseudoDivision>> pseudo_divide(Expression dividend, Expression divisor,
    Expression variable, CoefficientDomain domain, Context &context) {
    return recognized<PolynomialPseudoDivision>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        auto left = work.input(dividend), right = work.input(divisor);
        auto division = work.division(std::move(left), right, true, domain);
        auto quotient = work.output(division.quotient), remainder = work.output(division.remainder);
        work.measure_output(quotient);
        work.measure_output(remainder);
        work.measure_output(division.multiplier);
        return PolynomialPseudoDivision{std::move(quotient), std::move(remainder),
            std::move(division.multiplier), work.conditions()};
    });
}
Outcome<std::optional<PolynomialValue>> content(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context) {
    return recognized<PolynomialValue>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        return work.value(work.content(work.input(expression), domain));
    });
}
Outcome<std::optional<PolynomialValue>> primitive_part(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context) {
    return recognized<PolynomialValue>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        return work.value(work.output(work.primitive(work.input(expression), domain)));
    });
}
Outcome<std::optional<PolynomialValue>> monic(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context) {
    return recognized<PolynomialValue>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        return work.value(work.output(work.monic(work.input(expression), domain)));
    });
}
Outcome<std::optional<PolynomialValue>> gcd(Expression left, Expression right, Expression variable,
    CoefficientDomain domain, Context &context) {
    return recognized<PolynomialValue>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        auto a = work.input(left), b = work.input(right);
        return work.value(work.output(work.gcd(std::move(a), std::move(b), domain)));
    });
}
Outcome<std::optional<PolynomialValue>> square_free_part(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context) {
    return recognized<PolynomialValue>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        return work.value(work.output(work.square_free(work.input(expression))));
    });
}
Outcome<std::optional<PolynomialValue>> resultant(Expression left, Expression right, Expression variable,
    CoefficientDomain domain, Context &context) {
    return recognized<PolynomialValue>([&] {
        PolynomialWork work(std::move(variable), domain, context);
        auto a = work.input(left), b = work.input(right);
        return work.value(work.resultant(a, b));
    });
}
Outcome<std::optional<PolynomialFactorization>> square_free_factor(Expression expression, Expression variable,
                                                                   Context &context) {
    return recognized<PolynomialFactorization>([&] {
        PolynomialWork work(std::move(variable), CoefficientDomain::Rational, context);
        auto values = work.input(expression);
        PolynomialFactorization result{values.empty() ? work.zero() : values.back(), {}, {}};
        work.square_free_factors(std::move(values), [&](const Coefficients &factor, std::size_t multiplicity) {
            work.storage(work.sum(result.factors.size(), 1));
            result.factors.push_back({work.output(factor), multiplicity});
        });
        work.measure_output(result.coefficient);
        for (const auto &factor : result.factors) work.measure_output(factor.expression);
        result.conditions = work.conditions();
        return result;
    });
}
Outcome<std::optional<RationalRoots>> rational_roots(Expression expression, Expression variable, Context &context) {
    return recognized<RationalRoots>([&] {
        auto solved = take(solve::polynomial(std::move(expression), std::move(variable),
            solve::RootDomain::Real, context));
        if (!solved) throw Unsupported{};
        RationalRoots result{std::holds_alternative<solve::AllPolynomialSolutions>(*solved) ?
            RationalRootSet::AllRationals : RationalRootSet::Finite, {},
            solve::conditions(std::move(*solved))};
        if (auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*solved)) {
            Execution execution(context);
            for (auto &root : finite->roots) {
                take(execution.step());
                if (!root.value.number_properties()) continue;
                take(execution.terms(result.roots.size() + 1));
                result.roots.push_back({std::move(root.value), root.multiplicity});
            }
        }
        return result;
    });
}

} // namespace lmcas::algebra
