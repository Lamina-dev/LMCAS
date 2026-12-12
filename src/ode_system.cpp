#include <lmcas/ode_system.hpp>
#include <lmcas/linear_algebra.hpp>

#include "ode_first_order_internal.hpp"
#include "rational_projection.hpp"

#include <algorithm>

namespace lmcas::ode {
namespace {
using algebra::CoefficientDomain;
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using strategy_detail::RealPrimitiveWork;
using semantics::Property;
using Kind = ExpressionKind;

Expression constant(const Expression &value, const Expression &variable, RealPrimitiveWork &work) {
    auto stored = work.stored_input(value);
    if (work.depends(stored, variable))
        throw Failure{ErrorCode::InvalidArgument, "ODE data must be independent of the variable"};
    return stored;
}

Coefficients state(const Expression &value, std::size_t size, const Expression &variable, RealPrimitiveWork &work) {
    take(detail::measure(value, work.execution()));
    if (value.kind() != Kind::Vector || value.child_count() != size)
        throw Failure{ErrorCode::InvalidArgument, "initial state has incompatible shape", 0, 0,
            FailureReason::DimensionMismatch};
    take(work.execution().terms(size));
    Coefficients entries;
    entries.reserve(size);
    for (std::size_t i = 0; i < size; ++i)
        entries.push_back(constant(take(value.child(i)), variable, work));
    return entries;
}

Expression homogeneous_ivp(const Coefficients &coefficients, const Coefficients &jet,
    const Expression &variable, RealPrimitiveWork &work) {
    auto family = take(constant_coefficients(coefficients, work.zero(), variable, work.context()));
    if (!family) throw Unsupported{};
    auto fitted = take(fit_initial_conditions(*family, variable, work.zero(), jet, work.context()));
    if (!fitted) throw Unsupported{};
    auto *solution = std::get_if<LinearFamily>(&*fitted);
    if (!solution || !solution->basis.empty()) throw Unsupported{};
    for (const auto &condition : solution->conditions) work.append(condition);
    return std::move(solution->particular);
}

// For monic p, g is the inverse of 1/p(s). The coefficients of
// (p(s)-p(A))/(sI-A) acting on g give exp(t A) by Cayley-Hamilton.
Coefficients exponential_polynomial(const Coefficients &p, const Expression &variable, RealPrimitiveWork &work) {
    const auto n = p.size() - 1;
    Coefficients result(n, work.zero());
    if (n == 2) {
        const auto two = take(integer(2, work.context()));
        const auto center = work.arithmetic(Kind::Divide, work.negative(p[1]), two);
        const auto square = work.arithmetic(Kind::Subtract, work.arithmetic(Kind::Multiply, center, center), p[2]);
        const auto positive = take(semantics::query(square, Property::Positive, work.context()));
        if (positive.verdict() == semantics::Verdict::Proven && positive.conditions().empty()) {
            // Real divided differences keep quadratic modes in the same radical
            // field as the initial data, without two isolated root literals.
            const auto root = work.function(Function::Sqrt, square);
            const auto mode = [&](Kind sign) {
                const auto rate = work.arithmetic(sign, center, root);
                return work.function(Function::Exp, work.arithmetic(Kind::Multiply, rate, variable));
            };
            const auto high = mode(Kind::Add), low = mode(Kind::Subtract);
            const auto scale = work.arithmetic(Kind::Divide, root, work.arithmetic(Kind::Multiply, two, square));
            result[1] = work.arithmetic(Kind::Multiply, scale, work.arithmetic(Kind::Subtract, high, low));
            result[0] = work.arithmetic(Kind::Subtract,
                work.arithmetic(Kind::Divide, work.arithmetic(Kind::Add, high, low), two),
                work.arithmetic(Kind::Multiply, center, result[1]));
            return result;
        }
    }
    result.back() = work.one();
    result.back() = homogeneous_ivp(p, result, variable, work);
    for (std::size_t k = 1; k < n; ++k) {
        auto next = work.differentiate(result[n - k], variable);
        if (!work.is_zero(p[k])) next = work.arithmetic(Kind::Add, next,
            work.arithmetic(Kind::Multiply, p[k], result.back()));
        result[n - 1 - k] = std::move(next);
    }
    return result;
}

Expression rightmost_pole(const Coefficients &denominator, algebra::polynomial_detail::PolynomialWork &polynomial,
    RealPrimitiveWork &work) {
    const auto degree = denominator.size() - 1;
    if (degree == 1) return work.arithmetic(Kind::Divide, work.negative(denominator[0]), denominator[1]);
    if (degree == 2) {
        const auto center = work.arithmetic(Kind::Divide, work.negative(denominator[1]),
            work.arithmetic(Kind::Multiply, take(integer(2, work.context())), denominator[2]));
        const auto square = work.arithmetic(Kind::Subtract, work.arithmetic(Kind::Multiply, center, center),
            work.arithmetic(Kind::Divide, denominator[0], denominator[2]));
        return work.arithmetic(Kind::Add, center, work.function(Function::RealPart, work.function(Function::Sqrt, square)));
    }
    auto roots = take(solve::polynomial(polynomial.output(denominator), polynomial.variable(),
        solve::RootDomain::Complex, work.context()));
    if (!roots) throw Unsupported{};
    auto &finite = std::get<solve::FinitePolynomialSolutions>(*roots);
    for (const auto &condition : finite.conditions) work.append(condition);
    std::optional<Expression> bound;
    for (const auto &root : finite.roots) {
        work.step();
        auto real = root.value;
        if (const auto *value = detail::algebraic(real); value && !value->properties().real)
            real = take(value->cartesian(work.execution()))[0];
        else if (real.kind() == Kind::Complex) real = take(real.child(0));
        if (!bound || take(numeric_compare(real, *bound, work.context())) > 0) bound = std::move(real);
    }
    return std::move(*bound);
}
} // namespace

Outcome<std::optional<LinearFamily>> constant_system(Expression matrix, Expression variable,
    std::optional<Expression> initial_time, std::optional<Expression> initial_state, Context &context) {
    return algebra::polynomial_detail::recognized<LinearFamily>([&] {
        RealPrimitiveWork work(context);
        work.variable(variable);
        take(detail::measure(matrix, work.execution()));
        if (matrix.kind() != Kind::Matrix || !matrix.shape()->rows || matrix.shape()->rows != matrix.shape()->cols)
            throw Failure{ErrorCode::InvalidArgument, "ODE system requires a nonempty square matrix", 0, 0,
                FailureReason::DimensionMismatch};
        if (initial_time.has_value() != initial_state.has_value())
            throw Failure{ErrorCode::InvalidArgument, "initial time and state must be supplied together"};
        const auto n = matrix.shape()->rows;
        take(work.execution().terms(matrix.child_count()));
        Coefficients entries;
        if (matrix.precision()) entries.reserve(matrix.child_count());
        for (std::size_t i = 0; i < matrix.child_count(); ++i) {
            auto entry = constant(take(matrix.child(i)), variable, work);
            if (matrix.precision()) entries.push_back(std::move(entry));
        }
        if (!entries.empty()) matrix = take(lmcas::matrix(n, n, std::move(entries), context));
        if (initial_time) *initial_time = constant(*initial_time, variable, work);
        const auto width = initial_state ? 1 : n;
        auto power = initial_state ? take(lmcas::matrix(n, 1, state(*initial_state, n, variable, work), context)) : matrix;
        auto characteristic = [&] {
            detail::AssumptionScope scope(context, work.conditions());
            return take(linear_algebra::characteristic_polynomial(matrix, variable, context));
        }();
        if (!characteristic) throw Unsupported{};
        auto p = take(algebra::coefficients(*characteristic, variable, CoefficientDomain::Symbolic, context));
        if (!p || p->coefficients.size() != n + 1) throw Unsupported{};
        for (const auto &condition : p->conditions) work.append(condition);
        std::reverse(p->coefficients.begin(), p->coefficients.end());
        // The matrix API returns det(A - s I), not det(s I - A).
        if (n % 2) for (auto &coefficient : p->coefficients) coefficient = work.negative(coefficient);
        auto factors = [&] {
            // The impulse jet is at elapsed time zero, not at the caller's time.
            detail::AssumptionScope elapsed(context, variable);
            return exponential_polynomial(p->coefficients, variable, work);
        }();
        if (initial_time) {
            strategy_detail::specialize_conditions(work.conditions(), take(rule(variable, *initial_time, context)), work);
            if (!work.is_zero(*initial_time)) {
                const auto elapsed = work.arithmetic(Kind::Subtract, variable, *initial_time);
                for (auto &factor : factors) factor = work.substitute(factor, variable, elapsed);
            }
        }
        Coefficients values(n * width, work.zero());
        const std::size_t first = initial_state ? 0 : 1;
        if (!initial_state) {
            for (std::size_t i = 0; i < n; ++i) {
                work.step();
                values[i * n + i] = factors.front();
            }
        }
        for (std::size_t k = first; k < n; ++k) {
            if (k != first) {
                detail::AssumptionScope scope(context, work.conditions());
                auto next = take(linear_algebra::multiply(matrix, power, context));
                if (!next) throw Unsupported{};
                power = std::move(*next);
            }
            for (std::size_t i = 0; i < values.size(); ++i) {
                const auto entry = take(power.child(i));
                if (const auto number = entry.number_properties(); number && number->zero) continue;
                values[i] = work.arithmetic(Kind::Add, values[i], work.arithmetic(Kind::Multiply, entry, factors[k]));
            }
        }
        for (auto &value : values) value = work.expanded(std::move(value));
        auto particular = take(vector(initial_state ? std::move(values) : Coefficients(n, work.zero()), context));
        work.measure_output(particular);
        std::vector<Expression> basis;
        if (!initial_state) {
            basis.reserve(n);
            for (std::size_t col = 0; col < n; ++col) {
                Coefficients column;
                column.reserve(n);
                for (std::size_t row = 0; row < n; ++row) {
                    work.step();
                    column.push_back(std::move(values[row * n + col]));
                }
                basis.push_back(take(vector(std::move(column), context)));
                work.measure_output(basis.back());
            }
        }
        work.measure_conditions();
        return LinearFamily{std::move(basis), std::move(particular), work.release_conditions()};
    });
}

Outcome<std::optional<LaplaceSolution>> laplace_initial_value(const std::vector<Expression> &coefficients,
    Expression forcing, Expression variable, Expression spectral, Expression initial_time,
    Expression initial_state, Context &context) {
    return algebra::polynomial_detail::recognized<LaplaceSolution>([&] {
        RealPrimitiveWork work(context);
        strategy_detail::variables(variable, spectral, work, false);
        if (!work.is_zero(constant(initial_time, variable, work)))
            throw Failure{ErrorCode::InvalidArgument, "unilateral Laplace initial time must be zero"};
        if (coefficients.size() < 2)
            throw Failure{ErrorCode::InvalidArgument, "Laplace ODE must have positive order"};
        take(work.execution().terms(coefficients.size()));
        const auto order = coefficients.size() - 1;
        const auto data = state(initial_state, order, variable, work);
        Coefficients p;
        p.reserve(coefficients.size());
        for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it) {
            auto coefficient = constant(*it, variable, work);
            if (work.depends(coefficient, spectral))
                throw Failure{ErrorCode::InvalidArgument, "ODE coefficients must be independent of the spectral variable"};
            p.push_back(std::move(coefficient));
        }
        work.require(p.back(), Property::Nonzero);
        take(detail::measure(forcing, work.execution()));
        if (work.depends(forcing, spectral) || work.depends(initial_state, spectral))
            throw Failure{ErrorCode::InvalidArgument, "ODE inputs must be independent of the spectral variable"};
        // The ordinary transform certifies the forcing on a real ray. For a
        // rational transform, the reduced poles below determine the half-plane.
        auto rhs = [&] {
            detail::AssumptionScope time(context, variable);
            detail::AssumptionScope frequency(context, spectral);
            return take(analysis::laplace(forcing, variable, spectral, context));
        }();
        if (!rhs) throw Unsupported{};
        for (const auto &condition : rhs->conditions) work.append(condition);
        algebra::polynomial_detail::RationalProjection projection(spectral, context, CoefficientDomain::Symbolic);
        auto &polynomial = projection.work();
        auto fraction = projection.input(rhs->value);
        auto &numerator = fraction.numerator;
        auto &denominator = fraction.denominator;
        // L[y^(k)] = s^k Y - sum_{j<k} s^(k-j-1) y^(j)(0).
        auto correction = polynomial.blank(order);
        for (std::size_t k = 1; k <= order; ++k) {
            if (polynomial.is_zero(p[k])) continue;
            for (std::size_t j = 0; j < k; ++j) {
                auto &term = correction[k - j - 1];
                term = work.arithmetic(Kind::Add, term, work.arithmetic(Kind::Multiply, p[k], data[j]));
            }
        }
        numerator = polynomial.combined(std::move(numerator), polynomial.convolution(correction, denominator));
        denominator = polynomial.convolution(p, denominator);
        if (numerator.size() >= denominator.size()) throw Unsupported{};
        const auto rational = [](const Expression &value) { return value.kind() == Kind::Number; };
        if (numerator.size() > 1 && std::all_of(numerator.begin(), numerator.end(), rational) &&
            std::all_of(denominator.begin(), denominator.end(), rational)) {
            const auto common = polynomial.gcd(polynomial.copy(denominator), polynomial.copy(numerator),
                CoefficientDomain::Rational);
            if (common.size() > 1) {
                numerator = polynomial.division(std::move(numerator), common, false, CoefficientDomain::Rational).quotient;
                denominator = polynomial.division(std::move(denominator), common, false, CoefficientDomain::Rational).quotient;
            }
        }
        analysis::Transform transform{work.zero(), {}, {}};
        auto solution = work.zero();
        if (!numerator.empty()) {
            transform.value = take(divide(polynomial.output(numerator), polynomial.output(denominator), context));
            const auto bound = rightmost_pole(denominator, polynomial, work);
            const auto abscissa = work.function(Function::RealPart, spectral);
            transform.region.push_back({work.arithmetic(Kind::Subtract, abscissa, bound), Property::Positive});
            // N/D = sum y^(k)(0) / s^(k+1). Matching at infinity supplies
            // the full jet for D(d/dt)y = 0, including repeated poles.
            const auto degree = denominator.size() - 1;
            auto jet = polynomial.blank(degree);
            for (std::size_t k = 0; k < degree; ++k) {
                const auto index = degree - k - 1;
                auto value = index < numerator.size() ? numerator[index] : work.zero();
                for (std::size_t j = 0; j < k; ++j)
                    value = work.arithmetic(Kind::Subtract, value,
                        work.arithmetic(Kind::Multiply, denominator[index + 1 + j], jet[j]));
                jet[k] = work.arithmetic(Kind::Divide, value, denominator.back());
            }
            std::reverse(denominator.begin(), denominator.end());
            detail::AssumptionScope time(context, variable);
            solution = homogeneous_ivp(denominator, jet, variable, work);
        }
        for (const auto &condition : polynomial.premises()) work.append(condition);
        work.require(variable, Property::Nonnegative);
        work.measure_output(transform.value);
        for (const auto &condition : transform.region) work.measure_output(condition);
        work.measure_output(solution);
        work.measure_conditions();
        for (const auto &condition : work.conditions()) {
            if (work.depends(condition.subject, variable)) continue;
            work.measure_output(condition);
            transform.conditions.push_back(condition);
        }
        return LaplaceSolution{std::move(transform), {{}, std::move(solution), work.release_conditions()}};
    });
}
} // namespace lmcas::ode
