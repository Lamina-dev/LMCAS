#include <lmcas/linear_algebra.hpp>
#include <lmcas/ode.hpp>
#include <lmcas/ode_classification.hpp>
#include <lmcas/ode_first_order.hpp>
#include <lmcas/solve.hpp>

#include "first_order_internal.hpp"
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>

namespace lmcas::ode {
namespace {
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using calculus::ConditionalWork;
using semantics::Property;

Expression stored_real(const Expression &value, detail::Execution &execution) {
    take(detail::measure(value, execution));
    const auto *real = take(detail::numeric_real(value, execution));
    const auto *number = real ? detail::number(*real) : nullptr;
    if (!number || !number->is_finite()) throw Unsupported{};
    return take(detail::make_number(number->exact_value(execution), execution));
}

struct ComplexCoefficient {
    Expression real, imaginary;
};

struct ForcingTerm {
    Expression rate, frequency, phase;
    Coefficients real, imaginary;
};
using LinearForcing = std::vector<ForcingTerm>;

Expression scalar_sum(const Expression &a, const Expression &b, PolynomialWork &work) {
    return work.normal(take(add(a, b, work.context())));
}
Expression scalar_difference(const Expression &a, const Expression &b, PolynomialWork &work) {
    return work.normal(take(subtract(a, b, work.context())));
}
Expression scalar_product(const Expression &a, const Expression &b, PolynomialWork &work) {
    if (const auto properties = a.number_properties(); properties && properties->zero) return work.zero();
    if (const auto properties = b.number_properties(); properties && properties->zero) return work.zero();
    return work.normal(take(multiply(a, b, work.context())));
}
Expression scalar_quotient(const Expression &a, const Expression &b, PolynomialWork &work) {
    return work.normal(take(divide(a, b, work.context())));
}
ComplexCoefficient complex_sum(const ComplexCoefficient &a, const ComplexCoefficient &b, PolynomialWork &work) {
    return {scalar_sum(a.real, b.real, work), scalar_sum(a.imaginary, b.imaginary, work)};
}
ComplexCoefficient complex_product(const ComplexCoefficient &a, const ComplexCoefficient &b, PolynomialWork &work) {
    return {scalar_difference(scalar_product(a.real, b.real, work),
                scalar_product(a.imaginary, b.imaginary, work), work),
            scalar_sum(scalar_product(a.real, b.imaginary, work),
                scalar_product(a.imaginary, b.real, work), work)};
}
Expression complex_norm(const ComplexCoefficient &value, PolynomialWork &work) {
    return scalar_sum(scalar_product(value.real, value.real, work),
        scalar_product(value.imaginary, value.imaginary, work), work);
}
ComplexCoefficient complex_quotient(const ComplexCoefficient &a, const ComplexCoefficient &b,
    PolynomialWork &work) {
    if (work.is_zero(b.imaginary))
        return {scalar_quotient(a.real, b.real, work), scalar_quotient(a.imaginary, b.real, work)};
    if (work.is_zero(b.real))
        return {scalar_quotient(a.imaginary, b.imaginary, work),
            work.normal(take(negate(scalar_quotient(a.real, b.imaginary, work), work.context())))};
    const auto norm = complex_norm(b, work);
    return {scalar_quotient(scalar_sum(scalar_product(a.real, b.real, work),
                scalar_product(a.imaginary, b.imaginary, work), work), norm, work),
            scalar_quotient(scalar_difference(scalar_product(a.imaginary, b.real, work),
                scalar_product(a.real, b.imaginary, work), work), norm, work)};
}

Expression real_parameter(Expression value, const Expression &variable,
    PolynomialWork &work, detail::Execution &execution) {
    if (take(detail::occurs_free(value, variable, execution))) throw Unsupported{};
    if (detail::number(value)) return stored_real(value, execution);
    ConditionalWork scalar(work.context());
    value = scalar.stored_scalar(std::move(value));
    for (const auto &condition : scalar.conditions()) work.append(condition);
    const auto real = take(semantics::query(value, Property::Real, work.context()));
    const auto finite = take(semantics::query(value, Property::Finite, work.context()));
    if (real.verdict() == semantics::Verdict::Disproven ||
        finite.verdict() == semantics::Verdict::Disproven) throw Unsupported{};
    work.require(value, Property::Real);
    work.require(value, Property::Finite);
    return value;
}

std::array<Expression, 2> affine_phase(const Expression &value, const Expression &variable,
    PolynomialWork &work, detail::Execution &execution) {
    const auto projected = take(algebra::coefficients(value, variable,
        algebra::CoefficientDomain::Symbolic, work.context()));
    if (!projected || projected->coefficients.size() > 2) throw Unsupported{};
    for (const auto &condition : projected->conditions) work.append(condition);
    const auto &values = projected->coefficients;
    return {values.size() == 2 ? real_parameter(values[1], variable, work, execution) : work.zero(),
        values.empty() ? work.zero() : real_parameter(values[0], variable, work, execution)};
}

void append_forcing(LinearForcing &terms, ForcingTerm term, PolynomialWork &work,
    detail::Execution &execution) {
    work.trim(term.real);
    work.trim(term.imaginary);
    if (term.real.empty() && term.imaginary.empty()) return;
    if (work.is_zero(term.frequency)) {
        term.frequency = work.zero();
        if (!work.is_zero(term.phase)) {
            const auto cosine = work.normal(take(apply(Function::Cos, term.phase, work.context())));
            const auto sine = work.normal(take(apply(Function::Sin, term.phase, work.context())));
            term.real = work.combined(work.convolution(term.real, {cosine}),
                work.convolution(term.imaginary, {sine}), true);
        }
        term.phase = work.zero();
        term.imaginary.clear();
        if (term.real.empty()) return;
    }
    std::optional<Expression> opposite_frequency, opposite_phase;
    for (auto &old : terms) {
        work.step();
        if (!take(detail::structural_equal(old.rate, term.rate, execution))) continue;
        if (take(detail::structural_equal(old.frequency, term.frequency, execution)) &&
            take(detail::structural_equal(old.phase, term.phase, execution))) {
            old.real = work.combined(std::move(old.real), term.real);
            old.imaginary = work.combined(std::move(old.imaginary), term.imaginary);
            return;
        }
        if (!opposite_frequency) opposite_frequency = work.normal(take(negate(term.frequency, work.context())));
        if (!opposite_phase) opposite_phase = work.normal(take(negate(term.phase, work.context())));
        if (take(detail::structural_equal(old.frequency, *opposite_frequency, execution)) &&
            take(detail::structural_equal(old.phase, *opposite_phase, execution))) {
            old.real = work.combined(std::move(old.real), term.real);
            old.imaginary = work.combined(std::move(old.imaginary), term.imaginary, true);
            return;
        }
    }
    work.storage(work.sum(terms.size(), 1));
    terms.push_back(std::move(term));
}

std::array<Coefficients, 2> polynomial_product(const ForcingTerm &a, const ForcingTerm &b,
    bool conjugate, PolynomialWork &work) {
    auto real = work.combined(work.convolution(a.real, b.real),
        work.convolution(a.imaginary, b.imaginary), !conjugate);
    auto imaginary = work.combined(work.convolution(a.imaginary, b.real),
        work.convolution(a.real, b.imaginary), conjugate);
    return {std::move(real), std::move(imaginary)};
}

LinearForcing forcing_product(const LinearForcing &left, const LinearForcing &right,
    PolynomialWork &work, detail::Execution &execution) {
    LinearForcing result;
    for (const auto &a : left) for (const auto &b : right) {
        work.step();
        const auto rate = scalar_sum(a.rate, b.rate, work);
        if (work.is_zero(a.frequency) && a.imaginary.empty()) {
            append_forcing(result, {rate, b.frequency, b.phase, work.convolution(a.real, b.real),
                work.convolution(a.real, b.imaginary)}, work, execution);
        } else if (work.is_zero(b.frequency) && b.imaginary.empty()) {
            append_forcing(result, {rate, a.frequency, a.phase, work.convolution(a.real, b.real),
                work.convolution(a.imaginary, b.real)}, work, execution);
        } else {
            const auto two = take(integer(2, work.context()));
            for (const bool conjugate : {false, true}) {
                auto values = polynomial_product(a, b, conjugate, work);
                append_forcing(result, {rate, conjugate ?
                    scalar_difference(a.frequency, b.frequency, work) :
                    scalar_sum(a.frequency, b.frequency, work),
                    conjugate ? scalar_difference(a.phase, b.phase, work) : scalar_sum(a.phase, b.phase, work),
                    work.scale_divide(std::move(values[0]), two, algebra::CoefficientDomain::Symbolic),
                    work.scale_divide(std::move(values[1]), two, algebra::CoefficientDomain::Symbolic)},
                    work, execution);
            }
        }
    }
    return result;
}

LinearForcing recognize_forcing(const Expression &value, const Expression &variable,
    bool euler, PolynomialWork &work, detail::Execution &execution) {
    ConditionalWork scalar(work.context());
    const auto input = euler ? scalar.stored_input(value) : scalar.stored_scalar(value);
    for (const auto &condition : scalar.conditions()) work.append(condition);
    const auto is_radius = [&](const Expression &base) {
        return take(detail::structural_equal(base.function() == Function::Abs ? take(base.child(0)) : base,
            variable, execution));
    };
    const auto visit = [&](const auto &self, const Expression &current) -> LinearForcing {
        detail::Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        work.step();
        // D = x d/dx. Keep each eigenfactor in the amplitude as well as its
        // rate: x^k and |x|^k have the same rate but differ on the negative ray.
        const bool radial = euler && take(detail::occurs_free(current, variable, execution));
        if (radial) {
            if (is_radius(current))
                return {{work.one(), work.zero(), work.zero(), {current}, {}}};
            if (current.function() == Function::Ln && is_radius(take(current.child(0))))
                return {{work.zero(), work.zero(), work.zero(), {work.zero(), work.one()}, {}}};
            if (current.function() == Function::Sqrt && is_radius(take(current.child(0))))
                return {{scalar_quotient(work.one(), take(integer(2, work.context())), work),
                    work.zero(), work.zero(), {current}, {}}};
            if (current.kind() == ExpressionKind::Power) {
                const auto base = take(current.child(0));
                const auto exponent = real_parameter(take(current.child(1)), variable, work, execution);
                if (is_radius(base))
                    return {{exponent, work.zero(), work.zero(), {current}, {}}};
                const auto properties = exponent.number_properties();
                if (!properties || !properties->integer || properties->signbit) throw Unsupported{};
                auto power = work.exponent_size(exponent);
                auto factor = self(self, base);
                LinearForcing result{{work.zero(), work.zero(), work.zero(), {work.one()}, {}}};
                while (power) {
                    if (power & 1U) result = forcing_product(result, factor, work, execution);
                    power >>= 1U;
                    if (power) factor = forcing_product(factor, factor, work, execution);
                }
                return result;
            }
        }
        if (const auto function = current.function();
            function == Function::Sin || function == Function::Cos || function == Function::Exp) {
            const auto argument = take(current.child(0));
            const auto phase = [&]() -> std::array<Expression, 2> {
                if (!radial) return affine_phase(argument, variable, work, execution);
                const auto terms = self(self, argument);
                if (terms.empty()) return {work.zero(), work.zero()};
                const auto &term = terms.front();
                if (terms.size() != 1 || !work.is_zero(term.rate) || !work.is_zero(term.frequency) ||
                    term.real.size() > 2) throw Unsupported{};
                return {term.real.size() == 2 ? term.real[1] : work.zero(),
                    term.real.empty() ? work.zero() : term.real[0]};
            }();
            if (radial && *function == Function::Exp)
                return {{phase[0], work.zero(), work.zero(), {current}, {}}};
            if (*function == Function::Exp)
                return {{phase[0], work.zero(), work.zero(), {work.normal(take(apply(Function::Exp,
                    phase[1], work.context())))}, {}}};
            LinearForcing result;
            append_forcing(result, {work.zero(), phase[0], phase[1],
                *function == Function::Cos ? Coefficients{work.one()} : Coefficients{},
                *function == Function::Sin ?
                    Coefficients{work.normal(take(negate(work.one(), work.context())))} : Coefficients{}},
                work, execution);
            return result;
        }
        if (!radial) {
            auto projected = take(algebra::coefficients(current, variable,
                algebra::CoefficientDomain::Symbolic, work.context()));
            if (projected) {
                for (const auto &condition : projected->conditions) work.append(condition);
                for (auto &coefficient : projected->coefficients)
                    coefficient = real_parameter(std::move(coefficient), variable, work, execution);
                LinearForcing result;
                append_forcing(result, {work.zero(), work.zero(), work.zero(),
                    std::move(projected->coefficients), {}}, work, execution);
                return result;
            }
        }
        switch (current.kind()) {
        case ExpressionKind::NaryAdd: case ExpressionKind::NaryMultiply: {
            auto result = self(self, take(current.child(0)));
            for (std::size_t i = 1; i < current.child_count(); ++i) {
                auto factor = self(self, take(current.child(i)));
                if (current.kind() == ExpressionKind::NaryMultiply)
                    result = forcing_product(result, factor, work, execution);
                else for (auto &term : factor) append_forcing(result, std::move(term), work, execution);
            }
            return result;
        }
        case ExpressionKind::Add: case ExpressionKind::Subtract: {
            auto result = self(self, take(current.child(0)));
            auto right = self(self, take(current.child(1)));
            for (auto &term : right) {
                if (current.kind() == ExpressionKind::Subtract) {
                    for (auto &coefficient : term.real)
                        coefficient = work.normal(take(negate(coefficient, work.context())));
                    for (auto &coefficient : term.imaginary)
                        coefficient = work.normal(take(negate(coefficient, work.context())));
                }
                append_forcing(result, std::move(term), work, execution);
            }
            return result;
        }
        case ExpressionKind::Negate: {
            auto result = self(self, take(current.child(0)));
            for (auto &term : result) {
                for (auto &coefficient : term.real)
                    coefficient = work.normal(take(negate(coefficient, work.context())));
                for (auto &coefficient : term.imaginary)
                    coefficient = work.normal(take(negate(coefficient, work.context())));
            }
            return result;
        }
        case ExpressionKind::Multiply:
            return forcing_product(self(self, take(current.child(0))), self(self, take(current.child(1))),
                work, execution);
        case ExpressionKind::Divide: {
            auto divisor = take(current.child(1));
            auto rate = work.zero();
            if (radial && take(detail::occurs_free(divisor, variable, execution))) {
                const auto terms = self(self, divisor);
                if (terms.size() != 1 || !work.is_zero(terms.front().frequency) ||
                    terms.front().real.size() != 1) throw Unsupported{};
                rate = terms.front().rate;
                divisor = terms.front().real.front();
            } else divisor = real_parameter(divisor, variable, work, execution);
            work.require(divisor, Property::Nonzero);
            auto result = self(self, take(current.child(0)));
            for (auto &term : result) {
                if (!work.is_zero(rate)) term.rate = scalar_difference(term.rate, rate, work);
                term.real = work.scale_divide(std::move(term.real), divisor, algebra::CoefficientDomain::Symbolic);
                term.imaginary = work.scale_divide(std::move(term.imaginary), divisor, algebra::CoefficientDomain::Symbolic);
            }
            return result;
        }
        default: throw Unsupported{};
        }
    };
    return visit(visit, input);
}

// P(D+lambda) is triangular on polynomials. Fixing the first m amplitude
// coefficients to zero selects a particular solution at a root of order m.
Expression forcing_particular(const Coefficients &polynomial, const ForcingTerm &term,
    const Expression &variable, PolynomialWork &work, detail::Execution &execution,
    std::size_t maximum_multiplicity, bool euler) {
    const ComplexCoefficient lambda{term.rate, term.frequency};
    const ComplexCoefficient zero{work.zero(), work.zero()};
    work.storage(polynomial.size());
    std::vector<ComplexCoefficient> shifted(polynomial.size(), zero);
    shifted[0].real = polynomial.back();
    std::size_t degree = 0;
    for (std::size_t k = polynomial.size() - 1; k-- > 0;) {
        ++degree;
        for (std::size_t j = degree + 1; j-- > 0;) {
            const auto previous = j ? shifted[j - 1] : ComplexCoefficient{polynomial[k], work.zero()};
            shifted[j] = complex_sum(complex_product(lambda, shifted[j], work), previous, work);
        }
    }
    const auto solve_at = [&](const auto &self, std::size_t multiplicity,
        const std::vector<semantics::Condition> &premises) -> Expression {
        detail::Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        detail::AssumptionScope region(work.context(), premises);
        if (multiplicity == shifted.size())
            throw Failure{ErrorCode::InternalInvariant, "nonzero characteristic has infinite root multiplicity"};
        const auto &pivot = shifted[multiplicity];
        const bool real_zero = work.is_zero(pivot.real), imaginary_zero = work.is_zero(pivot.imaginary);
        if (real_zero && imaginary_zero) return self(self, multiplicity + 1, premises);
        const auto norm = complex_norm(pivot, work);
        const auto proof = take(semantics::query(norm, Property::Nonzero, work.context()));
        const auto zero_branch = [&] {
            auto next = premises;
            if (!real_zero) next.push_back({pivot.real, Property::Zero});
            if (!imaginary_zero) next.push_back({pivot.imaginary, Property::Zero});
            return self(self, multiplicity + 1, next);
        };
        if (proof.verdict() == semantics::Verdict::Disproven && proof.conditions().empty()) return zero_branch();
        const auto regular = [&] {
            PolynomialWork branch(work.variable(), algebra::CoefficientDomain::Symbolic, work.context());
            detail::AssumptionScope source(work.context(), work.premises());
            const std::vector<semantics::Condition> nonzero{{norm, Property::Nonzero}};
            detail::AssumptionScope scope(work.context(), nonzero);
            const auto count = std::max(term.real.size(), term.imaginary.size());
            const auto size = branch.sum(count, multiplicity);
            branch.storage(size);
            std::vector<ComplexCoefficient> coefficients(size, zero);
            for (std::size_t row = count; row-- > 0;) {
                ComplexCoefficient rhs{row < term.real.size() ? term.real[row] : branch.zero(),
                    row < term.imaginary.size() ? term.imaginary[row] : branch.zero()};
                auto factorial = branch.one(), pivot_factor = branch.one();
                const auto last = std::min(shifted.size() - 1, coefficients.size() - 1 - row);
                for (std::size_t derivative = 0; derivative <= last; ++derivative) {
                    branch.step();
                    if (derivative)
                        factorial = scalar_product(factorial,
                            take(numbers::from_unsigned(branch.sum(row, derivative), branch.context())), branch);
                    if (derivative == multiplicity) pivot_factor = factorial;
                    if (derivative <= multiplicity) continue;
                    const auto contribution = complex_product(shifted[derivative], coefficients[row + derivative], branch);
                    rhs.real = scalar_difference(rhs.real, scalar_product(factorial, contribution.real, branch), branch);
                    rhs.imaginary = scalar_difference(rhs.imaginary,
                        scalar_product(factorial, contribution.imaginary, branch), branch);
                }
                const auto denominator = ComplexCoefficient{scalar_product(pivot_factor, pivot.real, branch),
                    scalar_product(pivot_factor, pivot.imaginary, branch)};
                coefficients[row + multiplicity] = complex_quotient(rhs, denominator, branch);
            }
            auto real = branch.blank(coefficients.size()), imaginary = branch.blank(coefficients.size());
            for (std::size_t i = 0; i < coefficients.size(); ++i) {
                real[i] = std::move(coefficients[i].real);
                imaginary[i] = std::move(coefficients[i].imaginary);
            }
            auto result = branch.evaluated(real, variable);
            if (!branch.is_zero(term.frequency) || !branch.is_zero(term.phase)) {
                const auto phase = scalar_sum(scalar_product(term.frequency, variable, branch), term.phase, branch);
                result = scalar_difference(scalar_product(result,
                    take(apply(Function::Cos, phase, branch.context())), branch),
                    scalar_product(branch.evaluated(imaginary, variable),
                        take(apply(Function::Sin, phase, branch.context())), branch), branch);
            }
            if (!euler && !branch.is_zero(term.rate))
                result = scalar_product(take(apply(Function::Exp,
                    scalar_product(term.rate, variable, branch), branch.context())), result, branch);
            // Nonzero pivot norms and factorials certify every coefficient division.
            // The caller checks the domain of the assembled piecewise result.
            return result;
        };
        const auto value = regular();
        // Maximal characteristic multiplicity certifies the final resonance pivot.
        if (multiplicity == maximum_multiplicity ||
            (proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty())) return value;
        const auto real_nonzero = take(relations::relation(RelationOp::NotEqual, pivot.real, work.zero(), work.context()));
        const auto imaginary_nonzero = take(relations::relation(RelationOp::NotEqual,
            pivot.imaginary, work.zero(), work.context()));
        const auto guard = real_zero ? imaginary_nonzero : imaginary_zero ? real_nonzero :
            take(relations::logical_or(real_nonzero, imaginary_nonzero, work.context()));
        return take(piecewise({{value, guard}}, zero_branch(), work.context()));
    };
    return solve_at(solve_at, 0, {});
}

std::vector<Expression> symbolic_basis(const Coefficients &polynomial, const Expression &variable,
    PolynomialWork &work, std::size_t &maximum_multiplicity) {
    const auto exponential = [&](const Expression &rate) {
        return work.normal(take(apply(Function::Exp, scalar_product(rate, variable, work), work.context())));
    };
    if (polynomial.size() == 2)
        return {exponential(work.normal(take(negate(polynomial[0], work.context()))))};
    if (polynomial.size() != 3) throw Unsupported{};
    const auto two = take(integer(2, work.context())), four = take(integer(4, work.context()));
    const auto center = scalar_quotient(work.normal(take(negate(polynomial[1], work.context()))), two, work);
    const auto discriminant = scalar_difference(scalar_product(polynomial[1], polynomial[1], work),
        scalar_product(four, polynomial[0], work), work);
    const auto branch = [&](Property sign) -> std::vector<Expression> {
        const std::vector<semantics::Condition> premise{{discriminant, sign}};
        detail::AssumptionScope scope(work.context(), premise);
        if (sign == Property::Zero) {
            const auto envelope = exponential(center);
            return {envelope, scalar_product(variable, envelope, work)};
        }
        const auto radicand = sign == Property::Positive ? discriminant :
            work.normal(take(negate(discriminant, work.context())));
        const auto root = scalar_quotient(take(apply(Function::Sqrt, radicand, work.context())), two, work);
        if (sign == Property::Positive)
            return {exponential(scalar_sum(center, root, work)), exponential(scalar_difference(center, root, work))};
        const auto envelope = exponential(center), phase = scalar_product(root, variable, work);
        return {scalar_product(envelope, take(apply(Function::Cos, phase, work.context())), work),
            scalar_product(envelope, take(apply(Function::Sin, phase, work.context())), work)};
    };
    for (const auto sign : {Property::Positive, Property::Zero, Property::Negative}) {
        const auto proof = take(semantics::query(discriminant, sign, work.context()));
        if (proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty()) {
            maximum_multiplicity = sign == Property::Zero ? 2 : 1;
            return branch(sign);
        }
    }
    const auto positive = branch(Property::Positive), repeated = branch(Property::Zero), negative = branch(Property::Negative);
    const auto above = take(relations::relation(RelationOp::Greater, discriminant, work.zero(), work.context()));
    const auto equal = take(relations::relation(RelationOp::Equal, discriminant, work.zero(), work.context()));
    return {take(piecewise({{positive[0], above}, {repeated[0], equal}}, negative[0], work.context())),
        take(piecewise({{positive[1], above}, {repeated[1], equal}}, negative[1], work.context()))};
}

Coefficients characteristic(Coefficients coefficients, bool euler, PolynomialWork &work) {
    if (!euler) return coefficients;
    auto result = work.blank(coefficients.size());
    Coefficients falling{work.one()};
    for (std::size_t order = 0; order < coefficients.size(); ++order) {
        work.step();
        if (!work.is_zero(coefficients[order])) {
            for (std::size_t i = 0; i < falling.size(); ++i) {
                work.step();
                result[i] = take(add(result[i],
                    take(multiply(coefficients[order], falling[i], work.context())), work.context()));
            }
        }
        if (order + 1 < coefficients.size()) {
            const auto shift = take(numbers::from_unsigned(order, work.context()));
            falling = work.convolution(falling, {take(negate(shift, work.context())), work.one()});
        }
    }
    return result;
}

std::array<Expression, 2> coordinates(const Expression &value, PolynomialWork &work,
                                     detail::Execution &execution) {
    if (const auto *root = detail::algebraic(value)) {
        if (root->properties().real) return {value, work.zero()};
        return take(root->cartesian(execution));
    }
    if (value.kind() == ExpressionKind::Complex)
        return {take(value.child(0)), take(value.child(1))};
    return {value, work.zero()};
}

LinearFamily linear_family(const std::vector<Expression> &input, const Expression &forcing,
                           const Expression &variable, bool euler, Context &context) {
    PolynomialWork work(variable, algebra::CoefficientDomain::Symbolic, context);
    detail::Execution execution(context);
    if (input.empty()) throw Failure{ErrorCode::InvalidArgument, "ODE coefficients must not be empty"};
    work.storage(input.size());
    Coefficients coefficients;
    coefficients.reserve(input.size());
    for (auto it = input.rbegin(); it != input.rend(); ++it)
        coefficients.push_back(real_parameter(*it, variable, work, execution));
    work.trim(coefficients);
    if (coefficients.empty()) throw Unsupported{};

    const auto order = coefficients.size() - 1;
    auto polynomial = characteristic(std::move(coefficients), euler, work);
    const auto leading = polynomial.back();
    polynomial = work.scale_divide(std::move(polynomial), leading, algebra::CoefficientDomain::Symbolic);
    bool rational = true;
    for (const auto &coefficient : polynomial)
        if (!detail::number(coefficient)) { rational = false; break; }
    if (!rational && order > 2) throw Unsupported{};
    work.require(variable, Property::Real);
    if (euler && order) work.require(variable, Property::Nonzero);
    auto premises = work.conditions();
    detail::AssumptionScope declared(context, premises);

    std::optional<Expression> absolute;
    const auto magnitude = [&]() -> Expression {
        if (!absolute) absolute = work.normal(take(apply(Function::Abs, variable, context)));
        return *absolute;
    };
    std::optional<Expression> logarithm;
    const auto coordinate = [&]() -> Expression {
        if (!euler) return variable;
        if (!logarithm) logarithm = work.normal(take(apply(Function::Ln, magnitude(), context)));
        return *logarithm;
    };
    const auto integer_power = [&](const Expression &base, std::size_t exponent) -> Expression {
        if (!exponent) return work.one();
        if (exponent == 1) return base;
        return take(power(base, take(numbers::from_unsigned(exponent, context)), context));
    };

    LinearFamily family{{}, work.zero(), {}};
    std::size_t maximum_multiplicity = order;

    if (order && !rational) {
        family.basis = symbolic_basis(polynomial, coordinate(), work, maximum_multiplicity);
    } else if (order) {
        maximum_multiplicity = 0;
        auto solved = take(solve::polynomial(work.output(polynomial), variable, solve::RootDomain::Complex, context));
        if (!solved) throw Unsupported{};
        const auto *roots = std::get_if<solve::FinitePolynomialSolutions>(&*solved);
        if (!roots) throw Failure{ErrorCode::InternalInvariant, "nonconstant ODE characteristic has no finite roots"};
        for (const auto &condition : roots->conditions) work.append(condition);
        work.storage(order);
        family.basis.reserve(order);
        for (const auto &root : roots->roots) {
            work.step();
            const auto parts = coordinates(root.value, work, execution);
            const int sign = take(numeric_compare(parts[1], work.zero(), context));
            if (sign < 0) continue;
            if (root.multiplicity > maximum_multiplicity) maximum_multiplicity = root.multiplicity;
            auto envelope = work.one();
            if (!work.is_zero(parts[0])) {
                if (euler) {
                    const auto integral = take(semantics::query(parts[0], Property::Integer, context)).verdict();
                    envelope = take(power(integral == semantics::Verdict::Proven ? variable : magnitude(),
                                          parts[0], context));
                } else {
                    envelope = take(apply(Function::Exp, take(multiply(parts[0], variable, context)), context));
                }
            }
            std::optional<Expression> cosine, sine;
            if (sign > 0) {
                const auto phase = take(multiply(parts[1], coordinate(), context));
                cosine = take(apply(Function::Cos, phase, context));
                sine = take(apply(Function::Sin, phase, context));
            }
            auto repeated = work.one();
            for (std::size_t degree = 0; degree < root.multiplicity; ++degree) {
                work.step();
                auto term = work.normal(take(multiply(envelope, repeated, context)));
                if (sign > 0) {
                    family.basis.push_back(work.normal(take(multiply(term, *cosine, context))));
                    family.basis.push_back(work.normal(take(multiply(term, *sine, context))));
                } else {
                    family.basis.push_back(std::move(term));
                }
                if (degree + 1 < root.multiplicity)
                    repeated = integer_power(coordinate(), degree + 1);
            }
        }
        if (family.basis.size() != order)
            throw Failure{ErrorCode::InternalInvariant, "ODE characteristic multiplicities do not span the order"};
    }
    auto rhs = recognize_forcing(forcing, variable, euler, work, execution);
    for (auto &term : rhs) {
        term.real = work.scale_divide(std::move(term.real), leading, algebra::CoefficientDomain::Symbolic);
        term.imaginary = work.scale_divide(std::move(term.imaginary), leading, algebra::CoefficientDomain::Symbolic);
        if (!term.real.empty() || !term.imaginary.empty())
            family.particular = scalar_sum(family.particular,
                forcing_particular(polynomial, term, coordinate(), work, execution, maximum_multiplicity, euler), work);
    }
    for (const auto &basis : family.basis) {
        if (!rational) work.require(basis, Property::Defined);
        work.measure_output(basis);
    }
    work.require(family.particular, Property::Defined);
    work.measure_output(family.particular);
    auto extra = work.conditions();
    family.conditions = std::move(premises);
    family.conditions.reserve(family.conditions.size() + extra.size());
    for (auto &condition : extra) family.conditions.push_back(std::move(condition));
    return family;
}

// A solution found off a singular point extends only if its whole jet is
// defined there and satisfies the original, undivided operator.
LinearFamily crossing_family(LinearFamily family, const Coefficients &coefficients, const Expression &forcing,
    const Expression &x, const Expression &point, ConditionalWork &work) {
    using Kind = ExpressionKind;
    const auto at = take(rule(x, point, work.context()));
    const auto check = [&](const Expression &value, const Expression &target) {
        work.input(value);
        auto derivative = value;
        auto sum = work.arithmetic(Kind::Multiply, coefficients.back(), value);
        for (std::size_t i = coefficients.size() - 1; i; --i) {
            derivative = work.differentiate(derivative, x);
            work.input(derivative);
            sum = work.arithmetic(Kind::Add, sum, work.arithmetic(Kind::Multiply, coefficients[i - 1], derivative));
        }
        if (!work.equal(sum, target)) throw Unsupported{};
        work.measure_output(value);
    };
    try {
        for (const auto &basis : family.basis) check(basis, work.zero());
        check(family.particular, forcing);
        strategy_detail::specialize_conditions(work.conditions(), at, work);
    } catch (const Failure &failure) {
        if (failure.code != ErrorCode::Domain) throw;
        throw Unsupported{};
    }
    work.measure_conditions();
    family.conditions = work.release_conditions();
    return family;
}

// Division by a is only valid on the punctured chart. At a singular
// point use that chart to find a candidate, not to certify it.
LinearFamily extend_first_order(const LinearFamily &regular, const Expression &a, const Expression &b,
    const Expression &rhs, const Expression &x, const Expression &point, ConditionalWork &work) {
    using Kind = ExpressionKind;
    auto &context = work.context();
    strategy_detail::specialize_conditions(work.conditions(), take(rule(x, point, context)), work);
    for (const auto &condition : regular.conditions)
        if (!work.depends(condition.subject, x)) work.append(condition);
    const auto cancel = [&](Expression value) {
        detail::AssumptionScope source(context, work.conditions());
        detail::AssumptionScope punctured(context, regular.conditions);
        return take(algebra::cancel(std::move(value), context)).expression();
    };
    const auto basis = cancel(regular.basis.front());
    const auto extends = [&] {
        ConditionalWork trial(context);
        try {
            trial.input(basis);
            strategy_detail::specialize_conditions(trial.conditions(), take(rule(x, point, context)), trial);
            trial.input(trial.substitute(basis, x, point));
            return true;
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
            return false;
        }
    };
    if (extends())
        return crossing_family({{basis}, cancel(regular.particular), {}}, {a, b}, rhs, x, point, work);

    // At a pole of the basis, continuity fixes C = -U(point) in w y = U + C.
    try {
        const auto w = cancel(take(divide(work.one(), regular.basis.front(), context)));
        work.input(w);
        if (!work.is_zero(work.substitute(w, x, point))) throw Unsupported{};
        const auto dw = work.differentiate(w, x);
        work.require(dw, Property::Nonzero);
        work.require(b, Property::Nonzero);
        if (!work.equal(work.arithmetic(Kind::Multiply, a, dw),
                        work.arithmetic(Kind::Multiply, b, w))) throw Unsupported{};
        const auto primitive = cancel(take(multiply(w, regular.particular, context)));
        const auto offset = work.substitute(primitive, x, point);
        auto solution = cancel(take(divide(take(subtract(primitive, offset, context)), w, context)));
        return crossing_family({{}, std::move(solution), {}}, {a, b}, rhs, x, point, work);
    } catch (const Failure &failure) {
        if (failure.code != ErrorCode::Domain) throw;
        throw Unsupported{};
    }
}

LinearFamily first_order_charts(LinearFamily regular, const Expression &a, const Expression &b,
    const Expression &rhs, const Expression &x, ConditionalWork &source) {
    auto &context = source.context();
    if (!source.depends(a, x)) return regular;
    try {
        const auto zeros = take(solve::equation(a, x, solve::RootDomain::Real, source.conditions(), context));
        const auto *points = std::get_if<std::vector<solve::SolutionPoint>>(&zeros.solutions);
        if (!points || points->size() != 1 || !points->front().conditions.empty()) return regular;
        const auto &at = points->front().value;
        ConditionalWork trial(context);
        for (const auto &condition : source.conditions()) trial.append(condition);
        for (const auto &condition : zeros.conditions) trial.append(condition);
        if (!trial.is_zero(trial.substitute(a, x, at))) return regular;
        auto crossing = extend_first_order(regular, a, b, rhs, x, at, trial);
        if (crossing.basis.empty()) {
            regular.extensions.push_back({std::move(crossing.particular), {}, std::move(crossing.conditions)});
        } else {
            // A nonzero value or slope identifies the same constant on both
            // sides. Higher order contact can admit independent C1 gluings.
            detail::AssumptionScope scope(context, source.conditions());
            if (take(semantics::check_conditions(crossing.conditions, context)) != semantics::Verdict::Proven)
                return regular;
            const auto &h = crossing.basis.front();
            const auto separates = [&](const Expression &value) {
                auto proof = take(semantics::query(trial.substitute(value, x, at), Property::Nonzero, context));
                return take(semantics::resolve(proof, context)) == semantics::Verdict::Proven;
            };
            if (separates(h) || separates(trial.differentiate(h, x))) return crossing;
        }
    } catch (const Unsupported &) {
        return regular;
    } catch (const Failure &failure) {
        if (failure.code != ErrorCode::Domain) throw;
    }
    return regular;
}

LinearFamily weighted_first_order(const Coefficients &coefficients, const Expression &forcing,
    const Expression &x, std::optional<Expression> point, ConditionalWork &work) {
    auto &context = work.context();
    work.variable(x);
    const auto a = work.stored_input(coefficients[0]);
    const auto b = work.stored_input(coefficients[1]);
    const auto rhs = work.stored_input(forcing);
    if (work.is_zero(a)) throw Unsupported{};
    const bool general = !point;
    if (point) {
        if (work.depends(*point, x))
            throw Failure{ErrorCode::InvalidArgument, "initial point must be independent of the variable"};
        *point = work.stored_input(*point);
        if (!work.is_zero(work.substitute(a, x, *point))) point.reset();
    }
    auto regular = [&] {
        detail::AssumptionScope scope(context, work.conditions());
        return take(linear_first_order(take(divide(b, a, context)), take(divide(rhs, a, context)), x, context));
    }();
    if (!regular) throw Unsupported{};
    if (point) return extend_first_order(*regular, a, b, rhs, x, *point, work);
    ConditionalWork region(context);
    for (const auto &condition : work.conditions()) region.append(condition);
    region.require(a, Property::Nonzero);
    for (const auto &condition : regular->conditions) region.append(condition);
    region.measure_output(regular->basis.front());
    region.measure_output(regular->particular);
    region.measure_conditions();
    regular->conditions = region.release_conditions();
    if (!general) return std::move(*regular);
    return first_order_charts(std::move(*regular), a, b, rhs, x, work);
}

} // namespace

Outcome<std::optional<LinearFit>> fit_initial_conditions(
    const LinearFamily &source, Expression variable, Expression point,
    const std::vector<Expression> &data, Context &context, BindingDomain domain) {
    const auto fit = [&](const LinearFamily &family) -> std::optional<LinearFit> {
        const bool real = strategy_detail::real_domain(domain);
        ConditionalWork work(context);
        strategy_detail::variable(variable, work, real);
        if (data.empty()) throw Failure{ErrorCode::InvalidArgument, "initial data must not be empty"};
        const auto scalar = [&](const Expression &value) {
            if (work.depends(value, variable))
                throw Failure{ErrorCode::InvalidArgument, "initial data must be independent of the variable"};
            return real ? work.stored_input(value) : work.stored_scalar(value);
        };
        const auto replacement = take(rule(variable, scalar(point), context));
        try {
            if (!source.extensions.empty())
                strategy_detail::specialize_conditions(family.conditions, replacement, work);
            for (const auto &condition : family.conditions) work.append(condition);
        } catch (const Failure &failure) {
            if (source.extensions.empty() || failure.code != ErrorCode::Domain) throw;
            return std::nullopt;
        }

        const auto rows = data.size(), cols = family.basis.size();
        if (cols > work.execution().limits().max_expansion_terms / rows)
            throw Failure{ErrorCode::ResourceLimit, "initial data matrix exceeds term budget"};
        take(work.execution().terms(rows));
        take(work.execution().terms(rows * cols));
        std::vector<Expression> entries, rhs;
        entries.reserve(rows * cols);
        rhs.reserve(rows);
        auto derivatives = family.basis;
        auto particular = family.particular;
        const auto at_point = [&](const Expression &value) {
            return work.normal(take(substitute(value, replacement, context)));
        };
        for (std::size_t i = 0; i < rows; ++i) {
            work.step();
            if (i) particular = strategy_detail::general_derivative(particular, variable, work, real);
            rhs.push_back(work.arithmetic(ExpressionKind::Subtract, scalar(data[i]), at_point(particular)));
            for (auto &value : derivatives) {
                if (i) value = strategy_detail::general_derivative(value, variable, work, real);
                entries.push_back(at_point(value));
            }
        }
        strategy_detail::specialize_conditions(work.conditions(), replacement, work);

        // The first n rows form the Wronskian. Use the same elimination for
        // partial jets, redundant data and the free constant directions.
        const auto jet = take(matrix(rows, cols, std::move(entries), context));
        const auto target = take(matrix(rows, 1, std::move(rhs), context));
        const auto solve = [&] {
            detail::AssumptionScope scope(context, work.conditions());
            return take(linear_algebra::solve(jet, target, context));
        };
        auto solution = solve();
        if (!solution) {
            // A dependent boundary row can constrain the data instead of a
            // constant. Compatibility is exactly ker(jet^T)^T target = 0.
            const auto residual = [&] {
                detail::AssumptionScope scope(context, work.conditions());
                const auto kernel = take(linear_algebra::nullspace(
                    take(linear_algebra::transpose(jet, context)), context));
                if (!kernel || !kernel->shape()->cols) throw Unsupported{};
                return take(linear_algebra::multiply(
                    take(linear_algebra::transpose(*kernel, context)), target, context));
            }();
            if (!residual) throw Unsupported{};
            for (std::size_t i = 0; i < residual->child_count(); ++i)
                work.require(work.normal(take(residual->child(i))), Property::Zero);
            if (residual->child_count() == rows) {
                for (const auto &column : family.basis) work.measure_output(column);
                work.measure_output(family.particular);
                work.measure_conditions();
                return LinearFamily{family.basis, family.particular, work.release_conditions()};
            }
            solution = solve();
            if (!solution) throw Unsupported{};
        }
        if (std::holds_alternative<linear_algebra::InconsistentSolution>(*solution)) {
            work.measure_conditions();
            return InconsistentInitialData{work.release_conditions()};
        }
        const auto combine = [&](Expression sum, const Expression &weights, std::size_t width, std::size_t col) {
            for (std::size_t i = 0; i < cols; ++i) {
                work.step();
                const auto coefficient = take(weights.child(i * width + col));
                if (const auto number = coefficient.number_properties(); number && number->zero) continue;
                sum = work.arithmetic(ExpressionKind::Add, sum,
                    work.arithmetic(ExpressionKind::Multiply, coefficient, family.basis[i]));
            }
            return sum;
        };
        const auto *free = std::get_if<linear_algebra::ParametricSolution>(&*solution);
        const auto &weights = free ? free->particular : std::get<linear_algebra::UniqueSolution>(*solution).values;
        LinearFamily result{{}, combine(family.particular, weights, 1, 0), {}};
        // The same parameter stratum selects both the particular solution
        // and its initial jet. Keep the fitted value on that stratum together.
        if (family.particular.kind() == ExpressionKind::Piecewise &&
            !same_structure(family.particular, result.particular)) {
            const auto guard = take(family.particular.child(1));
            detail::AssumptionScope region(context, work.conditions());
            if (guard.shape() && guard.shape()->kind == ShapeKind::Proposition && !work.depends(guard, variable) &&
                take(relations::truth(guard, context)).verdict() == semantics::Verdict::Undetermined) {
                const auto selected = [&](bool truth) {
                    const std::vector<semantics::Condition> path{{guard, Property::Truth, truth}};
                    detail::AssumptionScope branch(context, path);
                    return take(semantics::simplify(result.particular, context));
                };
                const auto first = selected(true), rest = selected(false);
                if (first.kind() == semantics::ResultKind::Value && rest.kind() == semantics::ResultKind::Value &&
                    !same_structure(first.expression(), rest.expression()))
                    result.particular = take(piecewise({{first.expression(), guard}}, rest.expression(), context));
            }
        }
        work.measure_output(result.particular);
        if (free) {
            const auto count = free->free_columns.size();
            result.basis.reserve(count);
            for (std::size_t col = 0; col < count; ++col) {
                result.basis.push_back(combine(work.zero(), free->basis, count, col));
                work.measure_output(result.basis.back());
            }
        }
        work.measure_conditions();
        result.conditions = work.release_conditions();
        return result;
    };
    return algebra::polynomial_detail::recognized<LinearFit>([&]() -> LinearFit {
        auto result = fit(source);
        for (const auto &extension : source.extensions) {
            if (!extension.parameters.empty()) throw Unsupported{};
            auto branch = fit(LinearFamily{{}, extension.value, extension.conditions});
            if (!branch) continue;
            if (!result || std::holds_alternative<InconsistentInitialData>(*result)) {
                result = std::move(branch);
            } else if (auto *curve = std::get_if<LinearFamily>(&*branch)) {
                // Even when the fitted graphs coincide on the punctured chart,
                // only the extension carries the domain through the singularity.
                std::get<LinearFamily>(*result).extensions.push_back(
                    {std::move(curve->particular), {}, std::move(curve->conditions)});
            }
        }
        if (!result) throw Failure{ErrorCode::Domain, "initial point outside all solution charts"};
        return std::move(*result);
    });
}

Outcome<std::optional<LinearFamily>> constant_coefficients(
    const std::vector<Expression> &coefficients, Expression forcing, Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<LinearFamily>([&] {
        return linear_family(coefficients, forcing, variable, false, context);
    });
}

Outcome<std::optional<LinearFamily>> euler_equation(
    const std::vector<Expression> &coefficients, Expression forcing, Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<LinearFamily>([&] {
        return linear_family(coefficients, forcing, variable, true, context);
    });
}

Outcome<std::optional<LinearFamily>> linear_equation(
    const std::vector<Expression> &coefficients, Expression forcing, Expression variable, Context &context,
    std::optional<Expression> point) {
    return algebra::polynomial_detail::recognized<LinearFamily>([&] {
        using Kind = ExpressionKind;
        ConditionalWork work(context);
        if (coefficients.empty()) throw Failure{ErrorCode::InvalidArgument, "ODE coefficients must not be empty"};
        auto form = take(classify_higher_order(coefficients, variable, context));
        if (coefficients.size() == 2 && (!form || (point && form->kind == HigherOrderKind::Euler)))
            return weighted_first_order(coefficients, forcing, variable, std::move(point), work);
        if (form && form->kind == HigherOrderKind::Euler && point && work.is_zero(*point)) {
            work.variable(variable);
            Coefficients source;
            source.reserve(coefficients.size());
            for (const auto &coefficient : coefficients) source.push_back(work.stored_input(coefficient));
            forcing = work.stored_input(forcing);
            work.require(form->coefficients.front(), Property::Nonzero);
            auto family = linear_family(form->coefficients, forcing, variable, true, context);
            for (const auto &condition : family.conditions)
                if (!work.depends(condition.subject, variable)) work.append(condition);
            return crossing_family(std::move(family), source, forcing, variable, *point, work);
        }
        std::optional<Expression> weight;
        if (form) {
            for (const auto &condition : form->conditions) work.append(condition);
        } else {
            if (coefficients.size() != 3) throw Unsupported{};
            work.variable(variable);
            const auto a = work.stored_input(coefficients[0]);
            if (work.is_zero(a)) throw Unsupported{};
            work.require(a, Property::Nonzero);
            const auto p = work.arithmetic(Kind::Divide, work.stored_input(coefficients[1]), a);
            const auto q = work.arithmetic(Kind::Divide, work.stored_input(coefficients[2]), a);
            forcing = work.stored_input(forcing);
            if (!work.depends(p, variable) && !work.depends(q, variable)) {
                forcing = work.arithmetic(Kind::Divide, forcing, a);
                form = HigherOrderClassification{HigherOrderKind::ConstantCoefficient, {work.one(), p, q}, {}};
            } else {
                // u = w y, w'/w = h = p/2 gives u'' + (q - h' - h²)u = w f/a.
                const auto two = take(integer(2, context));
                const auto h = strategy_detail::cancelled(work.arithmetic(Kind::Divide, p, two), work);
                const auto correction = work.arithmetic(Kind::Add, work.differentiate(h, variable),
                    work.arithmetic(Kind::Multiply, h, h));
                auto potential = work.arithmetic(Kind::Subtract, q, correction);
                if (work.depends(potential, variable)) potential = strategy_detail::cancelled(potential, work);
                if (work.depends(potential, variable)) {
                    if (!work.is_zero(forcing)) throw Unsupported{};
                    return strategy_detail::kovacic(work.negative(potential), h, variable, point, work);
                }
                weight = strategy_detail::real_integrating_factor(h, variable, work);
                forcing = work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Divide, *weight, a), forcing);
                form = HigherOrderClassification{HigherOrderKind::ConstantCoefficient,
                    {work.one(), work.zero(), potential}, {}};
            }
        }
        auto family = [&] {
            detail::AssumptionScope scope(context, work.conditions());
            return linear_family(form->coefficients, forcing, variable, form->kind == HigherOrderKind::Euler, context);
        }();
        for (const auto &condition : family.conditions) work.append(condition);
        const auto restore = [&](Expression &value) {
            if (weight) value = work.arithmetic(Kind::Divide, value, *weight);
            work.measure_output(value);
        };
        for (auto &basis : family.basis) restore(basis);
        restore(family.particular);
        work.measure_conditions();
        family.conditions = work.release_conditions();
        if (coefficients.size() == 2 && !point && form->kind == HigherOrderKind::Euler) {
            ConditionalWork source(context);
            source.variable(variable);
            const auto a = source.stored_input(coefficients[0]);
            const auto b = source.stored_input(coefficients[1]);
            const auto rhs = source.stored_input(forcing);
            return first_order_charts(std::move(family), a, b, rhs, variable, source);
        }
        return family;
    });
}
} // namespace lmcas::ode
