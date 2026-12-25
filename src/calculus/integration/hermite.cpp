#include "hermite.hpp"
#include "algebra/algebraic_root.hpp"
#include "algebra/polynomial_resultant.hpp"

#include <lmcas/factorization.hpp>

#include <algorithm>

namespace lmcas::calculus::primitive_detail {
using algebra::CoefficientDomain;
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::RingPolynomial;
using algebra::polynomial_detail::ring_resultant;

namespace {
constexpr auto rational = CoefficientDomain::Rational;

RingPolynomial constants(PolynomialWork &p, const Coefficients &values) {
    p.storage(values.size());
    RingPolynomial result(values.size());
    for (std::size_t i = 0; i < values.size(); ++i)
        if (!p.is_zero(values[i])) result[i].push_back(values[i]);
    return result;
}

// Polynomials in x over Q[u]/m. Each coefficient is a reduced polynomial in u.
class ResidueField {
public:
    ResidueField(PolynomialWork &p, const Coefficients &m) : p_(p), m_(m) {}

    RingPolynomial gcd(const Coefficients &denominator, const RingPolynomial &relation) {
        auto left = constants(p_, denominator);
        p_.storage(relation.size());
        RingPolynomial right;
        right.reserve(relation.size());
        for (const auto &value : relation) right.push_back(reduce(p_.copy(value)));
        trim(right);
        while (!right.empty()) {
            auto inverse = p_.inverse_modulo(p_.copy(right.back()), m_, rational);
            for (auto &coefficient : right) coefficient = product(coefficient, inverse);
            divide(left, right);
            left.swap(right);
        }
        return left;
    }

    // Project u * g' * (Q/g) back to Q[x] by summing over the embeddings of u.
    Coefficients trace_derivative(const Coefficients &denominator, const RingPolynomial &g) {
        auto dividend = constants(p_, denominator);
        RingPolynomial complement;
        divide(dividend, g, &complement);
        if (!dividend.empty())
            throw Failure{ErrorCode::InternalInvariant, "residue gcd does not divide denominator"};
        auto trace = p_.differentiated(m_);
        trace.insert(trace.begin(), p_.zero());
        trace = reduce(std::move(trace));
        auto result = p_.blank(denominator.size() - 1);
        for (std::size_t i = 1; i < g.size(); ++i) {
            auto weight = product(g[i], trace);
            if (weight.empty()) continue;
            const auto degree = take(numbers::from_unsigned(i, p_.context()));
            for (std::size_t j = 0; j < complement.size(); ++j) {
                // Lagrange interpolation: Tr(a) = [u^(deg m-1)] (a m' mod m).
                const auto term = product(weight, complement[j]);
                if (term.size() != m_.size() - 1) continue;
                auto &value = result[i + j - 1];
                value = take(add(value, take(multiply(degree, term.back(), p_.context())), p_.context()));
            }
        }
        p_.trim(result);
        return result;
    }

private:
    Coefficients reduce(Coefficients value) {
        if (value.size() < m_.size()) return value;
        return p_.division(std::move(value), m_, false, rational).remainder;
    }
    Coefficients product(const Coefficients &a, const Coefficients &b) {
        return reduce(p_.convolution(a, b));
    }
    void trim(RingPolynomial &value) {
        while (!value.empty() && value.back().empty()) {
            p_.step();
            value.pop_back();
        }
    }
    void divide(RingPolynomial &dividend, const RingPolynomial &monic, RingPolynomial *quotient = nullptr) {
        if (quotient) {
            const auto size = dividend.size() - monic.size() + 1;
            p_.storage(size);
            quotient->resize(size);
        }
        while (dividend.size() >= monic.size()) {
            p_.step();
            const auto offset = dividend.size() - monic.size();
            for (std::size_t i = 0; i + 1 < monic.size(); ++i) {
                auto &entry = dividend[offset + i];
                entry = p_.combined(std::move(entry), product(dividend.back(), monic[i]), true);
            }
            if (quotient) (*quotient)[offset] = std::move(dividend.back());
            dividend.pop_back();
            trim(dividend);
        }
    }

    PolynomialWork &p_;
    const Coefficients &m_;
};

bool real_root(const Expression &value) {
    const auto *root = detail::algebraic(value);
    return !root || root->properties().real;
}

// The nonreal roots are ordered by real and then imaginary part. Conjugation
// reverses each even-sized equal-real-part block, hence interchanges parities.
template<class Emit>
void conjugate_pairs(const Coefficients &roots, Emit emit) {
    for (std::size_t i = 0; i < roots.size();) {
        const bool real = real_root(roots[i]);
        emit(roots[i], real);
        i += real ? 1 : 2;
    }
}

void add_term(RealPrimitiveWork &work, Expression &sum, Expression term) {
    if (same_structure(sum, work.zero())) sum = std::move(term);
    else sum = take(detail::make_compound(ExpressionKind::Add, {std::move(sum), std::move(term)},
        0, 0, 0, work.execution()));
}

// Norm over the residue field collects exactly the poles in this orbit.
Coefficients pole_polynomial(PolynomialWork &p, const Coefficients &m, const RingPolynomial &g) {
    p.storage(m.size() - 1);
    RingPolynomial transposed;
    for (std::size_t i = 0; i < g.size(); ++i) {
        for (std::size_t j = 0; j < g[i].size(); ++j) {
            if (p.is_zero(g[i][j])) continue;
            while (transposed.size() <= j) transposed.push_back(p.blank(g.size()));
            transposed[j][i] = g[i][j];
        }
    }
    for (auto &value : transposed) p.trim(value);
    return ring_resultant(constants(p, m), transposed, p);
}

Expression logarithms(RealPrimitiveWork &work, PolynomialWork &p, const Coefficients &numerator,
    const Coefficients &denominator, const Coefficients &derivative, const Expression &x,
    const Coefficients &m, const RingPolynomial &g) {
    using Kind = ExpressionKind;
    auto result = work.zero();
    // Q is square-free and its zeros are already excluded by the source.
    // Build the certified terms without re-isolating algebraic constants at each node.
    const auto binary = [&](Kind kind, const Expression &left, const Expression &right) {
        return take(detail::make_compound(kind, {left, right}, 0, 0, 0, work.execution()));
    };
    const auto call = [&](Function function, const Expression &argument) {
        return take(detail::make_compound(Kind::Call, {argument}, 0, 0, 0, work.execution(), function));
    };
    const auto append = [&](const Expression &weight, const Expression &term) {
        add_term(work, result, same_structure(weight, work.one()) ? term : binary(Kind::Multiply, weight, term));
    };
    const auto log_abs = [&](const Expression &value) {
        return call(Function::Ln, call(Function::Abs, value));
    };
    const auto two = take(integer(2, work.context()));
    const auto log_norm = [&](const Expression &a, const Expression &b) {
        return call(Function::Ln, binary(Kind::Add, binary(Kind::Power, a, two), binary(Kind::Power, b, two)));
    };
    // For a shared residue use one logarithm of the whole gcd. A nonreal
    // residue needs the continuous phase of g, not the principal arg(g).
    const bool grouped = g.size() > 2 || m.size() == 2;
    if (grouped) {
        const auto residues = take(detail::AlgebraicRoot::create_batch(p.copy(m), false, work.execution()));
        bool phases = false;
        conjugate_pairs(residues, [&](const Expression &u, bool real) {
            auto a = work.zero(), b = work.zero();
            for (std::size_t i = 0; i < g.size(); ++i) {
                if (g[i].empty()) continue;
                const auto coefficient = p.output(g[i], u);
                const auto term = [&](const Expression &value) {
                    if (!i) return value;
                    const auto power = i == 1 ? x : binary(Kind::Power, x,
                        take(numbers::from_unsigned(i, work.context())));
                    return same_structure(value, work.one()) ? power : binary(Kind::Multiply, value, power);
                };
                if (real || g[i].size() == 1) add_term(work, a, term(coefficient));
                else {
                    add_term(work, a, term(call(Function::RealPart, coefficient)));
                    add_term(work, b, term(call(Function::ImagPart, coefficient)));
                }
            }
            if (real) append(u, log_abs(a));
            else {
                phases = true;
                append(call(Function::RealPart, u), log_norm(a, b));
            }
        });
        if (!phases) return result;
    }
    const auto degree = p.product(g.size() - 1, m.size() - 1);
    auto poles = degree == denominator.size() - 1 ? p.copy(denominator) : pole_polynomial(p, m, g);
    const auto roots = take(detail::AlgebraicRoot::create_batch(std::move(poles), false, work.execution()));
    conjugate_pairs(roots, [&](const Expression &r, bool real) {
        if (real && grouped) return;
        const auto residue = binary(Kind::Divide, p.output(numerator, r), p.output(derivative, r));
        if (real) {
            append(residue, log_abs(binary(Kind::Subtract, x, r)));
            return;
        }
        const auto shifted = binary(Kind::Subtract, x, call(Function::RealPart, r));
        const auto height = call(Function::ImagPart, r);
        if (!grouped) append(call(Function::RealPart, residue), log_norm(shifted, height));
        // Im(r) is a nonzero constant. This angle has no jump at x = Re(r).
        const auto angle = call(Function::Atan, binary(Kind::Divide, shifted, height));
        append(binary(Kind::Multiply, take(integer(-2, work.context())), call(Function::ImagPart, residue)), angle);
    });
    return result;
}

std::optional<Expression> rothstein_trager(RealPrimitiveWork &work, PolynomialWork &p,
    const Coefficients &numerator, const Coefficients &denominator, const Coefficients &derivative,
    const Expression &x) {
    p.storage(derivative.size());
    RingPolynomial relation(derivative.size());
    for (std::size_t i = 0; i < derivative.size(); ++i) {
        relation[i] = {i < numerator.size() ? numerator[i] : p.zero(),
            take(negate(derivative[i], work.context()))};
        p.trim(relation[i]);
    }
    auto resultant = ring_resultant(constants(p, denominator), relation, p);
    if (resultant.size() != denominator.size())
        throw Failure{ErrorCode::InternalInvariant, "residue resultant lost degree"};
    const auto u = take(detail::fresh_variable("_residue", {&x}, work.execution()));
    PolynomialWork residues(u, rational, work.context());
    const auto factors = take(algebra::factor_polynomial(residues.output(resultant), u, work.context()));
    if (!factors || factors->completeness != algebra::FactorizationCompleteness::Complete) return std::nullopt;
    auto result = work.zero();
    Coefficients reconstruction;
    for (const auto &factor : factors->factorization.factors) {
        const auto m = residues.input(factor.expression);
        ResidueField field(residues, m);
        const auto g = field.gcd(denominator, relation);
        if (g.size() != p.sum(factor.multiplicity, 1))
            throw Failure{ErrorCode::InternalInvariant, "residue gcd has wrong degree"};
        reconstruction = p.combined(std::move(reconstruction), field.trace_derivative(denominator, g));
        add_term(work, result, logarithms(work, p, numerator, denominator, derivative, x, m, g));
    }
    if (!p.combined(std::move(reconstruction), numerator, true).empty())
        throw Failure{ErrorCode::InternalInvariant, "logarithmic derivative reconstruction failed"};
    return result;
}
} // namespace

std::optional<PrimitiveParts> hermite_block(RealPrimitiveWork &work, PolynomialWork &polynomial,
    const Coefficients &numerator, const Coefficients &factor, const Expression &x,
    std::size_t multiplicity) {
    const auto exact = [&](const Expression &value) {
        work.step();
        const auto *number = detail::number(value);
        return number && number->is_finite() && !number->is_approximate();
    };
    if (!std::all_of(numerator.begin(), numerator.end(), exact) ||
        !std::all_of(factor.begin(), factor.end(), exact)) return std::nullopt;
    const auto derivative = polynomial.differentiated(factor);
    if (polynomial.gcd(polynomial.copy(factor), polynomial.copy(derivative), rational).size() != 1)
        return std::nullopt;
    auto integral = work.zero();
    auto remainder = polynomial.copy(numerator);
    if (multiplicity > 1) {
        const auto inverse = polynomial.inverse_modulo(polynomial.copy(derivative), factor, rational);
        const auto q = polynomial.output(factor);
        for (std::size_t k = multiplicity - 1; k && !remainder.empty(); --k) {
            // P = A'Q - k A Q' + B Q certifies each descent from Q^(k+1) to Q^k.
            const auto degree = take(numbers::from_unsigned(k, work.context()));
            auto a = polynomial.division(polynomial.convolution(remainder, inverse), factor, false, rational).remainder;
            a = polynomial.scale_divide(std::move(a), take(negate(degree, work.context())), rational);
            auto change = polynomial.combined(polynomial.convolution(polynomial.differentiated(a), factor),
                polynomial.convolution(polynomial.convolution(a, derivative), {degree}), true);
            auto next = polynomial.division(polynomial.combined(std::move(remainder), change, true), factor,
                false, rational);
            if (!next.remainder.empty())
                throw Failure{ErrorCode::InternalInvariant, "Hermite reduction left a nonexact quotient"};
            remainder = std::move(next.quotient);
            const auto term = take(divide(polynomial.output(a), k == 1 ? q : take(power(q, degree, work.context())),
                work.context()));
            add_term(work, integral, term);
        }
    }
    if (remainder.empty()) return PrimitiveParts{std::move(integral), work.zero(), true};
    const auto common = polynomial.gcd(polynomial.copy(remainder), polynomial.copy(factor), rational);
    auto logs = [&] {
        if (common.size() == 1) return rothstein_trager(work, polynomial, remainder, factor, derivative, x);
        auto denominator = polynomial.division(polynomial.copy(factor), common, false, rational).quotient;
        remainder = polynomial.division(std::move(remainder), common, false, rational).quotient;
        return rothstein_trager(work, polynomial, remainder, denominator, polynomial.differentiated(denominator), x);
    }();
    if (!logs) return std::nullopt;
    add_term(work, integral, std::move(*logs));
    return PrimitiveParts{std::move(integral), work.zero(), true};
}

} // namespace lmcas::calculus::primitive_detail
