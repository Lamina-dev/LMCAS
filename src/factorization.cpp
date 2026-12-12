#include <lmcas/factorization.hpp>
#include <lmcas/modular.hpp>
#include <lmcas/numbers.hpp>

#include "expression_internal.hpp"

#include <algorithm>
#include <limits>
#include <numeric>

namespace lmcas::algebra {
namespace {
using lmcas::detail::Execution;
using Poly = std::vector<Expression>;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void require(Outcome<void> result) {
    if (!result) throw result.error();
}
template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    return lmcas::detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Failure &failure) { return failure; }
    });
}
[[noreturn]] void domain(const char *message) { throw Failure{ErrorCode::Domain, message}; }
bool zero(const Expression &value) { return value.number_properties()->zero; }
Expression unsigned_value(std::size_t value, Context &context) {
    return take(numbers::from_unsigned(value, context));
}
void collection(std::size_t count, Execution &execution) {
    require(execution.terms(count));
    require(execution.nodes(count));
    require(execution.step(count));
}
void measure_output(const Expression &value, std::size_t &nodes, Execution &execution) {
    lmcas::detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    require(execution.step());
    if (nodes == std::numeric_limits<std::size_t>::max())
        throw Failure{ErrorCode::ResourceLimit, "factorization output is too large"};
    require(execution.nodes(++nodes));
    for (std::size_t i = 0; i < value.child_count(); ++i)
        measure_output(take(value.child(i)), nodes, execution);
}
void trim(Poly &value, Execution &execution) {
    while (!value.empty() && zero(value.back())) {
        require(execution.step());
        value.pop_back();
    }
}
Expression absolute(Expression value, Context &context) {
    return value.number_properties()->signbit ? take(lmcas::negate(std::move(value), context)) : value;
}
Expression build(Poly value, const Expression &variable, Context &context) {
    return take(polynomial(std::move(value), variable, CoefficientDomain::Integer, context)).expression;
}
Expression exact_modulus(const Expression &value, Execution &execution) {
    require(execution.step());
    if (!value) throw Failure{ErrorCode::InvalidArgument, "moved-from modulus"};
    const auto properties = value.number_properties();
    if (!properties || value.precision() != 0 || !properties->finite || !properties->integer ||
        take(numeric_compare(value, take(integer(1, execution.context())), execution.context())) <= 0)
        domain("modulus must be an exact integer greater than one");
    return value;
}
void prime_required(std::uint64_t prime, Context &context) {
    if (!take(is_good_prime(prime, {}, context))) domain("modulus must be prime");
}

/* Only computational coefficient arrays live here. Scalar residue operations
 * remain in the modular owner, including inverses for composite moduli. */
class ModularPolynomials {
public:
    ModularPolynomials(Expression modulus, Execution &execution)
        : modulus(std::move(modulus)), execution(execution), context(execution.context()),
          zero_value(take(integer(0, context))), one(take(integer(1, context))) {}

    Expression reduce(Expression value) const {
        return take(residue(std::move(value), modulus, context)).value();
    }
    Expression add_scalar(const Expression &a, const Expression &b) const {
        return take(algebra::add(take(residue(a, modulus, context)),
                                 take(residue(b, modulus, context)), context)).value();
    }
    Expression sub_scalar(const Expression &a, const Expression &b) const {
        return take(algebra::subtract(take(residue(a, modulus, context)),
                                      take(residue(b, modulus, context)), context)).value();
    }
    Expression mul_scalar(const Expression &a, const Expression &b) const {
        return take(algebra::multiply(take(residue(a, modulus, context)),
                                      take(residue(b, modulus, context)), context)).value();
    }
    Expression invert(const Expression &a) const {
        return take(algebra::inverse(take(residue(a, modulus, context)), context)).value();
    }
    Poly reduced(const Poly &value) const {
        collection(value.size(), execution);
        Poly result;
        result.reserve(value.size());
        for (const auto &coefficient : value) {
            require(execution.step());
            result.push_back(reduce(coefficient));
        }
        trim(result, execution);
        return result;
    }
    Poly symmetric(const Poly &value) const {
        auto result = reduced(value);
        for (auto &coefficient : result) {
            require(execution.step());
            if (take(numeric_compare(take(lmcas::add(coefficient, coefficient, context)), modulus, context)) >= 0)
                coefficient = take(lmcas::subtract(coefficient, modulus, context));
        }
        return result;
    }
    Poly add(const Poly &a, const Poly &b, bool subtract = false) const {
        collection(std::max(a.size(), b.size()), execution);
        Poly result(std::max(a.size(), b.size()), zero_value);
        for (std::size_t i = 0; i < result.size(); ++i) {
            require(execution.step());
            const auto &left = i < a.size() ? a[i] : zero_value;
            const auto &right = i < b.size() ? b[i] : zero_value;
            result[i] = subtract ? sub_scalar(left, right) : add_scalar(left, right);
        }
        trim(result, execution);
        return result;
    }
    Poly scale(const Poly &a, const Expression &scalar) const {
        collection(a.size(), execution);
        Poly result;
        result.reserve(a.size());
        for (const auto &coefficient : a) {
            require(execution.step());
            result.push_back(mul_scalar(coefficient, scalar));
        }
        trim(result, execution);
        return result;
    }
    Poly multiply(const Poly &a, const Poly &b) const {
        if (a.empty() || b.empty()) return {};
        if (a.size() > std::numeric_limits<std::size_t>::max() - b.size() + 1)
            throw Failure{ErrorCode::ResourceLimit, "polynomial product is too large"};
        collection(a.size() + b.size() - 1, execution);
        Poly result(a.size() + b.size() - 1, zero_value);
        for (std::size_t i = 0; i < a.size(); ++i) {
            require(execution.step());
            if (zero(a[i])) continue;
            for (std::size_t j = 0; j < b.size(); ++j) {
                require(execution.step());
                if (!zero(b[j])) result[i + j] = add_scalar(result[i + j], mul_scalar(a[i], b[j]));
            }
        }
        trim(result, execution);
        return result;
    }
    std::pair<Poly, Poly> divide(const Poly &a, const Poly &b) const {
        if (b.empty()) domain("zero modular polynomial divisor");
        auto remainder = reduced(a);
        if (remainder.size() < b.size()) return {Poly{}, std::move(remainder)};
        const auto inverse = invert(b.back());
        collection(remainder.size() - b.size() + 1, execution);
        Poly quotient(remainder.size() - b.size() + 1, zero_value);
        while (!remainder.empty() && remainder.size() >= b.size()) {
            require(execution.step());
            const auto offset = remainder.size() - b.size();
            const auto coefficient = mul_scalar(remainder.back(), inverse);
            quotient[offset] = coefficient;
            for (std::size_t j = 0; j < b.size(); ++j) {
                require(execution.step());
                remainder[offset + j] = sub_scalar(remainder[offset + j], mul_scalar(coefficient, b[j]));
            }
            trim(remainder, execution);
        }
        trim(quotient, execution);
        return {std::move(quotient), std::move(remainder)};
    }
    Poly monic(const Poly &value) const {
        return value.empty() ? Poly{} : scale(value, invert(value.back()));
    }
    Poly gcd(Poly a, Poly b) const {
        while (!b.empty()) {
            require(execution.step());
            auto remainder = divide(a, b).second;
            a = std::move(b);
            b = std::move(remainder);
        }
        return monic(a);
    }
    std::pair<Poly, Poly> bezout(Poly a, Poly b) const {
        Poly s{one}, next_s, t, next_t{one};
        while (!b.empty()) {
            require(execution.step());
            auto divided = divide(a, b);
            auto new_s = add(s, multiply(divided.first, next_s), true);
            auto new_t = add(t, multiply(divided.first, next_t), true);
            a = std::move(b);
            b = std::move(divided.second);
            s = std::move(next_s);
            next_s = std::move(new_s);
            t = std::move(next_t);
            next_t = std::move(new_t);
        }
        if (a.size() != 1) domain("Hensel factors must be coprime");
        const auto inverse = invert(a[0]);
        return {scale(s, inverse), scale(t, inverse)};
    }
    Poly derivative(const Poly &value) const {
        if (value.size() < 2) return {};
        collection(value.size() - 1, execution);
        Poly result;
        result.reserve(value.size() - 1);
        for (std::size_t i = 1; i < value.size(); ++i) {
            require(execution.step());
            result.push_back(mul_scalar(value[i], unsigned_value(i, context)));
        }
        trim(result, execution);
        return result;
    }
    Poly power(Poly base, std::uint64_t exponent, const Poly &divisor) const {
        Poly result{one};
        base = divide(base, divisor).second;
        while (exponent != 0) {
            require(execution.step());
            if ((exponent & 1) != 0) result = divide(multiply(result, base), divisor).second;
            exponent >>= 1;
            if (exponent != 0) base = divide(multiply(base, base), divisor).second;
        }
        return result;
    }
    bool equal(const Poly &a, const Poly &b) const { return add(a, b, true).empty(); }

    Expression modulus;
    Execution &execution;
    Context &context;
    Expression zero_value, one;
};

std::vector<Poly> nullspace(const Poly &f, std::uint64_t prime, ModularPolynomials &ring) {
    const auto degree = f.size() - 1;
    if (degree == 1) {
        collection(1, ring.execution);
        return {{ring.one}};
    }
    if (degree > std::numeric_limits<std::size_t>::max() / degree)
        throw Failure{ErrorCode::ResourceLimit, "Berlekamp matrix is too large"};
    collection(degree * degree, ring.execution);
    std::vector<Poly> matrix(degree, Poly(degree, ring.zero_value));
    const auto xp = ring.power({ring.zero_value, ring.one}, prime, f);
    Poly column{ring.one};
    for (std::size_t j = 0; j < degree; ++j) {
        require(ring.execution.step());
        for (std::size_t i = 0; i < column.size(); ++i) {
            require(ring.execution.step());
            matrix[i][j] = column[i];
        }
        matrix[j][j] = ring.sub_scalar(matrix[j][j], ring.one);
        if (j + 1 < degree) column = ring.divide(ring.multiply(column, xp), f).second;
    }
    collection(degree, ring.execution);
    std::vector<std::size_t> pivots;
    pivots.reserve(degree);
    for (std::size_t col = 0; col < degree; ++col) {
        require(ring.execution.step());
        auto row = pivots.size();
        auto pivot = row;
        while (pivot < degree && zero(matrix[pivot][col])) {
            require(ring.execution.step());
            ++pivot;
        }
        if (pivot == degree) continue;
        std::swap(matrix[row], matrix[pivot]);
        const auto inverse = ring.invert(matrix[row][col]);
        for (std::size_t j = col; j < degree; ++j) {
            require(ring.execution.step());
            matrix[row][j] = ring.mul_scalar(matrix[row][j], inverse);
        }
        for (std::size_t i = 0; i < degree; ++i) {
            require(ring.execution.step());
            if (i == row || zero(matrix[i][col])) continue;
            const auto multiplier = matrix[i][col];
            for (std::size_t j = col; j < degree; ++j) {
                require(ring.execution.step());
                matrix[i][j] = ring.sub_scalar(matrix[i][j], ring.mul_scalar(multiplier, matrix[row][j]));
            }
        }
        pivots.push_back(col);
    }
    collection(degree - pivots.size(), ring.execution);
    std::vector<Poly> basis;
    basis.reserve(degree - pivots.size());
    std::size_t pivot = 0;
    for (std::size_t col = 0; col < degree; ++col) {
        require(ring.execution.step());
        if (pivot < pivots.size() && pivots[pivot] == col) { ++pivot; continue; }
        Poly vector(degree, ring.zero_value);
        vector[col] = ring.one;
        for (std::size_t row = 0; row < pivots.size(); ++row) {
            require(ring.execution.step());
            vector[pivots[row]] = ring.sub_scalar(ring.zero_value, matrix[row][col]);
        }
        trim(vector, ring.execution);
        basis.push_back(std::move(vector));
    }
    return basis;
}

std::vector<Poly> split(const Poly &f, const std::vector<Poly> &basis,
                        std::uint64_t prime, ModularPolynomials &ring) {
    collection(basis.size(), ring.execution);
    std::vector<Poly> factors{f};
    factors.reserve(basis.size());
    for (const auto &vector : basis) {
        require(ring.execution.step());
        if (factors.size() == basis.size()) break;
        if (vector.size() <= 1) continue;
        for (std::uint64_t c = 0; c < prime && factors.size() < basis.size(); ++c) {
            require(ring.execution.step());
            const auto shifted = ring.add(vector, {take(numbers::from_unsigned(c, ring.context))}, true);
            const auto count = factors.size();
            for (std::size_t i = 0; i < count && factors.size() < basis.size(); ++i) {
                require(ring.execution.step());
                if (factors[i].size() <= 2) continue;
                auto divisor = ring.gcd(factors[i], shifted);
                if (divisor.size() <= 1 || divisor.size() == factors[i].size()) continue;
                auto quotient = ring.divide(factors[i], divisor).first;
                factors[i] = std::move(divisor);
                factors.push_back(std::move(quotient));
            }
        }
    }
    if (factors.size() != basis.size())
        throw Failure{ErrorCode::InternalInvariant, "Berlekamp splitting did not reach nullity"};
    return factors;
}

struct Pair { Poly g, h, s, t; Expression modulus; };
void validate_pair(const Poly &f, const Pair &pair, ModularPolynomials &ring) {
    if (pair.g.empty() || pair.h.empty() || f.empty() ||
        pair.g.size() > f.size() || pair.h.size() != f.size() - pair.g.size() + 1 ||
        pair.s.size() >= pair.h.size() || pair.t.size() >= pair.g.size())
        domain("invalid Hensel degree bounds");
    ring.invert(pair.g.back());
    ring.invert(pair.h.back());
    if (!ring.equal(f, ring.multiply(pair.g, pair.h))) domain("false Hensel factorization");
    if (!ring.equal(ring.add(ring.multiply(pair.s, pair.g), ring.multiply(pair.t, pair.h)), {ring.one}))
        domain("false Hensel Bezout identity");
}
Pair lift_pair(const Poly &f, const Pair &pair, Execution &execution) {
    auto modulus = take(lmcas::multiply(pair.modulus, pair.modulus, execution.context()));
    ModularPolynomials ring(modulus, execution);
    const auto error = ring.add(f, ring.multiply(pair.g, pair.h), true);
    auto correction = ring.divide(ring.multiply(pair.s, error), pair.h);
    auto g = ring.add(pair.g, ring.add(ring.multiply(pair.t, error), ring.multiply(correction.first, pair.g)));
    auto h = ring.add(pair.h, correction.second);
    const auto defect = ring.add(ring.add(ring.multiply(pair.s, g), ring.multiply(pair.t, h)), {ring.one}, true);
    auto bezout = ring.divide(ring.multiply(pair.s, defect), h);
    auto s = ring.add(pair.s, bezout.second, true);
    auto t = ring.add(pair.t, ring.add(ring.multiply(pair.t, defect), ring.multiply(bezout.first, g)), true);
    return {std::move(g), std::move(h), std::move(s), std::move(t), std::move(modulus)};
}

/* Every integer factor has coefficient height <= 2^n ||f||_2, and
 * ||f||_2 <= sum |a_i|. Multiplication by |lc(f)| covers reconstruction of
 * lc(f) times any monic factor, without factoring the leading coefficient. */
Expression reconstruction_threshold(const Poly &f, Execution &execution) {
    auto &context = execution.context();
    auto norm = take(integer(0, context));
    for (const auto &coefficient : f) {
        require(execution.step());
        norm = take(lmcas::add(norm, absolute(coefficient, context), context));
    }
    auto bound = take(numbers::shift_left(norm, unsigned_value(f.size() - 1, context), context));
    bound = take(lmcas::multiply(bound, absolute(f.back(), context), context));
    return take(lmcas::add(bound, bound, context));
}

Poly product(const std::vector<Poly> &factors, std::size_t begin, ModularPolynomials &ring) {
    Poly result{ring.one};
    for (std::size_t i = begin; i < factors.size(); ++i) {
        require(ring.execution.step());
        result = ring.multiply(result, factors[i]);
    }
    return result;
}
bool next_combination(std::vector<std::size_t> &positions, std::size_t count, Execution &execution) {
    for (std::size_t cursor = positions.size(); cursor != 0; --cursor) {
        require(execution.step());
        const auto i = cursor - 1;
        if (positions[i] == count - positions.size() + i) continue;
        ++positions[i];
        for (std::size_t j = i + 1; j < positions.size(); ++j) {
            require(execution.step());
            positions[j] = positions[j - 1] + 1;
        }
        return true;
    }
    return false;
}

struct ExactDivisor { Expression factor, quotient; };
std::optional<ExactDivisor> reconstruct_candidate(const Poly &candidate, const Expression &leading,
    const Expression &remaining, const Expression &variable, ModularPolynomials &ring) {
    // Scaled integer reconstruction supplies the completeness proof. Rational
    // reconstruction can still recover exact divisors below that global bound.
    const auto monic = ring.monic(candidate);
    for (int method = 0; method != 4; ++method) {
        require(ring.execution.step());
        Poly values;
        if (method == 0) {
            values = ring.symmetric(ring.scale(monic, leading));
        } else if (method == 1 || method == 3) {
            if (method == 3 && take(numeric_equal(candidate.back(), ring.one, ring.context))) continue;
            const auto &source = method == 1 ? monic : candidate;
            collection(source.size(), ring.execution);
            values.reserve(source.size());
            for (const auto &coefficient : source) {
                require(ring.execution.step());
                auto value = take(reconstruct_rational(take(residue(coefficient, ring.modulus, ring.context)), ring.context));
                if (!value) { values.clear(); break; }
                values.push_back(std::move(*value));
            }
            if (values.empty()) continue;
        } else {
            if (take(numeric_equal(leading, candidate.back(), ring.context))) continue;
            values = ring.symmetric(candidate);
        }
        auto expression = take(polynomial(std::move(values), variable, CoefficientDomain::Rational, ring.context)).expression;
        auto normalized = take(algebra::monic(expression, variable, CoefficientDomain::Rational, ring.context));
        auto divided = take(div_mod(remaining, normalized->expression, variable, CoefficientDomain::Rational, ring.context));
        auto remainder = take(coefficients(divided->remainder, variable, CoefficientDomain::Rational, ring.context));
        if (remainder->coefficients.empty())
            return ExactDivisor{std::move(normalized->expression), std::move(divided->quotient)};
    }
    return std::nullopt;
}
} // namespace

Outcome<std::optional<FiniteFactorization>> berlekamp_factor(
    Expression expression, Expression variable, std::optional<std::uint64_t> prime, Context &context) {
    return guarded([&]() -> Outcome<std::optional<FiniteFactorization>> {
        Execution execution(context);
        auto input = take(coefficients(expression, variable, CoefficientDomain::Rational, context));
        if (!input) return std::optional<FiniteFactorization>{};
        if (!prime && input->coefficients.size() > 1) {
            const auto square_free = take(square_free_factor(expression, variable, context));
            for (const auto &factor : square_free->factors) {
                require(execution.step());
                if (factor.multiplicity != 1) domain("polynomial has no square-free prime reduction");
            }
        }
        collection(input->coefficients.size(), execution);
        std::vector<numbers::RationalParts> parts;
        parts.reserve(input->coefficients.size());
        for (const auto &coefficient : input->coefficients) {
            require(execution.step());
            parts.push_back(take(numbers::rational_parts(coefficient, context)));
        }
        std::uint64_t selected = prime.value_or(0);
        if (prime) prime_required(selected, context);
        for (;;) {
            require(execution.step());
            if (!prime) {
                const auto next = take(next_prime(selected, context));
                if (!next) throw Failure{ErrorCode::NumericalRange, "admissible word primes exhausted"};
                selected = *next;
            }
            ModularPolynomials ring(take(numbers::from_unsigned(selected, context)), execution);
            Poly reduced;
            reduced.reserve(parts.size());
            bool admissible = true;
            for (const auto &part : parts) {
                require(execution.step());
                const auto denominator = ring.reduce(part.denominator);
                if (zero(denominator)) { admissible = false; break; }
                reduced.push_back(ring.mul_scalar(part.numerator, ring.invert(denominator)));
            }
            if (admissible && reduced.size() > 1) {
                admissible = !zero(reduced.back());
                if (admissible) admissible = ring.gcd(reduced, ring.derivative(reduced)).size() == 1;
            }
            if (!admissible) {
                if (prime) domain("prime does not preserve polynomial degree, denominators and square freeness");
                continue;
            }
            const auto unit = reduced.empty() ? ring.zero_value : reduced.back();
            FiniteFactorization result{selected, unit, {}, {}};
            std::size_t output_nodes = 0;
            measure_output(unit, output_nodes, execution);
            if (reduced.size() <= 1) return std::optional<FiniteFactorization>{std::move(result)};
            auto monic = ring.monic(reduced);
            auto basis = nullspace(monic, selected, ring);
            auto factors = split(monic, basis, selected, ring);
            collection(factors.size() + basis.size(), execution);
            result.factors.reserve(factors.size());
            result.nullspace_basis.reserve(basis.size());
            for (auto &factor : factors) {
                require(execution.step());
                result.factors.push_back(build(std::move(factor), variable, context));
            }
            for (auto &vector : basis) {
                require(execution.step());
                result.nullspace_basis.push_back(build(std::move(vector), variable, context));
            }
            for (const auto &factor : result.factors) measure_output(factor, output_nodes, execution);
            for (const auto &vector : result.nullspace_basis) measure_output(vector, output_nodes, execution);
            return std::optional<FiniteFactorization>{std::move(result)};
        }
    });
}

Outcome<std::optional<HenselPair>> two_factor_lift(
    Expression expression, Expression variable, const HenselPair &pair, Context &context) {
    return guarded([&]() -> Outcome<std::optional<HenselPair>> {
        Execution execution(context);
        const auto modulus = exact_modulus(pair.modulus, execution);
        auto f = take(coefficients(expression, variable, CoefficientDomain::Integer, context));
        auto g = take(coefficients(pair.g, variable, CoefficientDomain::Integer, context));
        auto h = take(coefficients(pair.h, variable, CoefficientDomain::Integer, context));
        auto s = take(coefficients(pair.s, variable, CoefficientDomain::Integer, context));
        auto t = take(coefficients(pair.t, variable, CoefficientDomain::Integer, context));
        if (!f || !g || !h || !s || !t) return std::optional<HenselPair>{};
        Pair current{std::move(g->coefficients), std::move(h->coefficients),
                     std::move(s->coefficients), std::move(t->coefficients), modulus};
        ModularPolynomials ring(modulus, execution);
        validate_pair(f->coefficients, current, ring);
        auto lifted = lift_pair(f->coefficients, current, execution);
        ModularPolynomials target(lifted.modulus, execution);
        HenselPair result{
            build(target.symmetric(lifted.g), variable, context),
            build(target.symmetric(lifted.h), variable, context),
            build(target.symmetric(lifted.s), variable, context),
            build(target.symmetric(lifted.t), variable, context), lifted.modulus};
        std::size_t output_nodes = 0;
        for (const auto *value : {&result.g, &result.h, &result.s, &result.t, &result.modulus})
            measure_output(*value, output_nodes, execution);
        return std::optional<HenselPair>{std::move(result)};
    });
}

Outcome<std::optional<LiftedFactorization>> hensel_lift(
    Expression expression, const std::vector<Expression> &factors, Expression variable,
    std::uint64_t prime, std::optional<std::size_t> exponent, Context &context) {
    return guarded([&]() -> Outcome<std::optional<LiftedFactorization>> {
        Execution execution(context);
        prime_required(prime, context);
        if (exponent && *exponent == 0) domain("Hensel exponent must be positive");
        auto f = take(coefficients(expression, variable, CoefficientDomain::Integer, context));
        if (!f) return std::optional<LiftedFactorization>{};
        if (f->coefficients.size() <= 1 || factors.empty()) domain("Hensel lifting requires nonconstant input and nonempty seeds");
        const auto p = take(numbers::from_unsigned(prime, context));
        ModularPolynomials ring(p, execution);
        if (zero(ring.reduce(f->coefficients.back()))) domain("prime erases the leading coefficient");
        collection(factors.size(), execution);
        std::vector<Poly> seeds;
        seeds.reserve(factors.size());
        std::size_t degree = 0;
        for (const auto &factor : factors) {
            require(execution.step());
            auto value = take(coefficients(factor, variable, CoefficientDomain::Integer, context));
            if (!value) return std::optional<LiftedFactorization>{};
            auto reduced = ring.reduced(value->coefficients);
            if (reduced.empty() || reduced.size() != value->coefficients.size()) domain("zero or degree-dropping Hensel seed");
            if (reduced.size() - 1 > f->coefficients.size() - 1 - degree) domain("Hensel seed degrees do not match input");
            degree += reduced.size() - 1;
            seeds.push_back(std::move(reduced));
        }
        if (degree != f->coefficients.size() - 1 || !ring.equal(product(seeds, 0, ring), f->coefficients))
            domain("Hensel seeds do not multiply to input");
        for (std::size_t i = 0; i < seeds.size(); ++i)
            for (std::size_t j = 0; j < i; ++j) {
                require(execution.step());
                if (ring.gcd(seeds[i], seeds[j]).size() != 1) domain("Hensel seeds are not pairwise coprime");
            }
        auto target_modulus = p;
        if (exponent) {
            target_modulus = take(lmcas::power(p, unsigned_value(*exponent, context), context));
        } else {
            const auto threshold = reconstruction_threshold(f->coefficients, execution);
            while (take(numeric_compare(target_modulus, threshold, context)) <= 0) {
                require(execution.step());
                target_modulus = take(lmcas::multiply(target_modulus, p, context));
            }
        }
        ModularPolynomials target(target_modulus, execution);
        auto remaining = target.reduced(f->coefficients);
        LiftedFactorization result{prime, target_modulus, {}};
        result.factors.reserve(seeds.size());
        for (std::size_t i = 0; i + 1 < seeds.size(); ++i) {
            require(execution.step());
            auto h = product(seeds, i + 1, ring);
            // A constant tail consists only of units.
            if (seeds[i].size() == 1 && h.size() == 1) {
                const auto inverse = target.invert(seeds[i][0]);
                result.factors.push_back(build(target.symmetric(seeds[i]), variable, context));
                remaining = target.scale(remaining, inverse);
                continue;
            }
            auto bezout = ring.bezout(seeds[i], h);
            Pair state{seeds[i], std::move(h), std::move(bezout.first), std::move(bezout.second), p};
            while (take(numeric_compare(state.modulus, target_modulus, context)) < 0) {
                require(execution.step());
                state = lift_pair(remaining, state, execution);
            }
            result.factors.push_back(build(target.symmetric(state.g), variable, context));
            remaining = target.reduced(state.h);
        }
        result.factors.push_back(build(target.symmetric(remaining), variable, context));
        std::size_t output_nodes = 0;
        measure_output(result.modulus, output_nodes, execution);
        for (const auto &factor : result.factors) measure_output(factor, output_nodes, execution);
        return std::optional<LiftedFactorization>{std::move(result)};
    });
}

Outcome<std::optional<RecombinedFactorization>> zassenhaus_combine(
    Expression expression, const LiftedFactorization &lifted, Expression variable, Context &context) {
    return guarded([&]() -> Outcome<std::optional<RecombinedFactorization>> {
        Execution execution(context);
        prime_required(lifted.prime, context);
        const auto modulus = exact_modulus(lifted.modulus, execution);
        const auto p = take(numbers::from_unsigned(lifted.prime, context));
        const auto one = take(integer(1, context));
        auto power = modulus;
        while (take(numeric_compare(power, one, context)) > 0) {
            require(execution.step());
            auto divided = take(numbers::divmod(power, p, context));
            if (!zero(divided.remainder)) domain("reconstruction modulus is not a power of the given prime");
            power = std::move(divided.quotient);
        }
        auto input = take(coefficients(expression, variable, CoefficientDomain::Rational, context));
        if (!input) return std::optional<RecombinedFactorization>{};
        std::size_t output_nodes = 0;
        if (input->coefficients.size() <= 1) {
            if (input->coefficients.empty() && !lifted.factors.empty())
                domain("zero input requires empty lifted factors");
            const auto unit = input->coefficients.empty() ? take(integer(0, context)) : input->coefficients[0];
            if (!lifted.factors.empty()) {
                ModularPolynomials ring(modulus, execution);
                Poly supplied{one};
                for (const auto &factor : lifted.factors) {
                    require(execution.step());
                    auto value = take(coefficients(factor, variable, CoefficientDomain::Integer, context));
                    if (!value) return std::optional<RecombinedFactorization>{};
                    if (value->coefficients.size() != 1) domain("constant input requires nonzero constant factors");
                    supplied = ring.multiply(supplied, value->coefficients);
                }
                const auto numerator = take(numbers::rational_parts(unit, context)).numerator;
                if (!ring.equal(supplied, {numerator})) domain("lifted product does not match integer normalization");
            }
            measure_output(unit, output_nodes, execution);
            measure_output(one, output_nodes, execution);
            return std::optional<RecombinedFactorization>{RecombinedFactorization{
                {unit, {}, {}}, one, FactorizationCompleteness::Complete}};
        }
        const auto unit = input->coefficients.back();
        auto monic = take(algebra::monic(expression, variable, CoefficientDomain::Rational, context))->expression;
        RecombinedFactorization result{{unit, {}, {}}, monic, FactorizationCompleteness::Incomplete};
        if (lifted.factors.empty()) {
            measure_output(unit, output_nodes, execution);
            measure_output(monic, output_nodes, execution);
            return std::optional<RecombinedFactorization>{std::move(result)};
        }
        auto denominator = one;
        for (const auto &coefficient : input->coefficients) {
            require(execution.step());
            denominator = take(numbers::lcm(denominator, take(numbers::rational_parts(coefficient, context)).denominator, context));
        }
        Poly integral;
        collection(input->coefficients.size(), execution);
        integral.reserve(input->coefficients.size());
        for (const auto &coefficient : input->coefficients) {
            require(execution.step());
            integral.push_back(take(lmcas::multiply(coefficient, denominator, context)));
        }
        ModularPolynomials ring(modulus, execution), field(p, execution);
        if (zero(field.reduce(integral.back()))) domain("prime erases the normalized leading coefficient");
        collection(lifted.factors.size(), execution);
        std::vector<Poly> seeds;
        seeds.reserve(lifted.factors.size());
        Poly supplied_product{one};
        bool irreducible_seeds = true;
        std::size_t degree = 0;
        for (const auto &factor : lifted.factors) {
            require(execution.step());
            auto value = take(coefficients(factor, variable, CoefficientDomain::Integer, context));
            if (!value) return std::optional<RecombinedFactorization>{};
            auto reduced = field.reduced(value->coefficients);
            if (reduced.empty() || reduced.size() != value->coefficients.size()) domain("zero or degree-dropping lifted factor");
            if (reduced.size() - 1 > integral.size() - 1 - degree) domain("lifted factor degrees do not match input");
            degree += reduced.size() - 1;
            supplied_product = ring.multiply(supplied_product, value->coefficients);
            if (reduced.size() == 1) continue;
            if (field.gcd(reduced, field.derivative(reduced)).size() != 1 ||
                nullspace(field.monic(reduced), lifted.prime, field).size() != 1)
                irreducible_seeds = false;
            seeds.push_back(ring.reduced(value->coefficients));
        }
        if (degree != integral.size() - 1 || !ring.equal(supplied_product, integral))
            domain("lifted product does not match integer normalization");
        // Repeated reductions are valid congruences, but cannot certify a square-free factorization.
        if (field.gcd(field.reduced(integral), field.derivative(integral)).size() != 1)
            irreducible_seeds = false;
        const bool sufficient = take(numeric_compare(modulus, reconstruction_threshold(integral, execution), context)) > 0;
        bool certified = true;
        collection(seeds.size(), execution);
        std::vector<std::size_t> active(seeds.size());
        std::iota(active.begin(), active.end(), std::size_t{0});
        auto remaining_degree = integral.size() - 1;
        while (active.size() > 1 && remaining_degree > 1) {
            require(execution.step());
            bool found = false;
            for (std::size_t width = 1; width <= active.size() / 2 && !found; ++width) {
                collection(width, execution);
                std::vector<std::size_t> positions(width);
                std::iota(positions.begin(), positions.end(), std::size_t{0});
                do {
                    require(execution.step());
                    Poly candidate{one};
                    for (const auto position : positions) {
                        require(execution.step());
                        candidate = ring.multiply(candidate, seeds[active[position]]);
                    }
                    if (candidate.size() <= 1 || candidate.size() - 1 >= remaining_degree) continue;
                    const auto candidate_degree = candidate.size() - 1;
                    auto divisor = reconstruct_candidate(candidate, integral.back(), result.remaining_cofactor, variable, ring);
                    if (!divisor) continue;
                    collection(result.factorization.factors.size() + 1, execution);
                    result.factorization.factors.push_back({std::move(divisor->factor), 1});
                    certified = certified && (candidate_degree == 1 || (sufficient && irreducible_seeds));
                    result.remaining_cofactor = std::move(divisor->quotient);
                    remaining_degree -= candidate_degree;
                    for (std::size_t cursor = positions.size(); cursor != 0; --cursor) {
                        require(execution.step());
                        active.erase(active.begin() + static_cast<std::ptrdiff_t>(positions[cursor - 1]));
                    }
                    found = true;
                    break;
                } while (next_combination(positions, active.size(), execution));
            }
            if (!found) break;
        }
        if (certified && (remaining_degree <= 1 || (sufficient && irreducible_seeds))) {
            collection(result.factorization.factors.size() + 1, execution);
            result.factorization.factors.push_back({result.remaining_cofactor, 1});
            result.remaining_cofactor = one;
            result.completeness = FactorizationCompleteness::Complete;
        }
        measure_output(result.factorization.coefficient, output_nodes, execution);
        measure_output(result.remaining_cofactor, output_nodes, execution);
        for (const auto &factor : result.factorization.factors)
            measure_output(factor.expression, output_nodes, execution);
        return std::optional<RecombinedFactorization>{std::move(result)};
    });
}

Outcome<std::optional<SquareFreeSplit>> square_free_split(
    Expression expression, Expression variable, Context &context) {
    return guarded([&]() -> Outcome<std::optional<SquareFreeSplit>> {
        Execution execution(context);
        auto factorization = take(square_free_factor(expression, variable, context));
        if (!factorization) return std::optional<SquareFreeSplit>{};
        auto square_free = factorization->coefficient;
        auto repeated = take(integer(1, context));
        bool had_repeated = false;
        for (const auto &factor : factorization->factors) {
            require(execution.step());
            square_free = take(lmcas::multiply(square_free, factor.expression, context));
            if (factor.multiplicity > 1) {
                had_repeated = true;
                repeated = take(lmcas::multiply(repeated, take(lmcas::power(factor.expression,
                    unsigned_value(factor.multiplicity - 1, context), context)), context));
            }
        }
        std::size_t output_nodes = 0;
        measure_output(square_free, output_nodes, execution);
        measure_output(repeated, output_nodes, execution);
        return std::optional<SquareFreeSplit>{SquareFreeSplit{std::move(square_free), std::move(repeated), had_repeated}};
    });
}

} // namespace lmcas::algebra
