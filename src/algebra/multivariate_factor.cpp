#include <lmcas/multivariate_factor.hpp>

#include "sparse_polynomial.hpp"

#include <algorithm>

namespace lmcas::algebra {
namespace {
using namespace sparse_detail;

class FactorWork : public SparseWork {
public:
    using SparseWork::SparseWork;

    Monomial extract_monomial(Polynomial &polynomial) {
        if (polynomial.empty()) return identity();
        auto powers = copy(polynomial.front().powers);
        for (const auto &term : polynomial) for (std::size_t i = 0; i < powers.size(); ++i) {
            step();
            if (compare(term.powers, powers, i) < 0) set_power(powers, i, power_at(term.powers, i));
        }
        for (auto &term : polynomial) for (std::size_t i = 0; i < powers.size(); ++i) {
            step();
            if (!zero(powers, i)) set_power(term.powers, i, take(subtract(power_at(term.powers, i), power_at(powers, i), context())));
        }
        return powers;
    }
    Expression normalize(Polynomial &polynomial) {
        auto unit = content(polynomial);
        if (polynomial.front().coefficient.number_properties()->signbit)
            unit = take(negate(unit, context()));
        if (compare(unit, one_) != 0) for (auto &term : polynomial) {
            step(); term.coefficient = take(divide(term.coefficient, unit, context()));
        }
        return unit;
    }
    void append(MultivariateFactorization &result, Expression factor, Expression multiplicity) {
        for (auto &old : result.factors) {
            step();
            if (take(detail::structural_equal(old.expression, factor, execution_))) {
                old.multiplicity = take(add(old.multiplicity, multiplicity, context()));
                return;
            }
        }
        storage(product(sum(result.factors.size(), 1), 2));
        result.factors.push_back({std::move(factor), std::move(multiplicity)});
    }
    void append(MultivariateFactorization &result, Polynomial factor, Expression multiplicity) {
        const auto unit = normalize(factor);
        if (compare(unit, one_) != 0)
            result.coefficient = take(multiply(result.coefficient, take(power(unit, multiplicity, context())), context()));
        append(result, expression(factor), std::move(multiplicity));
    }
    std::optional<Polynomial> trial(const Polynomial &dividend, const Polynomial &divisor) {
        try { return quotient(copy(dividend), divisor); }
        catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
            return std::nullopt;
        }
    }
    Polynomial homogenize(const Polynomial &polynomial, std::size_t x, std::optional<std::size_t> y) {
        Polynomial result;
        if (polynomial.empty()) return result;
        const auto highest = power_at(polynomial.front().powers, 0);
        for (const auto &term : polynomial) {
            step();
            auto powers = identity();
            set_power(powers, x, power_at(term.powers, 0));
            if (y) set_power(powers, *y, take(subtract(highest, power_at(powers, x), context())));
            insert(result, std::move(powers), term.coefficient);
        }
        return result;
    }
    void univariate(const Polynomial &polynomial, std::size_t x, std::optional<std::size_t> y,
                    MultivariateFactorization &result) {
        storage(1);
        const std::vector<Expression> variable{variables_[x]};
        SparseWork uni(variable, MonomialOrder::Lex, context());
        Polynomial projected;
        for (const auto &term : polynomial) {
            step();
            auto powers = uni.identity(); set_power(powers, 0, power_at(term.powers, x));
            uni.insert(projected, std::move(powers), term.coefficient);
        }
        auto factors = take(factor_polynomial(uni.expression(projected), variable.front(), context()));
        if (!factors) throw Failure{ErrorCode::InternalInvariant, "univariate factorization rejected rational polynomial"};
        result.coefficient = take(multiply(result.coefficient, factors->factorization.coefficient, context()));
        for (const auto &factor : factors->factorization.factors) {
            step();
            append(result, homogenize(uni.input(factor.expression), x, y),
                take(numbers::from_unsigned(factor.multiplicity, context())));
        }
        if (factors->completeness == FactorizationCompleteness::Incomplete) {
            result.completeness = FactorizationCompleteness::Incomplete;
            result.remaining_cofactor = take(multiply(result.remaining_cofactor,
                expression(homogenize(uni.input(factors->remaining_cofactor), x, y)), context()));
        }
    }
    Polynomial encode(const Polynomial &polynomial, const Monomial &widths, SparseWork &uni) {
        Polynomial result;
        for (const auto &term : polynomial) {
            step();
            auto exponent = zero_;
            for (std::size_t i = widths.size(); i > 0; --i) {
                step();
                exponent = take(add(take(multiply(exponent, power_at(widths, i - 1), context())),
                    power_at(term.powers, i - 1), context()));
            }
            auto powers = uni.identity(); set_power(powers, 0, std::move(exponent));
            uni.insert(result, std::move(powers), term.coefficient);
        }
        return result;
    }
    std::optional<Polynomial> decode(const Polynomial &polynomial, const Monomial &widths) {
        Polynomial result;
        for (const auto &term : polynomial) {
            step();
            auto exponent = power_at(term.powers, 0);
            auto powers = identity();
            for (std::size_t i = 0; i < widths.size(); ++i) {
                step();
                auto division = take(numbers::divmod(exponent, power_at(widths, i), context()));
                set_power(powers, i, std::move(division.remainder));
                exponent = std::move(division.quotient);
            }
            // Carries are decoded, never discarded or interpreted as separate
            // terms. A candidate outside the input degree box cannot divide it.
            if (!zero(exponent)) return std::nullopt;
            insert(result, std::move(powers), term.coefficient);
        }
        return result;
    }
    struct Seed { Polynomial polynomial; std::size_t count; };
    struct Split { Polynomial factor, quotient; };

    std::optional<Split> search(const Polynomial &polynomial, const Monomial &widths,
        SparseWork &uni, const std::vector<Seed> &seeds, std::vector<std::size_t> &chosen,
        std::size_t index, std::size_t count, std::size_t available, const Polynomial &candidate) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (!count) {
            for (std::size_t i = index; i < chosen.size(); ++i) { step(); chosen[i] = 0; }
            auto factor = decode(candidate, widths);
            if (!factor) return std::nullopt;
            *factor = primitive(std::move(*factor));
            auto divided = trial(polynomial, *factor);
            if (!divided) return std::nullopt;
            return Split{std::move(*factor), std::move(*divided)};
        }
        if (index == seeds.size() || count > available) return std::nullopt;
        const auto &seed = seeds[index];
        available -= seed.count;
        chosen[index] = 0;
        if (auto found = search(polynomial, widths, uni, seeds, chosen, index + 1, count, available, candidate))
            return found;
        auto value = uni.copy(candidate);
        const auto end = std::min(seed.count, count);
        for (std::size_t n = 1; n <= end; ++n) {
            step();
            value = uni.multiply_polynomials(value, seed.polynomial);
            chosen[index] = n;
            if (auto found = search(polynomial, widths, uni, seeds, chosen, index + 1, count - n, available, value))
                return found;
        }
        chosen[index] = 0;
        return std::nullopt;
    }
    void kronecker(Polynomial polynomial, Monomial widths, MultivariateFactorization &result) {
        for (std::size_t i = 0; i < widths.size(); ++i) { step(); increment(widths, i); }
        storage(1);
        // This is a private polynomial ring, so the carrier symbol need not
        // be fresh with respect to the source variables.
        const std::vector<Expression> variable{variables_.front()};
        SparseWork uni(variable, MonomialOrder::Lex, context());
        auto encoded = encode(polynomial, widths, uni);
        auto factors = take(factor_polynomial(uni.expression(encoded), variable.front(), context()));
        if (!factors) throw Failure{ErrorCode::InternalInvariant, "Kronecker image rejected by rational factorization"};
        if (factors->completeness == FactorizationCompleteness::Incomplete) {
            // An unproved univariate residual is not an irreducibility oracle.
            result.completeness = FactorizationCompleteness::Incomplete;
            result.remaining_cofactor = take(multiply(result.remaining_cofactor, expression(polynomial), context()));
            return;
        }
        storage(factors->factorization.factors.size());
        std::vector<Seed> seeds;
        seeds.reserve(factors->factorization.factors.size());
        std::size_t total = 0;
        for (const auto &factor : factors->factorization.factors) {
            step();
            total = sum(total, factor.multiplicity);
            seeds.push_back({uni.input(factor.expression), factor.multiplicity});
        }
        storage(seeds.size());
        std::vector<std::size_t> chosen(seeds.size(), 0);
        const auto identity = uni.constant(one_);
        while (total) {
            step();
            std::optional<Split> split;
            std::size_t count = 1;
            for (; count <= total / 2; ++count) {
                step();
                for (auto &n : chosen) { step(); n = 0; }
                split = search(polynomial, widths, uni, seeds, chosen, 0, count, total, identity);
                if (split) break;
            }
            if (!split) {
                append(result, expression(polynomial), one_);
                return;
            }
            polynomial = std::move(split->quotient);
            auto multiplicity = zero_;
            for (;;) {
                step();
                total -= count;
                multiplicity = take(add(multiplicity, one_, context()));
                bool can_repeat = total >= count;
                for (std::size_t i = 0; i < seeds.size(); ++i) {
                    step();
                    seeds[i].count -= chosen[i];
                    if (seeds[i].count < chosen[i]) can_repeat = false;
                }
                if (!can_repeat) break;
                auto divided = trial(polynomial, split->factor);
                if (!divided) break;
                polynomial = std::move(*divided);
            }
            append(result, expression(split->factor), std::move(multiplicity));
        }
        // Gauss's lemma and positive leading coefficients make this unit one.
        if (polynomial.size() != 1 || !zero(degree(polynomial.front().powers)) ||
            compare(polynomial.front().coefficient, one_) != 0)
            throw Failure{ErrorCode::InternalInvariant, "multivariate factorization residual is not one"};
    }
    void factor_into(Polynomial polynomial, MultivariateFactorization &result) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (!polynomial.empty()) {
            result.coefficient = take(multiply(result.coefficient, normalize(polynomial), context()));
            const auto common = extract_monomial(polynomial);
            for (std::size_t i = 0; i < common.size(); ++i) {
                step();
                if (!zero(common, i)) append(result, variables_[i], power_at(common, i));
            }
            auto degrees = identity();
            auto total_degree = zero_;
            const auto first_degree = degree(polynomial.front().powers);
            bool homogeneous = true;
            for (const auto &term : polynomial) {
                step();
                const auto d = degree(term.powers);
                if (compare(d, first_degree) != 0) homogeneous = false;
                if (compare(d, total_degree) > 0) total_degree = d;
                for (std::size_t i = 0; i < degrees.size(); ++i) {
                    step();
                    if (compare(term.powers, degrees, i) > 0) set_power(degrees, i, power_at(term.powers, i));
                }
            }
            std::size_t active = 0, x = 0, y = 0;
            for (std::size_t i = 0; i < degrees.size(); ++i) {
                step();
                if (!zero(degrees, i)) { if (!active) x = i; else y = i; ++active; }
            }
            if (active) {
                if (compare(total_degree, one_) == 0) append(result, expression(polynomial), one_);
                else if (active == 1) univariate(polynomial, x, std::nullopt, result);
                // With common monomials removed, dehomogenization preserves
                // degree and homogenization carries irreducibility from Q[t].
                else if (active == 2 && homogeneous) univariate(polynomial, x, y, result);
                else if (!split_squares(polynomial, result))
                    kronecker(std::move(polynomial), std::move(degrees), result);
            }
        } else result.coefficient = zero_;
    }
    MultivariateFactorization factor(Polynomial polynomial) {
        MultivariateFactorization result{one_, {}, one_, FactorizationCompleteness::Complete};
        factor_into(std::move(polynomial), result);
        output(result.coefficient);
        output(result.remaining_cofactor);
        for (const auto &factor : result.factors) { output(factor.expression); output(factor.multiplicity); }
        return result;
    }
    std::optional<Polynomial> square_root(const Term &term, bool negative) {
        auto coefficient = negative ? take(negate(term.coefficient, context())) : term.coefficient;
        if (coefficient.number_properties()->signbit) return std::nullopt;
        const auto parts = take(numbers::rational_parts(coefficient, context()));
        const auto numerator = take(numbers::integer_sqrt(parts.numerator, context()));
        if (compare(take(multiply(numerator, numerator, context())), parts.numerator) != 0) return std::nullopt;
        const auto denominator = take(numbers::integer_sqrt(parts.denominator, context()));
        if (compare(take(multiply(denominator, denominator, context())), parts.denominator) != 0) return std::nullopt;
        auto powers = identity();
        const auto two = take(integer(2, context()));
        for (std::size_t i = 0; i < powers.size(); ++i) {
            step();
            auto division = take(numbers::divmod(power_at(term.powers, i), two, context()));
            if (!zero(division.remainder)) return std::nullopt;
            set_power(powers, i, std::move(division.quotient));
        }
        Polynomial root;
        insert(root, std::move(powers), take(divide(numerator, denominator, context())));
        return root;
    }
    bool split_squares(const Polynomial &polynomial, MultivariateFactorization &result) {
        if (polynomial.size() != 2) return false;
        const auto positive = polynomial[0].coefficient.number_properties()->signbit ? 1u : 0u;
        auto left = square_root(polynomial[positive], false);
        if (!left) return false;
        auto right = square_root(polynomial[1 - positive], true);
        if (!right) return false;
        auto sum = copy(*left);
        insert(sum, copy(right->front().powers), right->front().coefficient);
        insert(*left, std::move(right->front().powers), take(negate(right->front().coefficient, context())));
        factor_into(std::move(sum), result);
        factor_into(std::move(*left), result);
        return true;
    }
    std::optional<DifferenceOfSquares> squares(const Polynomial &polynomial) {
        if (polynomial.size() != 2) return std::nullopt;
        const auto positive = polynomial[0].coefficient.number_properties()->signbit ? 1u : 0u;
        auto left = square_root(polynomial[positive], false);
        if (!left) return std::nullopt;
        auto right = square_root(polynomial[1 - positive], true);
        if (!right) return std::nullopt;
        auto a = expression(*left), b = expression(*right);
        output(a); output(b);
        return DifferenceOfSquares{std::move(a), std::move(b)};
    }
    std::optional<BinomialDifference> binomial(const Polynomial &polynomial) {
        if (polynomial.size() != 2) return std::nullopt;
        const auto positive = polynomial[0].coefficient.number_properties()->signbit ? 1u : 0u;
        const auto &left = polynomial[positive];
        const auto &right = polynomial[1 - positive];
        if (compare(left.coefficient, one_) != 0 || compare(right.coefficient, take(integer(-1, context()))) != 0)
            return std::nullopt;
        std::optional<std::size_t> x, y;
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            step();
            if (!zero(left.powers, i)) { if (x) return std::nullopt; x = i; }
            if (!zero(right.powers, i)) { if (y) return std::nullopt; y = i; }
        }
        if (!x || !y || *x == *y) return std::nullopt;
        auto exponent = power_at(left.powers, *x);
        if (compare(exponent, one_) <= 0 || compare(exponent, power_at(right.powers, *y)) != 0) return std::nullopt;
        output(variables_[*x]); output(variables_[*y]); output(exponent);
        return BinomialDifference{variables_[*x], variables_[*y], std::move(exponent)};
    }
};

// For widths deg_i(f)+1, substitution is injective on the input degree box.
// Every true divisor g has deg_i(g)<=deg_i(f), so its image is a scalar times
// a multiset of the complete Q[t] factors. Exact sparse trial division rejects
// spurious decoded products (including carry artifacts). We enumerate by
// multiset cardinality: the first divisor cannot have a proper nonconstant
// divisor, whose image would use fewer seeds. After removing it, if no subset
// of size <= half the remaining seeds divides, a proper factorization is
// impossible: one of its two images would use at most half. Repeated seeds
// are counted, not deduplicated, and Gauss's lemma preserves primitive units.
} // namespace

Outcome<std::optional<MultivariateFactorization>> factor_multivariate(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<MultivariateFactorization>([&] {
        FactorWork work(variables, order, context);
        return work.factor(work.input(expression));
    });
}
Outcome<std::optional<DifferenceOfSquares>> difference_of_squares(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<DifferenceOfSquares>([&] {
        FactorWork work(variables, order, context);
        return work.squares(work.input(expression));
    });
}
Outcome<std::optional<BinomialDifference>> binomial_difference(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<BinomialDifference>([&] {
        FactorWork work(variables, order, context);
        return work.binomial(work.input(expression));
    });
}
Outcome<std::optional<CommonMonomial>> common_monomial(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<CommonMonomial>([&] {
        FactorWork work(variables, order, context);
        auto polynomial = work.input(expression);
        auto factor = work.expression(work.extract_monomial(polynomial));
        auto remainder = work.expression(polynomial);
        work.output(factor); work.output(remainder);
        return CommonMonomial{std::move(factor), std::move(remainder)};
    });
}

} // namespace lmcas::algebra
