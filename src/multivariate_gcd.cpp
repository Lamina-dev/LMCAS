#include <lmcas/multivariate.hpp>

#include "sparse_polynomial.hpp"

namespace lmcas::algebra {
namespace {
using namespace sparse_detail;

class GcdWork : public SparseWork {
public:
    using SparseWork::SparseWork;

    Expression finish(const Polynomial &polynomial) {
        auto result = expression(polynomial);
        output(result);
        return result;
    }
    Expression main_degree(const Polynomial &polynomial, std::size_t index) {
        auto result = zero_;
        for (const auto &term : polynomial) {
            step();
            if (compare(term.powers[index], result) > 0) result = term.powers[index];
        }
        return result;
    }
    std::pair<std::size_t, bool> active(const Polynomial &polynomial) {
        auto index = variables_.size();
        for (const auto &term : polynomial) for (std::size_t i = 0; i < variables_.size(); ++i) {
            step();
            if (zero(term.powers[i])) continue;
            if (index != variables_.size() && index != i) return {index, true};
            index = i;
        }
        return {index, false};
    }
    bool scalar(const Polynomial &polynomial) {
        return polynomial.empty() || (polynomial.size() == 1 && zero(degree(polynomial.front().powers)));
    }
    void scale(Polynomial &polynomial, const Expression &factor) {
        for (auto &term : polynomial) {
            step(); term.coefficient = take(multiply(term.coefficient, factor, context()));
        }
    }
    Expression rational_gcd(const Expression &a, const Expression &b) {
        auto left = take(numbers::rational_parts(a, context()));
        auto right = take(numbers::rational_parts(b, context()));
        return take(divide(take(numbers::gcd(left.numerator, right.numerator, context())),
            take(numbers::lcm(left.denominator, right.denominator, context())), context()));
    }
    Polynomial public_gcd(Polynomial a, Polynomial b) {
        if (a.empty()) return primitive(std::move(b));
        if (b.empty()) return primitive(std::move(a));
        auto factor = rational_gcd(content(a), content(b));
        const auto av = active(a), bv = active(b);
        if (!av.second && !bv.second && (av.first == variables_.size() || av.first != bv.first))
            return constant(std::move(factor));
        auto result = gcd(std::move(a), std::move(b));
        if (av.second || bv.second) result = primitive(std::move(result));
        scale(result, factor);
        return result;
    }
    struct Coefficient { Expression exponent; Polynomial polynomial; };
    std::vector<Coefficient> coefficients(const Polynomial &polynomial, std::size_t index) {
        std::vector<Coefficient> result;
        for (const auto &term : polynomial) {
            step();
            const auto &exponent = term.powers[index];
            auto it = result.begin();
            while (it != result.end() && compare(it->exponent, exponent) < 0) { step(); ++it; }
            if (it == result.end() || compare(it->exponent, exponent) != 0) {
                storage(product(sum(result.size(), 1), 2));
                it = result.insert(it, Coefficient{exponent, {}});
            }
            auto powers = copy(term.powers);
            powers[index] = zero_;
            insert(it->polynomial, std::move(powers), term.coefficient);
        }
        return result;
    }
    Polynomial coefficient_gcd(const Polynomial &polynomial, std::size_t index, bool historical = false) {
        auto grouped = coefficients(polynomial, index);
        if (grouped.empty()) return {};
        auto result = std::move(grouped.front().polynomial);
        if (!historical) monic(result);
        for (std::size_t i = 1; i < grouped.size(); ++i) {
            step();
            if (!historical && scalar(result)) return constant(one_);
            result = historical ? public_gcd(std::move(result), std::move(grouped[i].polynomial)) :
                gcd(std::move(result), std::move(grouped[i].polynomial));
        }
        if (historical && result.front().coefficient.number_properties()->signbit)
            scale(result, take(negate(one_, context())));
        return result;
    }
    Polynomial variable_content(const Polynomial &polynomial, std::optional<std::size_t> index) {
        if (!index || zero(main_degree(polynomial, *index))) return copy(polynomial);
        return coefficient_gcd(polynomial, *index, true);
    }
    Polynomial leading(const Polynomial &polynomial, std::size_t index, const Expression &highest) {
        Polynomial result;
        for (const auto &term : polynomial) {
            step();
            if (compare(term.powers[index], highest) != 0) continue;
            auto powers = copy(term.powers);
            powers[index] = zero_;
            insert(result, std::move(powers), term.coefficient);
        }
        return result;
    }
    Polynomial pseudo_remainder(Polynomial a, const Polynomial &b, std::size_t index) {
        const auto db = main_degree(b, index);
        const auto lb = leading(b, index, db);
        while (!a.empty()) {
            step();
            const auto da = main_degree(a, index);
            if (compare(da, db) < 0) break;
            auto la = leading(a, index, da);
            const auto shift = take(subtract(da, db, context()));
            for (auto &term : la) { step(); term.powers[index] = shift; }
            auto subtractand = multiply_polynomials(la, b);
            a = multiply_polynomials(lb, a);
            for (auto &term : subtractand) {
                step();
                insert(a, std::move(term.powers), take(negate(term.coefficient, context())));
            }
            // Rational-unit rescaling preserves the primitive part and controls coefficient growth.
            monic(a);
        }
        return a;
    }
    Polynomial gcd(Polynomial a, Polynomial b) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (a.empty()) { monic(b); return b; }
        if (b.empty()) { monic(a); return a; }
        if (scalar(a) || scalar(b)) return constant(one_);
        const auto index = active(a).first;
        auto ca = coefficient_gcd(a, index), cb = coefficient_gcd(b, index);
        a = quotient(std::move(a), ca);
        b = quotient(std::move(b), cb);
        auto common = gcd(std::move(ca), std::move(cb));
        // Primitive PRS in Q[remaining variables][main variable]. Each
        // remainder lowers main degree; coefficient GCDs have fewer variables.
        if (compare(main_degree(a, index), main_degree(b, index)) < 0) std::swap(a, b);
        while (!b.empty()) {
            step();
            auto remainder = pseudo_remainder(std::move(a), b, index);
            if (!remainder.empty()) {
                auto divisor = coefficient_gcd(remainder, index);
                remainder = quotient(std::move(remainder), divisor);
            }
            a = std::move(b);
            b = std::move(remainder);
        }
        auto result = multiply_polynomials(common, a);
        monic(result);
        return result;
    }
    Polynomial derivative(const Polynomial &polynomial, std::size_t index) {
        Polynomial result;
        for (const auto &term : polynomial) {
            step();
            if (zero(term.powers[index])) continue;
            auto powers = copy(term.powers);
            powers[index] = take(subtract(powers[index], one_, context()));
            insert(result, std::move(powers), take(multiply(term.coefficient, term.powers[index], context())));
        }
        return result;
    }
    MultivariateSquareFreeDecomposition square_free(Polynomial polynomial, std::optional<std::size_t> index) {
        if (!index || zero(main_degree(polynomial, *index))) return {finish(polynomial), {}};
        auto coefficient = coefficient_gcd(polynomial, *index);
        polynomial = quotient(std::move(polynomial), coefficient);
        auto repeated = gcd(copy(polynomial), derivative(polynomial, *index));
        auto remaining = quotient(std::move(polynomial), repeated);
        std::vector<Expression> components;
        while (!scalar(remaining)) {
            step();
            storage(sum(components.size(), 1));
            auto common = gcd(copy(remaining), copy(repeated));
            auto component = quotient(std::move(remaining), common);
            auto unit = content(component);
            if (component.front().coefficient.number_properties()->signbit) unit = take(negate(unit, context()));
            for (auto &term : component) {
                step(); term.coefficient = take(divide(term.coefficient, unit, context()));
            }
            const auto multiplicity = take(numbers::from_unsigned(sum(components.size(), 1), context()));
            scale(coefficient, take(power(unit, multiplicity, context())));
            components.push_back(finish(component));
            remaining = std::move(common);
            repeated = quotient(std::move(repeated), remaining);
        }
        return {finish(coefficient), std::move(components)};
    }
};
} // namespace

Outcome<std::optional<Expression>> multivariate_gcd(Expression a, Expression b,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<Expression>([&] {
        GcdWork work(variables, order, context);
        auto left = work.input(a), right = work.input(b);
        return work.finish(work.public_gcd(std::move(left), std::move(right)));
    });
}
Outcome<std::optional<Expression>> multivariate_content(Expression expression, Expression main_variable,
    const std::vector<Expression> &variables, Context &context) {
    return recognized<Expression>([&] {
        GcdWork work(variables, MonomialOrder::Lex, context);
        const auto index = work.variable_index(main_variable);
        return work.finish(work.variable_content(work.input(expression), index));
    });
}
Outcome<std::optional<Expression>> multivariate_primitive_part(Expression expression, Expression main_variable,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<Expression>([&] {
        GcdWork work(variables, MonomialOrder::Lex, context);
        const auto index = work.variable_index(main_variable);
        auto polynomial = work.input(expression);
        if (!polynomial.empty()) {
            auto content = work.variable_content(polynomial, index);
            polynomial = work.quotient(std::move(polynomial), content);
        }
        if (order == MonomialOrder::Lex) return work.finish(polynomial);
        GcdWork ordered(variables, order, context);
        Polynomial result;
        for (auto &term : polynomial) ordered.insert(result, std::move(term.powers), std::move(term.coefficient));
        return ordered.finish(result);
    });
}
Outcome<std::optional<MultivariateSquareFreeDecomposition>> multivariate_square_free_decompose(
    Expression expression, Expression main_variable, const std::vector<Expression> &variables, Context &context) {
    return recognized<MultivariateSquareFreeDecomposition>([&] {
        GcdWork work(variables, MonomialOrder::Lex, context);
        const auto index = work.variable_index(main_variable);
        return work.square_free(work.input(expression), index);
    });
}

} // namespace lmcas::algebra
