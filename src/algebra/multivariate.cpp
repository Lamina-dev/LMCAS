#include <lmcas/multivariate.hpp>

#include "sparse_polynomial.hpp"

namespace lmcas::algebra {
namespace {
using namespace sparse_detail;

class MultivariateWork : public SparseWork {
public:
    using SparseWork::SparseWork;

    Expression finish(const Polynomial &polynomial) {
        auto result = expression(polynomial);
        output(result);
        return result;
    }
    std::vector<MultivariateTerm> terms(const Polynomial &polynomial) {
        storage(product(polynomial.size(), 2));
        std::vector<MultivariateTerm> result;
        result.reserve(polynomial.size());
        for (const auto &term : polynomial) {
            step();
            auto monomial = expression(term.powers);
            output(term.coefficient); output(monomial);
            result.push_back({term.coefficient, std::move(monomial)});
        }
        return result;
    }
    MultivariateProperties properties(const Polynomial &polynomial) {
        storage(variables_.size());
        auto total = polynomial.empty() ? take(integer(-1, context())) : zero_;
        std::vector<Expression> degrees(variables_.size(), total);
        bool homogeneous = true;
        std::optional<Expression> first_degree;
        for (const auto &term : polynomial) {
            step();
            auto current = degree(term.powers);
            if (!first_degree) first_degree = current;
            else if (compare(current, *first_degree) != 0) homogeneous = false;
            if (compare(current, total) > 0) total = std::move(current);
            for (std::size_t i = 0; i < degrees.size(); ++i) {
                step();
                auto exponent = power_at(term.powers, i);
                if (compare(exponent, degrees[i]) > 0) degrees[i] = std::move(exponent);
            }
        }
        std::size_t active = 0;
        for (const auto &value : degrees) {
            if (compare(value, zero_) > 0) ++active;
            output(value);
        }
        output(total);
        return {std::move(total), std::move(degrees), polynomial.empty(), active == 0,
                active <= 1, homogeneous, polynomial.size()};
    }
    Polynomial leading(Polynomial polynomial, const Expression &variable) {
        const auto index = variable_index(variable);
        if (!index || polynomial.empty()) return polynomial;
        auto highest = zero_;
        for (const auto &term : polynomial) {
            step();
            auto exponent = power_at(term.powers, *index);
            if (compare(exponent, highest) > 0) highest = std::move(exponent);
        }
        Polynomial result;
        for (auto &term : polynomial) {
            step();
            if (compare(power_at(term.powers, *index), highest) != 0) continue;
            set_power(term.powers, *index, zero_);
            insert(result, std::move(term.powers), std::move(term.coefficient));
        }
        return result;
    }
    MultivariateEvaluation evaluate(const Polynomial &polynomial, const std::vector<Rule> &replacements) {
        // Reuse rule validation and structural conflict semantics, independently
        // of whether a key occurs in this polynomial.
        take(substitute(one_, replacements, context()));
        storage(variables_.size());
        std::vector<std::optional<Expression>> values(variables_.size());
        const std::vector<Expression> no_variables;
        SparseWork scalars(no_variables, order_, context());
        for (const auto &replacement : replacements) {
            const auto index = variable_index(replacement.left());
            auto scalar = scalars.input(replacement.right());
            if (index) values[*index] = scalar.empty() ? zero_ : scalar.front().coefficient;
        }
        storage(variables_.size());
        std::vector<Expression> remaining;
        remaining.reserve(variables_.size());
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            step(); if (!values[i]) remaining.push_back(variables_[i]);
        }
        MultivariateWork retained(remaining, order_, context());
        Polynomial result;
        for (const auto &term : polynomial) {
            step();
            auto coefficient = term.coefficient;
            auto powers = retained.identity();
            std::size_t next = 0;
            for (std::size_t i = 0; i < variables_.size(); ++i) {
                step();
                if (!values[i]) set_power(powers, next++, power_at(term.powers, i));
                else if (!zero(term.powers, i)) {
                    if (zero(*values[i])) { coefficient = zero_; break; }
                    coefficient = take(multiply(coefficient, take(power(*values[i], power_at(term.powers, i), context())), context()));
                }
            }
            retained.insert(result, std::move(powers), std::move(coefficient));
        }
        auto value = retained.finish(result);
        for (const auto &variable : remaining) retained.output(variable);
        return {std::move(value), std::move(remaining)};
    }
    UnivariateProjection univariate(const Polynomial &polynomial) {
        std::optional<std::size_t> active;
        for (const auto &term : polynomial) {
            for (std::size_t i = 0; i < variables_.size(); ++i) {
                step();
                if (zero(term.powers, i)) continue;
                if (active && *active != i)
                    throw Failure{ErrorCode::Domain, "polynomial has more than one active variable"};
                active = i;
            }
        }
        if (polynomial.empty()) return {};
        if (!active) {
            storage(1); output(polynomial.front().coefficient);
            return {std::nullopt, {polynomial.front().coefficient}};
        }
        // Lex order puts the largest exponent first once only one variable is active.
        std::vector<Expression> coefficients;
        auto limit = take(numbers::from_unsigned(coefficients.max_size() - 1, context()));
        const auto highest = power_at(polynomial.front().powers, *active);
        if (compare(highest, limit) > 0)
            throw Failure{ErrorCode::ResourceLimit, "dense polynomial storage overflow"};
        const auto count = sum(static_cast<std::size_t>(take(detail::number(highest)->to_i64(execution_))), 1);
        storage(count);
        coefficients.assign(count, zero_);
        for (const auto &term : polynomial) {
            step();
            const auto index = static_cast<std::size_t>(take(detail::number(power_at(term.powers, *active))->to_i64(execution_)));
            coefficients[index] = term.coefficient;
        }
        output(variables_[*active]);
        for (const auto &coefficient : coefficients) output(coefficient);
        return {variables_[*active], std::move(coefficients)};
    }
};
} // namespace

Outcome<std::optional<Expression>> multivariate_polynomial(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<Expression>([&] {
        MultivariateWork work(variables, order, context);
        return work.finish(work.input(expression));
    });
}
Outcome<std::optional<std::vector<MultivariateTerm>>> multivariate_terms(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<std::vector<MultivariateTerm>>([&] {
        MultivariateWork work(variables, order, context);
        return work.terms(work.input(expression));
    });
}
Outcome<std::optional<MultivariateProperties>> multivariate_properties(Expression expression,
    const std::vector<Expression> &variables, Context &context) {
    return recognized<MultivariateProperties>([&] {
        MultivariateWork work(variables, MonomialOrder::Lex, context);
        return work.properties(work.input(expression));
    });
}
Outcome<std::optional<Expression>> multivariate_leading_coefficient(Expression expression,
    Expression variable, const std::vector<Expression> &variables, Context &context) {
    return recognized<Expression>([&] {
        MultivariateWork work(variables, MonomialOrder::Lex, context);
        return work.finish(work.leading(work.input(expression), variable));
    });
}
Outcome<std::optional<Expression>> divide_exact(Expression dividend, Expression divisor,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<Expression>([&] {
        MultivariateWork work(variables, order, context);
        auto a = work.input(dividend), b = work.input(divisor);
        return work.finish(work.quotient(std::move(a), b));
    });
}
Outcome<std::optional<Expression>> multivariate_content(Expression expression,
    const std::vector<Expression> &variables, Context &context) {
    return recognized<Expression>([&] {
        MultivariateWork work(variables, MonomialOrder::Lex, context);
        auto result = work.content(work.input(expression));
        work.output(result); return result;
    });
}
Outcome<std::optional<Expression>> multivariate_primitive_part(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<Expression>([&] {
        MultivariateWork work(variables, order, context);
        return work.finish(work.primitive(work.input(expression)));
    });
}
Outcome<std::optional<MultivariateEvaluation>> multivariate_evaluate(Expression expression,
    const std::vector<Rule> &replacements, const std::vector<Expression> &variables,
    MonomialOrder order, Context &context) {
    return recognized<MultivariateEvaluation>([&] {
        MultivariateWork work(variables, order, context);
        return work.evaluate(work.input(expression), replacements);
    });
}
Outcome<std::optional<UnivariateProjection>> to_univariate(Expression expression,
    const std::vector<Expression> &variables, Context &context) {
    return recognized<UnivariateProjection>([&] {
        MultivariateWork work(variables, MonomialOrder::Lex, context);
        return work.univariate(work.input(expression));
    });
}

} // namespace lmcas::algebra
