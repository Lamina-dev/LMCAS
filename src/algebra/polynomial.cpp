#include "polynomial_internal.hpp"
#include "prime_field.hpp"
#include <lmcas/solve.hpp>

#include <unordered_map>
#include <unordered_set>

namespace lmcas::algebra {
using namespace polynomial_detail;

bool PolynomialWork::coprime_image(const Coefficients &left, const Coefficients &right) {
    // A degree-preserving reduction with unit gcd certifies coprimality
    // over Q. A bad prime or a common factor leaves the exact PRS in charge.
    constexpr std::uint32_t p = 65521;
    if (context().budget().max_integer_bits < 16) return false;
    PrimeField field(p, context());
    storage(left.size());
    storage(right.size());
    PrimeField::Vector a, b;
    return field.project(left, a) && field.project(right, b) && field.coprime(std::move(a), std::move(b));
}

void PolynomialWork::cancel_common(Coefficients &numerator, Coefficients &denominator, CoefficientDomain domain) {
    if (numerator.size() <= 1 || denominator.size() <= 1) return;
    const auto common = gcd(copy(numerator), copy(denominator), domain);
    if (common.size() <= 1) return;
    for (auto *p : {&numerator, &denominator}) {
        auto divided = division(std::move(*p), common, false, domain);
        if (!divided.remainder.empty()) throw Unsupported{};
        *p = std::move(divided.quotient);
    }
}

Coefficients PolynomialWork::inverse_modulo(Coefficients value, const Coefficients &modulus,
    CoefficientDomain domain) {
    auto right = division(std::move(value), modulus, false, domain).remainder;
    if (right.size() == 1) return scale_divide({one_}, right.front(), domain);
    auto left = copy(modulus);
    Coefficients a, b{one_};
    while (right.size() > 1) {
        auto divided = division(std::move(left), right, false, domain);
        left = std::move(right);
        right = std::move(divided.remainder);
        auto next = combined(std::move(a), convolution(divided.quotient, b), true);
        a = std::move(b);
        b = division(std::move(next), modulus, false, domain).remainder;
    }
    if (right.empty()) throw Unsupported{};
    return scale_divide(std::move(b), right.front(), domain);
}

std::vector<Coefficients> PolynomialWork::principal_part(const Coefficients &numerator,
    const Coefficients &denominator, const Coefficients &factor, std::size_t multiplicity,
    CoefficientDomain domain) {
    auto block = copy(factor);
    for (std::size_t n = 1; n < multiplicity; ++n) block = convolution(block, factor);
    auto complement = division(copy(denominator), block, false, domain);
    if (!complement.remainder.empty()) throw Unsupported{};
    const auto inverse = inverse_modulo(std::move(complement.quotient), block, domain);
    auto residue = division(convolution(numerator, inverse), block, false, domain).remainder;
    // Expand the residue in base factor to separate the pole orders.
    storage(multiplicity);
    std::vector<Coefficients> result(multiplicity);
    for (auto n = multiplicity; n && !residue.empty(); --n) {
        auto part = division(std::move(residue), factor, false, domain);
        result[n - 1] = std::move(part.remainder);
        residue = std::move(part.quotient);
    }
    return result;
}

// Node keys borrow from one live input. Exactness below a binder is weaker
// than rational dependence on the outer coordinate.
struct PolynomialWork::Input {
    std::unordered_set<const detail::Node *> exact;
    std::unordered_map<const detail::Node *, bool> dependent;
    struct Projection {
        std::size_t remaining = 1;
        std::size_t premises = 0;
        std::optional<Coefficients> values;
    };
    std::unordered_map<const detail::Node *, Projection> repeated;
};

void PolynomialWork::exact_tree(const Expression &value, bool rational) {
    Input input;
    inspect(value, rational, input);
}

bool PolynomialWork::inspect(const Expression &value, bool rational, Input &input) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    step();
    const auto *node = detail::ExpressionAccess::get(value);
    if (node->has_approximation) throw Unsupported{};
    if (const auto *number = detail::number(value)) {
        if (!number->is_finite()) throw Unsupported{};
        return false;
    }
    if (node->kind == Kind::Symbol)
        return rational && take(detail::structural_equal(value, variable_, execution_));
    const auto &children = detail::compound(*node)->children;
    if (!rational) {
        if (detail::ExpressionAccess::shared(value) && !input.exact.insert(node).second) return false;
        for (const auto &child : children) inspect(child, false, input);
        return false;
    }
    const auto known = input.dependent.find(node);
    if (known != input.dependent.end()) {
        ++input.repeated[node].remaining;
        return known->second;
    }
    bool arithmetic = true;
    switch (node->kind) {
    case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
    case Kind::NaryAdd: case Kind::NaryMultiply: case Kind::Negate: break;
    case Kind::Power: {
        const auto *exponent = detail::number(children[1]);
        arithmetic = exponent && exponent->is_integer();
        break;
    }
    default: arithmetic = false;
    }
    if (!arithmetic && take(detail::occurs_free(value, variable_, execution_))) throw Unsupported{};
    bool dependent = false;
    for (const auto &child : children) dependent |= inspect(child, arithmetic, input);
    input.dependent.emplace(node, dependent);
    return dependent;
}

Coefficients PolynomialWork::recognize(const Expression &value) {
    Input input;
    inspect(value, true, input);
    return project(value, input);
}

Coefficients PolynomialWork::project(const Expression &value, Input &input) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    step();
    const auto *node = detail::ExpressionAccess::get(value);
    if (node->kind == Kind::Symbol && take(detail::structural_equal(value, variable_, execution_))) {
        auto values = blank(2);
        values[1] = one_;
        return values;
    }
    const auto *data = detail::compound(*node);
    if (!data || !input.dependent.at(node)) {
        auto scalar = coefficient(value);
        if (is_zero(scalar)) return {};
        storage(1);
        return {std::move(scalar)};
    }
    const auto child = [&](std::size_t i) {
        const auto &term = data->children[i];
        const auto saved = input.repeated.find(detail::ExpressionAccess::get(term));
        if (saved == input.repeated.end()) return project(term, input);
        auto &entry = saved->second;
        if (!entry.values || entry.premises != conditions_.size()) {
            entry.values = project(term, input);
            entry.premises = conditions_.size();
        }
        if (--entry.remaining == 0) {
            auto result = std::move(*entry.values);
            input.repeated.erase(saved);
            return result;
        }
        return copy(*entry.values);
    };
    switch (node->kind) {
    case Kind::Add: case Kind::NaryAdd: case Kind::Subtract: {
        auto left = child(0);
        for (std::size_t i = 1; i < data->children.size(); ++i) {
            const auto &term = data->children[i];
            if (term.kind() == Kind::Power) {
                const auto &power = detail::compound(*detail::ExpressionAccess::get(term))->children;
                const auto *exponent = detail::number(power[1]);
                if (exponent && exponent->is_integer() && !exponent->is_negative() && !exponent->is_zero() &&
                    take(detail::structural_equal(power[0], variable_, execution_))) {
                    const auto degree = exponent_size(power[1]);
                    if (degree >= left.size()) {
                        const auto size = sum(degree, 1);
                        take(execution_.terms(size));
                        take(execution_.nodes(size));
                        take(execution_.step(size - left.size()));
                        left.resize(size, zero_);
                    }
                    left[degree] = normal(node->kind == Kind::Subtract ?
                        take(subtract(left[degree], one_, context())) : take(add(left[degree], one_, context())));
                    trim(left);
                    continue;
                }
            }
            left = combined(std::move(left), child(i), node->kind == Kind::Subtract);
        }
        return left;
    }
    case Kind::Negate: {
        auto values = child(0);
        for (auto &entry : values) { step(); entry = normal(take(negate(entry, context()))); }
        return values;
    }
    case Kind::Multiply: case Kind::NaryMultiply: {
        auto values = child(0);
        for (std::size_t i = 1; i < data->children.size(); ++i)
            values = convolution(values, child(i));
        return values;
    }
    case Kind::Divide: {
        auto denominator = child(1);
        if (denominator.empty()) throw Failure{ErrorCode::Domain, "zero polynomial divisor"};
        if (denominator.size() != 1) throw Unsupported{};
        return scale_divide(child(0), denominator.front(), domain_);
    }
    case Kind::Power: {
        const auto &exponent = data->children[1];
        const auto n = exponent_size(exponent);
        if (n && take(detail::structural_equal(data->children[0], variable_, execution_))) {
            auto values = blank(sum(n, 1));
            values.back() = one_;
            return values;
        }
        auto base = child(0);
        if (!n) {
            const auto proof = take(semantics::query(data->children[0], Property::Nonzero, context()));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) throw Unsupported{};
            storage(1);
            return {one_};
        }
        if (base.empty()) return {};
        storage(sum(product(base.size() - 1, n), 1));
        Coefficients result{one_};
        auto remaining = n;
        while (remaining) {
            step();
            if (remaining & 1U) result = convolution(result, base);
            remaining >>= 1U;
            if (remaining) base = convolution(base, base);
        }
        return result;
    }
    default: throw Unsupported{};
    }
}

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
