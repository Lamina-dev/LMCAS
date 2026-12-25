#include "reasoning.hpp"

namespace lmcas::semantics::detail {

Expression Reasoning::cancel_logarithms(const Expression &value) {
    if (value.precision() || (value.kind() != Kind::Add && value.kind() != Kind::Subtract) ||
        !(polynomial_shape(value).functions &
          (std::uint64_t{1} << (static_cast<unsigned>(Function::Ln) % 64)))) return value;
    std::vector<std::pair<Expression, Number>> logarithms;
    std::optional<Expression> remainder;
    auto numerator = take(Number::integer(0, execution_));
    auto denominator = take(Number::integer(1, execution_));
    const auto collect = [&](const auto &self, const Expression &term, bool negative) -> void {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (term.kind() == Kind::Add || term.kind() == Kind::Subtract) {
            self(self, take(term.child(0)), negative);
            self(self, take(term.child(1)), negative != (term.kind() == Kind::Subtract));
            return;
        }
        if (term.kind() == Kind::Negate) {
            self(self, take(term.child(0)), !negative);
            return;
        }
        const auto logarithm = scale_basis(term);
        if (logarithm.function() == Function::Ln) {
            const auto argument = take(logarithm.child(0));
            // These laws require known positive finite reals, not formal premises.
            if (is(argument, Property::Real) && is(argument, Property::Positive)) {
                auto coefficient = proportional(term, logarithm);
                if (coefficient && !coefficient->is_zero()) {
                    if (negative) coefficient = take(coefficient->negate(execution_));
                    auto parts = take(coefficient->rational_parts(execution_));
                    numerator = take(Number::integer_gcd(numerator, parts[0], execution_));
                    denominator = take(Number::integer_lcm(denominator, parts[1], execution_));
                    take(execution_.terms(1));
                    logarithms.emplace_back(argument, std::move(*coefficient));
                    return;
                }
            }
        }
        auto rest = negative ? take(negate(term, context())) : term;
        remainder = remainder ? take(add(*remainder, rest, context())) : std::move(rest);
    };
    collect(collect, value, false);
    if (logarithms.size() < 2) return value;
    const auto scale = take(Number::divide(numerator, denominator, execution_));
    auto product = take(integer(1, context()));
    for (const auto &term : logarithms) {
        auto exponent = take(lmcas::detail::make_number(
            take(Number::divide(term.second, scale, execution_)), execution_));
        product = take(multiply(product, take(power(term.first, exponent, context())), context()));
    }
    // Only remove a zero log sum; never expand ordinary logs into larger forms.
    std::vector<Condition> conditions;
    product = rewrite(product, false, conditions);
    std::vector<Radical> radicals;
    auto difference = rational_radicals(take(subtract(product, take(integer(1, context())), context())), radicals);
    auto normalized = polynomial_normal_form(std::move(difference), conditions, true);
    if (!conditions.empty() || !number_is(normalized, 0)) return value;
    return remainder ? std::move(*remainder) : take(integer(0, context()));
}

unsigned Reasoning::exponential_count(const Expression &value) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (value.function() == Function::Exp) return 1;
    if (value.kind() != Kind::Multiply) return 0;
    const auto left = exponential_count(take(value.child(0)));
    return left >= 2 ? 2 : std::min(2U, left + exponential_count(take(value.child(1))));
}

std::optional<Expression> Reasoning::strip_exponentials(const Expression &value, std::optional<Expression> &argument) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (value.function() == Function::Exp) {
        const auto term = take(value.child(0));
        argument = argument ? take(add(*argument, term, context())) : term;
        return {};
    }
    if (value.kind() != Kind::Multiply) return value;
    auto left = strip_exponentials(take(value.child(0)), argument);
    auto right = strip_exponentials(take(value.child(1)), argument);
    if (!left) return right;
    if (!right) return left;
    if (same(*left, take(value.child(0))) && same(*right, take(value.child(1)))) return value;
    return take(multiply(*left, *right, context()));
}

} // namespace lmcas::semantics::detail
