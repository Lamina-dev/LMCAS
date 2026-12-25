#include <lmcas/complex_analysis.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/relations.hpp>

#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

#include <lmmc/decimal_digits.h>

namespace lmcas::analysis {
namespace {
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;
using detail::Number;
using detail::NumberNumericAccess;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

class Forms {
public:
    explicit Forms(Context &context) : execution_(context) {}
    Context &context() { return execution_.context(); }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution_));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "complex operation requires scalar operands"};
        premise(value, Property::Finite);
    }
    void variable(const Expression &value) {
        take(detail::measure(value, execution_));
        if (value.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "complex locus variable must be a symbol"};
    }
    void premise(const Expression &value, Property property, bool truth = true) {
        premise({value, property, truth});
    }
    void premise(const semantics::Condition &condition) {
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) {
            if (proof.verdict() == Verdict::Proven) return;
            throw Failure{ErrorCode::Domain, "complex operation premise is false"};
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(condition);
    }
    Expression normal(Expression value) {
        detail::AssumptionScope scope(context(), conditions_);
        auto result = take(semantics::simplify(value, context()));
        for (const auto &condition : result.conditions())
            premise(condition);
        return result.expression();
    }
    Expression arithmetic(Kind kind, Expression a, Expression b) {
        detail::AssumptionScope scope(context(), conditions_);
        return normal(take(detail::binary(kind, std::move(a), std::move(b), execution_)));
    }
    Expression function(Function function, Expression value) {
        detail::AssumptionScope scope(context(), conditions_);
        return normal(take(apply(function, std::move(value), context())));
    }
    Expression index(std::size_t value) { return take(numbers::from_unsigned(value, context())); }
    Expression pi() {
        return function(Function::Acos, take(integer(-1, context())));
    }
    Expression polar(Expression radius, Expression angle) {
        const auto real = arithmetic(Kind::Multiply, radius, function(Function::Cos, angle));
        const auto imag = arithmetic(Kind::Multiply, radius, function(Function::Sin, angle));
        detail::AssumptionScope scope(context(), conditions_);
        return normal(take(complex(real, imag, context())));
    }
    semantics::Result finish(Expression value) {
        value = normal(std::move(value));
        std::size_t count = 0;
        measure(value, count);
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, count));
        const auto kind = conditions_.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions_));
    }
    ComplexRoots finish(std::vector<Expression> values) {
        std::size_t count = 0;
        for (auto &value : values) {
            value = normal(std::move(value));
            measure(value, count);
        }
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, count));
        return {std::move(values), std::move(conditions_)};
    }
    void storage(std::size_t count) {
        take(execution_.terms(count));
        take(execution_.nodes(count));
    }
    void step() { take(execution_.step()); }

private:
    void measure(const Expression &value, std::size_t &count) {
        take(detail::measure(value, execution_));
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution_.limits().max_output_nodes - count)
            throw Failure{ErrorCode::ResourceLimit, "complex result occurrence budget exhausted"};
        count += size;
    }
    detail::Execution execution_;
    std::vector<semantics::Condition> conditions_;
};

template<class T, class F>
Outcome<T> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<T> {
        try {
            Forms work(context);
            work.step();
            return call(work);
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<semantics::Result> unary(Expression value, Function function, Context &context) {
    return run<semantics::Result>(context, [&](Forms &work) {
        work.scalar(value);
        if (function == Function::Arg) work.premise(value, Property::Nonzero);
        return work.finish(work.function(function, std::move(value)));
    });
}
Outcome<semantics::Result> binary(Expression a, Expression b, Kind kind, Context &context) {
    return run<semantics::Result>(context, [&](Forms &work) {
        work.scalar(a);
        work.scalar(b);
        if (kind == Kind::Divide) work.premise(b, Property::Nonzero);
        return work.finish(work.arithmetic(kind, std::move(a), std::move(b)));
    });
}

std::vector<Expression> real_quadratic(const Number &a, const Number &b, const Number &c, Context &context) {
    const auto precision = std::max({a.precision(), b.precision(), c.precision()});
    NumericalPolicy policy;
    if (precision > (LMMC_DECIMAL_MAX_PRECISION - 16) / 2)
        throw Failure{ErrorCode::ResourceLimit, "quadratic precision exceeds Decimal limits"};
    const auto root_precision = 2 * precision + 16;
    policy.precision = root_precision;
    detail::Execution work(context, policy), output(context);
    auto rounded = [&](const Number &value, bool negate = false) {
        return take(detail::make_number(value.approximate(precision, output, negate), output));
    };
    if (b.is_zero() && c.is_zero()) {
        auto zero = rounded(c);
        return {zero, zero};
    }

    // Clear only the exact denominators. Keep stored decimals in coefficient/exponent
    // form and allow both products of the discriminant to cancel at full width.
    NumberNumericAccess::Real parts[] = {NumberNumericAccess::lower(a, precision, work),
        NumberNumericAccess::lower(b, precision, work), NumberNumericAccess::lower(c, precision, work)};
    std::int64_t order[3], digits[3];
    for (std::size_t i = 0; i < 3; ++i) {
        const auto *n = parts[i].numerator.get();
        digits[i] = static_cast<std::int64_t>(lmmc_decimal_digits(n));
        order[i] = lmmc_decimal_exponent(n) + digits[i] - 1;
        for (std::size_t j = 0; j < 3; ++j) {
            if (i == j || !parts[j].denominator) continue;
            const auto width = static_cast<std::int64_t>(lmmc_decimal_digits(parts[j].denominator.get()));
            digits[i] += width;
            order[i] += width - 1;
        }
    }
    policy.precision = std::max({policy.precision, 2 * digits[1], digits[0] + digits[2] + 1});
    if (policy.precision > LMMC_DECIMAL_MAX_PRECISION)
        throw Failure{ErrorCode::ResourceLimit, "quadratic discriminant exceeds Decimal limits"};
    const auto product_order = (order[0] + order[2]) / 2;
    const auto scale = c.is_zero() ? order[1] : b.is_zero() ? product_order : std::max(order[1], product_order);
    if (scale) {
        const auto shift = take(NumberNumericAccess::materialize(
            take(Number::integer(-scale, work)), policy.precision, work));
        const auto decimal = take(work.decimal_context(policy.precision));
        for (auto &part : parts) {
            auto *n = part.numerator.get();
            if (lmmc_decimal_is_zero(n)) continue;
            take(work.step(lmmc_decimal_digits(n)));
            std::uint32_t status = 0;
            if (!lmmc_decimal_scaleb_q(n, n, shift.get(), &decimal, &status) ||
                (status & (LMMC_DECIMAL_ERRORS | LMMC_DECIMAL_INEXACT))) {
                output.status(status);
                throw Failure{status & LMMC_DECIMAL_MALLOC_ERROR ? ErrorCode::AllocationFailure :
                    ErrorCode::NumericalRange, "quadratic scaling failed", 0, status};
            }
        }
    }
    auto coefficient = [&](std::size_t i) {
        auto value = take(NumberNumericAccess::import(parts[i].numerator.get(), policy.precision, work));
        for (std::size_t j = 0; j < 3; ++j) {
            if (i == j || !parts[j].denominator) continue;
            auto factor = take(NumberNumericAccess::import(parts[j].denominator.get(), policy.precision, work));
            value = take(Number::multiply(value, factor, work));
        }
        return value;
    };
    auto leading = coefficient(0), linear = coefficient(1);
    auto ordered = [&](Expression large, Expression small) -> std::vector<Expression> {
        if (b.is_negative()) return {large, small};
        return {small, large};
    };
    if (c.is_zero()) return ordered(rounded(take(Number::divide(linear, leading, work)), true), rounded(c));
    const auto constant = coefficient(2);
    const auto two = take(Number::integer(2, work));
    const auto twice_a = take(Number::multiply(two, leading, work));
    // A product below the last guard digit cannot affect the leading product,
    // but squaring it may exceed even the working exponent range.
    const auto square = b.is_zero() || scale - order[1] > policy.precision ? take(Number::integer(0, work)) :
        take(Number::multiply(linear, linear, work));
    const auto product = scale - product_order > policy.precision ? take(Number::integer(0, work)) :
        take(Number::multiply(twice_a, take(Number::multiply(two, constant, work)), work));
    const auto discriminant = take(Number::subtract(square, product, work));
    if (discriminant.is_zero()) {
        auto root = rounded(take(Number::divide(linear, twice_a, work)), true);
        return {root, root};
    }
    if (discriminant.is_negative()) {
        const auto real = rounded(take(Number::divide(linear, twice_a, work)), true);
        const auto magnitude = take(discriminant.negate(work));
        const auto radical = take(magnitude.evaluate(Function::Sqrt, root_precision, work));
        const auto imag = take(Number::divide(radical, twice_a, work));
        return {take(complex(real, rounded(imag), context)), take(complex(real, rounded(imag, true), context))};
    }
    const auto radical = take(discriminant.evaluate(Function::Sqrt, root_precision, work, b.is_negative()));
    const auto sum = take(Number::add(linear, radical, work));
    const auto q = take(Number::divide(sum, take(two.negate(work)), work));
    // The only mathematical q = 0 is the double zero handled above.
    if (q.is_zero()) throw Failure{ErrorCode::NumericalRange, "quadratic root underflow"};
    return ordered(rounded(take(Number::divide(q, leading, work))), rounded(take(Number::divide(constant, q, work))));
}
} // namespace

Outcome<semantics::Result> real_part(Expression value, Context &context) {
    return unary(std::move(value), Function::RealPart, context);
}
Outcome<semantics::Result> imag_part(Expression value, Context &context) {
    return unary(std::move(value), Function::ImagPart, context);
}
Outcome<semantics::Result> conjugate(Expression value, Context &context) {
    return unary(std::move(value), Function::Conjugate, context);
}
Outcome<semantics::Result> complex_add(Expression a, Expression b, Context &context) {
    return binary(std::move(a), std::move(b), Kind::Add, context);
}
Outcome<semantics::Result> complex_subtract(Expression a, Expression b, Context &context) {
    return binary(std::move(a), std::move(b), Kind::Subtract, context);
}
Outcome<semantics::Result> complex_multiply(Expression a, Expression b, Context &context) {
    return binary(std::move(a), std::move(b), Kind::Multiply, context);
}
Outcome<semantics::Result> complex_divide(Expression a, Expression b, Context &context) {
    return binary(std::move(a), std::move(b), Kind::Divide, context);
}
Outcome<semantics::Result> modulus(Expression value, Context &context) {
    return unary(std::move(value), Function::Abs, context);
}
Outcome<semantics::Result> argument(Expression value, Context &context) {
    return unary(std::move(value), Function::Arg, context);
}
Outcome<semantics::Result> polar_form(Expression radius, Expression angle, Context &context) {
    return run<semantics::Result>(context, [&](Forms &work) {
        work.scalar(radius);
        work.scalar(angle);
        work.premise(radius, Property::Real);
        work.premise(angle, Property::Real);
        return work.finish(work.polar(std::move(radius), std::move(angle)));
    });
}

Outcome<ComplexRoots> nth_roots(Expression value, std::size_t degree, Context &context) {
    return run<ComplexRoots>(context, [&](Forms &work) {
        work.scalar(value);
        if (degree == 0)
            throw Failure{ErrorCode::InvalidArgument, "root degree must be positive"};
        work.storage(degree);
        const auto one = work.index(1), n = work.index(degree);
        const auto root = degree == 1 ? value : work.arithmetic(Kind::Power, value,
            work.arithmetic(Kind::Divide, one, n));
        std::vector<Expression> roots;
        roots.reserve(degree);
        roots.push_back(root);
        if (degree == 1) return work.finish(std::move(roots));
        const auto nonzero = take(semantics::query(value, Property::Nonzero, context));
        const auto zero = nonzero.verdict() == Verdict::Disproven && nonzero.conditions().empty();
        if (zero) {
            for (std::size_t k = 1; k < degree; ++k) {
                work.step();
                roots.push_back(root);
            }
        } else {
            const auto turn = work.arithmetic(Kind::Multiply, work.index(2), work.pi());
            for (std::size_t k = 1; k < degree; ++k) {
                work.step();
                const auto angle = work.arithmetic(Kind::Multiply, turn,
                    work.arithmetic(Kind::Divide, work.index(k), n));
                roots.push_back(work.arithmetic(Kind::Multiply, root, work.polar(one, angle)));
            }
        }
        return work.finish(std::move(roots));
    });
}

Outcome<ComplexRoots> quadratic_roots(Expression a, Expression b, Expression c, Context &context) {
    return run<ComplexRoots>(context, [&](Forms &work) {
        work.scalar(a);
        work.scalar(b);
        work.scalar(c);
        work.premise(a, Property::Nonzero);
        work.storage(2);
        if (a.kind() == Kind::Number && b.kind() == Kind::Number && c.kind() == Kind::Number &&
            (a.precision() || b.precision() || c.precision()))
            return work.finish(real_quadratic(*detail::number(a), *detail::number(b), *detail::number(c), context));
        const auto discriminant = work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, b, b), work.arithmetic(Kind::Multiply,
                work.index(4), work.arithmetic(Kind::Multiply, a, c)));
        const auto radical = work.function(Function::Sqrt, discriminant);
        const auto denominator = work.arithmetic(Kind::Multiply, work.index(2), a);
        const auto negative_b = take(negate(b, context));
        auto plus = work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Add, negative_b, radical), denominator);
        auto minus = work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Subtract, negative_b, radical), denominator);
        return work.finish(std::vector<Expression>{std::move(plus), std::move(minus)});
    });
}

Outcome<semantics::Result> circle_locus(
    Expression center, Expression radius, Expression variable, Context &context) {
    return run<semantics::Result>(context, [&](Forms &work) {
        work.scalar(center);
        work.scalar(radius);
        work.variable(variable);
        work.premise(radius, Property::Real);
        work.premise(radius, Property::Nonnegative);
        const auto distance = work.function(Function::Abs,
            work.arithmetic(Kind::Subtract, variable, center));
        return work.finish(take(relations::relation(RelationOp::Equal,
            distance, radius, context)));
    });
}
Outcome<semantics::Result> perpendicular_bisector_locus(
    Expression a, Expression b, Expression variable, Context &context) {
    return run<semantics::Result>(context, [&](Forms &work) {
        work.scalar(a);
        work.scalar(b);
        work.variable(variable);
        const auto left = work.function(Function::Abs, work.arithmetic(Kind::Subtract, variable, a));
        const auto right = work.function(Function::Abs, work.arithmetic(Kind::Subtract, variable, b));
        return work.finish(take(relations::relation(RelationOp::Equal, left, right, context)));
    });
}

Outcome<semantics::Result> distance_ratio_locus(
    Expression a, Expression b, Expression ratio, Expression variable, Context &context) {
    return run<semantics::Result>(context, [&](Forms &work) {
        work.scalar(a);
        work.scalar(b);
        work.scalar(ratio);
        work.variable(variable);
        work.premise(ratio, Property::Nonnegative);
        const auto distance = [&](Expression x, Expression y) {
            return work.function(Function::Abs, work.arithmetic(Kind::Subtract, x, y));
        };
        const auto square = work.arithmetic(Kind::Multiply, ratio, ratio);
        const auto divisor = work.arithmetic(Kind::Subtract, work.index(1), square);
        const auto proof = take(semantics::query(divisor, Property::Nonzero, context));
        if (!proof.conditions().empty() || proof.verdict() != Verdict::Proven)
            return work.finish(take(relations::relation(RelationOp::Equal, distance(variable, a),
                work.arithmetic(Kind::Multiply, ratio, distance(variable, b)), context)));
        const auto center = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract, a,
            work.arithmetic(Kind::Multiply, square, b)), divisor);
        const auto radius = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Multiply, ratio, distance(a, b)),
            work.function(Function::Abs, divisor));
        return work.finish(take(relations::relation(RelationOp::Equal, distance(variable, center), radius, context)));
    });
}

} // namespace lmcas::analysis
