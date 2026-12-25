#include <lmcas/scalar_tasks.hpp>
#include <lmcas/relations.hpp>

#include "expression_internal.hpp"

namespace lmcas::scalar {
namespace {
using semantics::Property;
using semantics::Verdict;

constexpr ConstantMetadata constants[] = {
    {"EARTH_GRAVITY", "9.80665", "m*s^-2", ConstantSource::Exact, 0},
    {"MOON_GRAVITY", "1.625", "m*s^-2", ConstantSource::Reference, 4},
    {"MARS_GRAVITY", "3.72076", "m*s^-2", ConstantSource::Reference, 6},
    {"WATER_DENSITY", "1000", "kg*m^-3", ConstantSource::Reference, 4},
    {"STANDARD_PRESSURE", "101325", "Pa", ConstantSource::Exact, 0},
    {"STANDARD_TEMPERATURE", "273.15", "K", ConstantSource::Exact, 0},
    {"AIR_DENSITY", "1.225", "kg*m^-3", ConstantSource::Reference, 4},
    {"C", "2.99792458e8", "m*s^-1", ConstantSource::Exact, 0},
    {"G", "6.67430e-11", "m^3*kg^-1*s^-2", ConstantSource::Measured, 6},
    {"H", "6.62607015e-34", "J*s", ConstantSource::Exact, 0},
    {"KB", "1.380649e-23", "J*K^-1", ConstantSource::Exact, 0},
    {"EPSILON_0", "8.8541878128e-12", "F*m^-1", ConstantSource::Measured, 11},
    {"MU_0", "1.25663706212e-6", "H*m^-1", ConstantSource::Measured, 12},
    {"AVOGADRO", "6.02214076e23", "mol^-1", ConstantSource::Exact, 0},
    {"R", "8.31446261815324", "J*mol^-1*K^-1", ConstantSource::Exact, 0},
    {"FARADAY", "96485.3321233100184", "C*mol^-1", ConstantSource::Exact, 0},
    {"AMU", "1.66053906660e-27", "kg", ConstantSource::Measured, 12},
    {"MOLAR_VOLUME_IDEAL", "0.024465", "m^3*mol^-1", ConstantSource::Reference, 5},
    {"ROOM_PRESSURE", "1.0e5", "Pa", ConstantSource::Reference, 2},
    {"ROOM_TEMPERATURE", "297.15", "K", ConstantSource::Reference, 5},
};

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
    return detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Failure &failure) { return failure; }
    });
}

Verdict verdict(const semantics::Proof &proof, detail::Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    require(execution.step());
    for (const auto &condition : proof.conditions()) {
        const auto premise = take(semantics::query(condition, execution.context()));
        if (verdict(premise, execution) != Verdict::Proven)
            return Verdict::Undetermined;
    }
    return proof.verdict();
}

Verdict query(const Expression &value, Property property, detail::Execution &execution) {
    return verdict(take(semantics::query(value, property, execution.context())), execution);
}

bool require_property(const Expression &value, Property property, const char *message,
                      detail::Execution &execution, ErrorCode code = ErrorCode::Domain) {
    const auto result = query(value, property, execution);
    if (result == Verdict::Disproven) throw Failure{code, message};
    return result == Verdict::Proven;
}

Verdict compare(RelationOp operation, const Expression &left, const Expression &right,
                detail::Execution &execution) {
    auto predicate = take(relations::relation(operation, left, right, execution.context()));
    return verdict(take(relations::truth(std::move(predicate), execution.context())), execution);
}
} // namespace

std::size_t constant_count() noexcept { return std::size(constants); }

const ConstantMetadata *constant_metadata(std::size_t index) noexcept {
    return index < std::size(constants) ? &constants[index] : nullptr;
}

const ConstantMetadata *find_constant(std::string_view name) noexcept {
    for (const auto &entry : constants)
        if (entry.name == name) return &entry;
    return nullptr;
}

Outcome<Expression> constant(std::string_view name, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        require(execution.step());
        require(execution.input_bytes(name.size()));
        if (name == "pi") return pi(context);
        if (name == "e") return euler_number(context);
        if (name == "phi") return golden_ratio(context);
        if (name == "i") return imaginary_unit(context);
        const auto *entry = find_constant(name);
        if (!entry) return Failure{ErrorCode::InvalidArgument, "unknown constant"};
        if (name == "R")
            return multiply(take(constant("KB", context)), take(constant("AVOGADRO", context)), context);
        if (name == "FARADAY")
            return multiply(take(constant("AVOGADRO", context)), take(exact("1.602176634e-19", context)), context);
        if (entry->source == ConstantSource::Exact) return exact(entry->decimal, context);
        return detail::make_number(detail::Number::stored_approximate(
            entry->decimal, entry->precision, execution), execution);
    });
}

Outcome<Expression> pi(Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        return apply(Function::Acos, take(integer(-1, context)), context);
    });
}

Outcome<Expression> euler_number(Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        return apply(Function::Exp, take(integer(1, context)), context);
    });
}

Outcome<Expression> golden_ratio(Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        auto root = take(apply(Function::Sqrt, take(integer(5, context)), context));
        auto numerator = take(add(take(integer(1, context)), std::move(root), context));
        return divide(std::move(numerator), take(integer(2, context)), context);
    });
}

Outcome<Expression> imaginary_unit(Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        return complex(take(integer(0, context)), take(integer(1, context)), context);
    });
}

Outcome<std::optional<Classification>> classify(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Classification>> {
        detail::Execution execution(context);
        require(detail::measure(value, execution));
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
            return Failure{ErrorCode::Domain, "classification requires a scalar"};
        if (!require_property(value, Property::Defined, "classification requires a defined value", execution))
            return std::optional<Classification>{};
        const auto finite = query(value, Property::Finite, execution);
        if (finite == Verdict::Proven) return std::optional<Classification>{Classification::Finite};
        if (finite == Verdict::Disproven && query(value, Property::ExtendedReal, execution) == Verdict::Proven)
            return std::optional<Classification>{Classification::Infinite};
        return std::optional<Classification>{};
    });
}

Outcome<std::optional<Expression>> clamp(
    Expression value, Expression lower, Expression upper, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        detail::Execution execution(context);
        for (const auto *operand : {&value, &lower, &upper})
            if (!require_property(*operand, Property::Real, "clamp requires real arguments", execution))
                return std::optional<Expression>{};
        const auto ordered = compare(RelationOp::LessEqual, lower, upper, execution);
        if (ordered == Verdict::Disproven)
            return Failure{ErrorCode::Domain, "clamp requires lower <= upper"};
        if (ordered == Verdict::Undetermined) return std::optional<Expression>{};
        const auto precision = std::max({value.precision(), lower.precision(), upper.precision()});
        const auto selected = [&](Expression result) -> std::optional<Expression> {
            if (precision) result = take(approximate(std::move(result), precision, context));
            return result;
        };
        const auto below = compare(RelationOp::Less, value, lower, execution);
        if (below == Verdict::Proven) return selected(std::move(lower));
        const auto above = compare(RelationOp::Greater, value, upper, execution);
        if (above == Verdict::Proven) return selected(std::move(upper));
        if (below == Verdict::Disproven && above == Verdict::Disproven) return selected(std::move(value));
        auto maximum = take(detail::make_call(Function::Max,
            detail::Children(std::move(value), std::move(lower)), execution));
        return selected(take(detail::make_call(Function::Min,
            detail::Children(std::move(maximum), std::move(upper)), execution)));
    });
}

Outcome<std::optional<Expression>> polar(Expression radius, Expression angle, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        detail::Execution execution(context);
        if (!require_property(radius, Property::Real, "polar radius must be real", execution) ||
            !require_property(angle, Property::Real, "polar angle must be real", execution) ||
            !require_property(radius, Property::Nonnegative, "radius must be nonnegative", execution))
            return std::optional<Expression>{};
        auto real = take(multiply(radius, take(apply(Function::Cos, angle, context)), context));
        auto imag = take(multiply(radius, take(apply(Function::Sin, angle, context)), context));
        return std::optional<Expression>{take(complex(std::move(real), std::move(imag), context))};
    });
}

Outcome<std::optional<Expression>> hypot(Expression left, Expression right, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        detail::Execution execution(context);
        if (!require_property(left, Property::Real, "hypot requires real arguments", execution) ||
            !require_property(right, Property::Real, "hypot requires real arguments", execution))
            return std::optional<Expression>{};
        auto value = take(complex(std::move(left), std::move(right), context));
        return std::optional<Expression>{take(apply(Function::Abs, std::move(value), context))};
    });
}

Outcome<Expression> log(Expression value, Expression base, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        const auto *number = detail::number(base);
        const bool positive = number ? number->is_finite() && !number->is_negative() && !number->is_zero() :
            query(base, Property::Positive, execution) == Verdict::Proven &&
            query(base, Property::Finite, execution) == Verdict::Proven;
        const auto *input = detail::number(value);
        if (positive && (!input || input->is_finite()))
            return detail::make_call(Function::Log, {std::move(value), std::move(base)}, execution);
        auto numerator = take(apply(Function::Ln, std::move(value), context));
        auto denominator = take(apply(Function::Ln, std::move(base), context));
        return divide(std::move(numerator), std::move(denominator), context);
    });
}

Outcome<Expression> log2(Expression value, Context &context) {
    return guarded([&]() { return log(std::move(value), take(integer(2, context)), context); });
}

Outcome<Expression> approximate_step(Expression value, std::int64_t precision, Context &context) {
    return guarded([&]() {
        detail::Execution execution(context, true);
        return detail::unary(detail::Kind::Approximate, std::move(value), precision, execution);
    });
}

Outcome<std::optional<bool>> approximately_equal(
    Expression left, Expression right, Expression epsilon, Context &context) {
    return guarded([&]() -> Outcome<std::optional<bool>> {
        detail::Execution execution(context);
        if (!require_property(epsilon, Property::Real, "epsilon must be finite and real", execution,
                              ErrorCode::InvalidArgument) ||
            !require_property(epsilon, Property::Nonnegative, "epsilon must be nonnegative", execution,
                              ErrorCode::InvalidArgument) ||
            !require_property(left, Property::ExtendedReal, "comparison requires real arguments", execution) ||
            !require_property(right, Property::ExtendedReal, "comparison requires real arguments", execution))
            return std::optional<bool>{};
        const auto left_finite = query(left, Property::Finite, execution);
        const auto right_finite = query(right, Property::Finite, execution);
        Verdict result;
        if (left_finite == Verdict::Disproven || right_finite == Verdict::Disproven) {
            result = compare(RelationOp::Equal, left, right, execution);
        } else if (left_finite == Verdict::Proven && right_finite == Verdict::Proven) {
            auto difference = take(subtract(std::move(left), std::move(right), context));
            auto distance = take(apply(Function::Abs, std::move(difference), context));
            result = compare(RelationOp::LessEqual, distance, epsilon, execution);
        } else {
            return std::optional<bool>{};
        }
        if (result == Verdict::Undetermined) return std::optional<bool>{};
        return std::optional<bool>{result == Verdict::Proven};
    });
}

} // namespace lmcas::scalar
