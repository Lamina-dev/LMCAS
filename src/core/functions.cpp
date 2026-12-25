#include <lmcas/functions.hpp>
#include <lmcas/semantics.hpp>
#include "expression_internal.hpp"
#include "units/quantity_internal.hpp"
#include <algorithm>

namespace lmcas {
namespace detail {
struct SymbolicFunctionData {
    std::string name;
    std::size_t arity;
    std::uint64_t hash;
    SymbolDomain result_domain;
};
struct SymbolicFunctionAccess {
    static const SymbolicFunctionData *get(const SymbolicFunction &function) noexcept {
        return function.data_.get();
    }
    static SymbolicFunction make(std::shared_ptr<const SymbolicFunctionData> data) noexcept {
        return SymbolicFunction(std::move(data));
    }
};
}
namespace {
constexpr FunctionInfo functions[] = {
    {Function::Sin, "sin", 1}, {Function::Cos, "cos", 1},
    {Function::Exp, "exp", 1}, {Function::Ln, "ln", 1},
    {Function::Log10, "log10", 1}, {Function::Sqrt, "sqrt", 1},
    {Function::Abs, "abs", 1}, {Function::Asin, "asin", 1},
    {Function::Acos, "acos", 1}, {Function::Atan, "atan", 1},
    {Function::Tan, "tan", 1}, {Function::Cot, "cot", 1},
    {Function::Sec, "sec", 1}, {Function::Csc, "csc", 1},
    {Function::Sinh, "sinh", 1}, {Function::Cosh, "cosh", 1},
    {Function::Tanh, "tanh", 1}, {Function::Asinh, "asinh", 1},
    {Function::Acosh, "acosh", 1}, {Function::Atanh, "atanh", 1},
    {Function::Expm1, "expm1", 1}, {Function::Log1p, "log1p", 1},
    {Function::RealPart, "real_part", 1}, {Function::ImagPart, "imag_part", 1},
    {Function::Conjugate, "conjugate", 1}, {Function::Arg, "arg", 1},
    {Function::Erf, "erf", 1}, {Function::Erfc, "erfc", 1},
    {Function::Ei, "ei", 1}, {Function::Si, "si", 1},
    {Function::Ci, "ci", 1}, {Function::Li, "li", 1},
    {Function::Gamma, "gamma", 1}, {Function::LogGamma, "log_gamma", 1},
    {Function::Digamma, "digamma", 1}, {Function::Beta, "beta", 2},
    {Function::LambertW, "lambert_w", 1}, {Function::LambertWMinusOne, "lambert_w_minus_one", 1},
    {Function::Atan2, "atan2", 2},
    {Function::Max, "max", 1, std::nullopt}, {Function::Min, "min", 1, std::nullopt},
    {Function::Sign, "sign", 1}, {Function::Floor, "floor", 1},
    {Function::Ceil, "ceil", 1}, {Function::Round, "round", 1},
    {Function::Log, "log", 2}, {Function::Remainder, "remainder", 2},
    {Function::Zeta, "zeta", 1},
    {Function::EllipticE, "elliptic_e", 1}, {Function::EllipticK, "elliptic_k", 1},
    {Function::E1, "e1", 1},
    {Function::RootOf, "root_of", 2, std::nullopt},
    {Function::BesselJ, "bessel_j", 2}, {Function::Factorial, "factorial", 1},
    {Function::Binomial, "binomial", 2},
    {Function::Rising, "rising", 2}, {Function::Falling, "falling", 2},
    {Function::EllipticF, "elliptic_f", 2}, {Function::EllipticEIncomplete, "elliptic_e_inc", 2},
    {Function::EllipticPi, "elliptic_pi", 3}, {Function::JacobiP, "jacobi_p", 4},
};
}

const FunctionInfo *function_info(Function function) noexcept {
    const auto index = static_cast<std::size_t>(function);
    return index < sizeof(functions) / sizeof(functions[0]) ? &functions[index] : nullptr;
}

std::optional<Function> find_function(std::string_view name) noexcept {
    for (const auto &info : functions)
        if (info.name == name) return info.function;
    return std::nullopt;
}

std::string_view SymbolicFunction::name() const noexcept { return data_->name; }
std::size_t SymbolicFunction::arity() const noexcept { return data_->arity; }
SymbolDomain SymbolicFunction::result_domain() const noexcept { return data_->result_domain; }

bool same_structure(const SymbolicFunction &left, const SymbolicFunction &right) noexcept {
    const auto *a = detail::SymbolicFunctionAccess::get(left);
    const auto *b = detail::SymbolicFunctionAccess::get(right);
    return a == b || (a && b && a->hash == b->hash && a->arity == b->arity &&
        a->result_domain == b->result_domain && a->name == b->name);
}

std::uint64_t structural_hash(const SymbolicFunction &function) noexcept {
    const auto *data = detail::SymbolicFunctionAccess::get(function);
    return data ? data->hash : 0;
}

Outcome<SymbolicFunction> symbolic_function(std::string_view name, std::size_t arity, Context &context) {
    return detail::guarded([&]() -> Outcome<SymbolicFunction> {
        detail::Execution execution(context);
        return detail::make_symbolic_function(name, arity, execution);
    });
}

Outcome<SymbolicFunction> symbolic_function(std::string_view name, std::size_t arity,
    SymbolDomain result_domain, Context &context) {
    return detail::guarded([&]() -> Outcome<SymbolicFunction> {
        detail::Execution execution(context);
        return detail::make_symbolic_function(name, arity, execution, result_domain);
    });
}

namespace detail {
Outcome<SymbolicFunction> make_symbolic_function(std::string_view name, std::size_t arity,
                                                Execution &execution, SymbolDomain result_domain) {
    if (result_domain != SymbolDomain::Complex && result_domain != SymbolDomain::Value)
        return Failure{ErrorCode::InvalidArgument, "invalid symbolic function result domain"};
    auto checked = execution.input_bytes(name.size());
    if (!checked) return checked.error();
    checked = execution.step();
    if (!checked) return checked.error();
    checked = execution.step(name.size());
    if (!checked) return checked.error();
    checked = execution.nodes(1);
    if (!checked) return checked.error();
    std::uint64_t hash = UINT64_C(14695981039346656037);
    for (unsigned char byte : name) hash = (hash ^ byte) * UINT64_C(1099511628211);
    hash = (hash ^ arity) * UINT64_C(1099511628211);
    if (result_domain != SymbolDomain::Complex)
        hash = (hash ^ static_cast<std::uint64_t>(result_domain)) * UINT64_C(1099511628211);
    return SymbolicFunctionAccess::make(std::make_shared<const SymbolicFunctionData>(
        SymbolicFunctionData{std::string(name), arity, hash, result_domain}));
}

Outcome<void> check_function_arity(const CompoundMetadata &metadata, std::size_t count) noexcept {
    if (const auto *builtin = std::get_if<Function>(&metadata)) {
        const auto *info = function_info(*builtin);
        if (!info) return Failure{ErrorCode::InvalidArgument, "invalid registered function"};
        if (count >= info->minimum_arity && (!info->maximum_arity || count <= *info->maximum_arity))
            return {};
    } else {
        const auto *symbolic = std::get_if<SymbolicFunction>(&metadata);
        if (!symbolic || !*symbolic)
            return Failure{ErrorCode::InvalidArgument, "invalid symbolic function"};
        if (count == symbolic->arity()) return {};
    }
    return Failure{ErrorCode::InvalidArgument, "function argument count differs from its declared arity"};
}

std::uint64_t metadata_hash(const CompoundMetadata &metadata) noexcept {
    if (const auto *builtin = std::get_if<Function>(&metadata))
        return static_cast<std::uint64_t>(*builtin);
    if (const auto *symbolic = std::get_if<SymbolicFunction>(&metadata))
        return structural_hash(*symbolic) ^ UINT64_C(0x8000000000000000);
    if (const auto *root = std::get_if<AlgebraicRoot>(&metadata)) return root->hash();
    if (const auto *closure = std::get_if<IntervalClosure>(&metadata))
        return static_cast<std::uint64_t>(closure->lower_closed) * 2 + closure->upper_closed;
    if (const auto *domain = std::get_if<NumberDomain>(&metadata)) return static_cast<std::uint64_t>(*domain);
    if (const auto *op = std::get_if<RelationOp>(&metadata)) return static_cast<std::uint64_t>(*op);
    if (const auto *quantity = std::get_if<QuantityMetadata>(&metadata)) {
        std::uint64_t hash = structural_hash((*quantity)->unit.scale_to_base());
        const auto mix = [&](std::uint64_t value) { hash = (hash ^ value) * UINT64_C(1099511628211); };
        for (const auto &power : (*quantity)->unit.dimension().powers()) {
            mix(power.name.size());
            for (unsigned char byte : power.name) mix(byte);
            mix(structural_hash(power.exponent));
        }
        mix((*quantity)->display_unit.size());
        for (unsigned char byte : (*quantity)->display_unit) mix(byte);
        return hash;
    }
    if (const auto *dimensions = std::get_if<TensorDimensions>(&metadata)) {
        std::uint64_t hash = 0;
        for (auto dimension : **dimensions) hash = (hash ^ dimension) * UINT64_C(1099511628211);
        return hash;
    }
    if (const auto *binding = std::get_if<LimitVariable>(&metadata))
        return structural_hash(binding->variable) ^ (static_cast<std::uint64_t>(binding->domain) << 62) ^
            (static_cast<std::uint64_t>(binding->direction) << 60);
    if (const auto *binding = std::get_if<TransformVariable>(&metadata))
        return structural_hash(binding->variable) ^ (static_cast<std::uint64_t>(binding->type) << 56);
    if (const auto *binding = std::get_if<QuantifiedVariable>(&metadata))
        return structural_hash(binding->variable) ^ (static_cast<std::uint64_t>(binding->type) << 56);
    return structural_hash(*binding_variable(metadata)) ^
        (static_cast<std::uint64_t>(binding_domain(metadata)) << 62);
}

bool same_metadata(const CompoundMetadata &left, const CompoundMetadata &right) noexcept {
    if (left.index() != right.index()) return false;
    if (const auto *builtin = std::get_if<Function>(&left)) return *builtin == std::get<Function>(right);
    if (const auto *symbolic = std::get_if<SymbolicFunction>(&left))
        return same_structure(*symbolic, std::get<SymbolicFunction>(right));
    if (const auto *root = std::get_if<AlgebraicRoot>(&left)) return root->same(std::get<AlgebraicRoot>(right));
    if (const auto *closure = std::get_if<IntervalClosure>(&left))
        return *closure == std::get<IntervalClosure>(right);
    if (const auto *domain = std::get_if<NumberDomain>(&left)) return *domain == std::get<NumberDomain>(right);
    if (const auto *op = std::get_if<RelationOp>(&left)) return *op == std::get<RelationOp>(right);
    if (const auto *quantity = std::get_if<QuantityMetadata>(&left)) {
        const auto &other = std::get<QuantityMetadata>(right);
        return quantity->get() == other.get() ||
            ((*quantity)->display_unit == other->display_unit &&
             units::same_structure((*quantity)->unit.dimension(), other->unit.dimension()) &&
             same_structure((*quantity)->unit.scale_to_base(), other->unit.scale_to_base()));
    }
    if (const auto *dimensions = std::get_if<TensorDimensions>(&left))
        return **dimensions == *std::get<TensorDimensions>(right);
    if (const auto *binding = std::get_if<LimitVariable>(&left)) {
        const auto &other = std::get<LimitVariable>(right);
        return binding->domain == other.domain && binding->direction == other.direction &&
            same_structure(binding->variable, other.variable);
    }
    if (const auto *binding = std::get_if<TransformVariable>(&left))
        if (binding->type != std::get<TransformVariable>(right).type) return false;
    if (const auto *binding = std::get_if<QuantifiedVariable>(&left))
        if (binding->type != std::get<QuantifiedVariable>(right).type) return false;
    return same_structure(*binding_variable(left), *binding_variable(right));
}

Outcome<bool> same_metadata(const CompoundMetadata &left, const CompoundMetadata &right,
                            Execution &execution) noexcept {
    if (left.index() != right.index()) return false;
    if (const auto *builtin = std::get_if<Function>(&left)) return *builtin == std::get<Function>(right);
    if (const auto *root = std::get_if<AlgebraicRoot>(&left))
        return root->same(std::get<AlgebraicRoot>(right), execution);
    if (const auto *closure = std::get_if<IntervalClosure>(&left))
        return *closure == std::get<IntervalClosure>(right);
    if (const auto *domain = std::get_if<NumberDomain>(&left)) return *domain == std::get<NumberDomain>(right);
    if (const auto *op = std::get_if<RelationOp>(&left)) return *op == std::get<RelationOp>(right);
    if (const auto *quantity = std::get_if<QuantityMetadata>(&left)) {
        const auto &other = std::get<QuantityMetadata>(right);
        if (quantity->get() == other.get()) return true;
        auto checked = execution.step(std::min((*quantity)->display_unit.size(), other->display_unit.size()));
        if (!checked) return checked.error();
        if ((*quantity)->display_unit != other->display_unit) return false;
        auto dimension = units::compare((*quantity)->unit.dimension(), other->unit.dimension(), execution.context());
        if (!dimension) return dimension.error();
        if (dimension.value() != 0) return false;
        return structural_equal((*quantity)->unit.scale_to_base(), other->unit.scale_to_base(), execution);
    }
    if (const auto *dimensions = std::get_if<TensorDimensions>(&left)) {
        const auto &other = std::get<TensorDimensions>(right);
        if (*dimensions == other) return true;
        auto checked = execution.step(std::min((*dimensions)->size(), other->size()));
        if (!checked) return checked.error();
        return **dimensions == *other;
    }
    if (const auto *binding = std::get_if<LimitVariable>(&left)) {
        const auto &other = std::get<LimitVariable>(right);
        if (binding->domain != other.domain || binding->direction != other.direction) return false;
        return structural_equal(binding->variable, other.variable, execution);
    }
    if (const auto *binding = std::get_if<TransformVariable>(&left))
        if (binding->type != std::get<TransformVariable>(right).type) return false;
    if (const auto *binding = std::get_if<QuantifiedVariable>(&left))
        if (binding->type != std::get<QuantifiedVariable>(right).type) return false;
    if (const auto *variable = binding_variable(left))
        return structural_equal(*variable, *binding_variable(right), execution);
    const auto *a = SymbolicFunctionAccess::get(std::get<SymbolicFunction>(left));
    const auto *b = SymbolicFunctionAccess::get(std::get<SymbolicFunction>(right));
    if (a == b) return true;
    if (!a || !b || a->hash != b->hash || a->arity != b->arity ||
        a->result_domain != b->result_domain || a->name.size() != b->name.size())
        return false;
    auto checked = execution.step(a->name.size());
    if (!checked) return checked.error();
    return a->name == b->name;
}

Outcome<Expression> checked_compound(Kind kind, Children children,
                                     std::size_t rows, std::size_t cols,
                                     std::int64_t precision, Execution &execution, CompoundMetadata metadata) {
    auto value = make_compound(kind, std::move(children), rows, cols, precision, execution, std::move(metadata));
    if (!value) return value.error();
    auto defined = semantics::query(value.value(), semantics::Property::Defined, execution.context());
    if (!defined) return defined.error();
    if (defined.value().verdict() == semantics::Verdict::Disproven)
        return Failure{ErrorCode::Domain, "expression is undefined under the current assumptions"};
    return value;
}


Outcome<Expression> make_call(CompoundMetadata metadata, Children arguments, Execution &execution) {
    auto arity = check_function_arity(metadata, arguments.size());
    if (!arity) return arity.error();
    if (const auto *builtin = std::get_if<Function>(&metadata)) {
        if (*builtin == Function::Remainder)
            return lmcas::remainder(arguments[0], arguments[1], execution.context());
        std::int64_t precision = 0;
        for (const auto &argument : arguments) {
            auto checked = measure(argument, execution);
            if (!checked) return checked.error();
            if (const auto *info = argument.quantity()) {
                if (info->unit.dimension().is_dimensionless()) {
                    auto values = map_children(arguments, [&](Expression child) -> Outcome<Expression> {
                        const auto *unit = child.quantity();
                        if (!unit) return child;
                        if (!unit->unit.dimension().is_dimensionless())
                            return Failure{ErrorCode::Domain, "function requires dimensionless arguments"};
                        return units::strip_base(child, execution.context());
                    });
                    if (!values) return values.error();
                    return make_call(metadata, std::move(values).value(), execution);
                } else if (*builtin == Function::Sqrt) {
                    auto exponent = make_number(Number::exact("0.5", execution), execution);
                    if (!exponent) return exponent.error();
                    return quantity_binary(Kind::Power, argument, exponent.value(), execution.context());
                } else if (*builtin == Function::Abs) {
                    const auto &data = *compound(*ExpressionAccess::get(argument));
                    auto value = make_call(metadata, {data.children[0]}, execution);
                    if (!value) return value.error();
                    return checked_compound(Kind::Quantity, {std::move(value).value()},
                        0, 0, 0, execution, data.metadata);
                } else {
                    return Failure{ErrorCode::Domain, "function requires dimensionless arguments"};
                }
            }
            const auto shape = argument.shape();
            if (shape && shape->kind != ShapeKind::Scalar)
                return Failure{ErrorCode::InvalidArgument, "registered function requires scalar arguments"};
            precision = std::max(precision, argument.precision());
        }
        // Stored integer counts give exact combinatorial values, regardless of their precision.
        if (*builtin == Function::Factorial || *builtin == Function::Binomial) precision = 0;
        if (*builtin == Function::Rising || *builtin == Function::Falling)
            precision = arguments[0].precision();
        const bool unary_function = arguments.size() == 1 && *builtin != Function::Max && *builtin != Function::Min;
        if (unary_function) {
            auto circular = circular_image(*builtin, arguments[0], execution);
            if (!circular) return circular.error();
            if (circular.value().pole) return Failure{ErrorCode::Domain, "circular function has a pole"};
            if (circular.value().value) return std::move(*circular.value().value);
            if (const auto *input = number(arguments[0])) {
                if (!input->is_finite()) {
                    if (infinite_function_value(*builtin, input->is_negative()) == InfiniteFunctionValue::HalfPi &&
                        precision == 0)
                        return checked_compound(Kind::Call, std::move(arguments), 0, 0, 0, execution, metadata);
                    return make_number(input->evaluate_infinite(*builtin, precision, execution), execution);
                }
                if (!precision && *builtin == Function::RealPart) return arguments[0];
                if (precision) return evaluate_call(*builtin, arguments, precision, execution);
            }
            if (arguments[0].kind() == Kind::Complex) {
                if (precision) {
                    auto parts = numeric_parts(arguments[0], execution);
                    if (!parts) return parts.error();
                    if (parts.value().real && parts.value().imaginary)
                        return evaluate_call(*builtin, arguments, precision, execution);
                } else {
                    const auto &parts = compound(*ExpressionAccess::get(arguments[0]))->children;
                    if (number(parts[0]) && number(parts[1])) {
                        if (*builtin == Function::RealPart) return parts[0];
                        if (*builtin == Function::ImagPart) return parts[1];
                        if (*builtin == Function::Abs || *builtin == Function::Sqrt) {
                            auto call = checked_compound(Kind::Call, std::move(arguments), 0, 0, 0, execution, metadata);
                            if (!call) return call.error();
                            auto result = semantics::simplify(call.value(), execution.context());
                            if (!result) return result.error();
                            // Keep a single call for numerical evaluation unless both
                            // components reduce exactly, without assumptions.
                            auto reduced = numeric_parts(result.value().expression(), execution);
                            if (!reduced) return reduced.error();
                            if (reduced.value().real && result.value().conditions().empty())
                                return result.value().expression();
                            return call;
                        }
                    }
                }
            }
        } else if (precision && *builtin != Function::Rising && *builtin != Function::Falling) {
            return evaluate_call(*builtin, arguments, precision, execution);
        }
        auto image = special_function_image(*builtin, arguments, execution);
        if (!image) return image.error();
        if (image.value()) return std::move(*image.value());
    }
    return checked_compound(Kind::Call, std::move(arguments), 0, 0, 0, execution, std::move(metadata));
}
} // namespace detail

Outcome<Expression> apply(Function function, std::vector<Expression> arguments, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        return detail::make_call(function, std::move(arguments), execution);
    });
}

Outcome<Expression> apply(Function function, Expression argument, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        return detail::make_call(function, {std::move(argument)}, execution);
    });
}

Outcome<Expression> apply(const SymbolicFunction &function, std::vector<Expression> arguments, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        return detail::make_call(function, std::move(arguments), execution);
    });
}
} // namespace lmcas
