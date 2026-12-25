#include "expression_internal.hpp"
#include "profile.hpp"
#include <lmcas/calculus.hpp>
#include "units/quantity_internal.hpp"
#include "semantics/scope.hpp"
#include "numeric/rounding_internal.hpp"

#include <unordered_map>
#include <unordered_set>

namespace lmcas::detail {
namespace {
std::uint64_t mix(std::uint64_t seed, std::uint64_t value) noexcept {
    return seed ^ (value + UINT64_C(0x9e3779b97f4a7c15) + (seed << 6) + (seed >> 2));
}
Outcome<void> leaf(Execution &execution) {
    auto result = execution.step();
    if (!result) return result.error();
    if (execution.limits().max_depth == 0)
        return Failure{ErrorCode::ResourceLimit, "expression depth budget exhausted"};
    return execution.nodes(1);
}
Outcome<std::optional<Shape>> shape_of(Kind kind, const Children &children,
                        std::size_t rows, std::size_t cols, const CompoundMetadata &metadata, Execution &execution) {
    const auto compatible = [](const Expression &value, ShapeKind expected) {
        const auto &shape = ExpressionAccess::get(value)->shape;
        return !shape || shape->kind == expected;
    };
    const auto scalar = [&](const Expression &value) { return compatible(value, ShapeKind::Scalar); };
    const auto numeric = [](const Expression &value) {
        const auto &node = *ExpressionAccess::get(value);
        return !node.shape || node.shape->kind == ShapeKind::Scalar ||
            ((node.shape->kind == ShapeKind::Vector || node.shape->kind == ShapeKind::Matrix || node.shape->kind == ShapeKind::Tensor) &&
             node.numeric_elements);
    };
    const auto scalar_result = [&]() -> std::optional<Shape> {
        for (const auto &child : children)
            if (!ExpressionAccess::get(child)->shape) return std::nullopt;
        return Shape{};
    };
    if (kind == Kind::Piecewise) {
        if (children.size() < 2)
            return Failure{ErrorCode::InvalidArgument, "piecewise requires at least one branch"};
        auto shape = children[0].shape();
        for (std::size_t i = 2; i < children.size(); i += 2)
            if (!(children[i].shape() == shape)) shape.reset();
        return shape;
    }
    if (kind == Kind::Quantity) {
        const auto *info = std::get_if<QuantityMetadata>(&metadata);
        if (!info || !*info || children.size() != 1 || children[0].quantity())
            return Failure{ErrorCode::InvalidArgument, "quantity requires one unannotated coefficient and resolved metadata"};
        return children[0].shape();
    }
    if (kind == Kind::Relation) {
        const auto *op = std::get_if<RelationOp>(&metadata);
        if (!op || *op < RelationOp::Equal || *op > RelationOp::GreaterEqual || children.size() != 2)
            return Failure{ErrorCode::InvalidArgument, "relation requires an operator and two operands"};
        if (*op != RelationOp::Equal && *op != RelationOp::NotEqual &&
            (!scalar(children[0]) || !scalar(children[1])))
            return Failure{ErrorCode::InvalidArgument, "ordering requires scalar operands"};
        return std::optional<Shape>{{ShapeKind::Proposition, 0, 0}};
    }
    if (kind == Kind::LogicalAnd || kind == Kind::LogicalOr || kind == Kind::LogicalNot ||
        kind == Kind::LogicalImplies) {
        if (children.size() != (kind == Kind::LogicalNot ? 1U : 2U))
            return Failure{ErrorCode::InvalidArgument, "invalid logical operation arity"};
        for (const auto &child : children)
            if (!compatible(child, ShapeKind::Proposition))
                return Failure{ErrorCode::InvalidArgument, "logical operands must be propositions"};
        return std::optional<Shape>{{ShapeKind::Proposition, 0, 0}};
    }
    if (kind == Kind::Membership) {
        if (children.size() != 2 || !compatible(children[1], ShapeKind::Set))
            return Failure{ErrorCode::InvalidArgument, "membership requires an element and a set"};
        return std::optional<Shape>{{ShapeKind::Proposition, 0, 0}};
    }
    if (kind == Kind::Quantifier || kind == Kind::SetBuilder) {
        if (children.size() != 2 || !compatible(children[1], ShapeKind::Set))
            return Failure{ErrorCode::InvalidArgument, "set binding requires a predicate and a set domain"};
        if (!compatible(children[0], ShapeKind::Proposition) &&
            !(children[0].shape()->kind == ShapeKind::Scalar && !number(children[0]))) {
            auto constant = boolean_value(children[0], execution);
            if (!constant) return constant.error();
            if (!constant.value())
                return Failure{ErrorCode::InvalidArgument, "set binding predicate must be a proposition or boolean expression"};
        }
        if (kind == Kind::Quantifier) {
            const auto *binding = std::get_if<QuantifiedVariable>(&metadata);
            if (!binding || binding->type < QuantifierType::ForAll || binding->type > QuantifierType::Exists)
                return Failure{ErrorCode::InvalidArgument, "invalid quantifier type"};
        } else if (!std::holds_alternative<SetVariable>(metadata))
            return Failure{ErrorCode::InvalidArgument, "invalid set builder metadata"};
        return std::optional<Shape>{{kind == Kind::Quantifier ? ShapeKind::Proposition : ShapeKind::Set, 0, 0}};
    }
    if (kind == Kind::Transform) {
        const auto *binding = std::get_if<TransformVariable>(&metadata);
        if (!binding || binding->type < TransformType::Laplace || binding->type > TransformType::ZTransform)
            return Failure{ErrorCode::InvalidArgument, "invalid transform type"};
        if (children.size() != 2)
            return Failure{ErrorCode::InvalidArgument, "transform requires a body and target"};
        return children[0].shape();
    }
    if (kind == Kind::AlgebraicRoot) {
        if (!children.empty() || !std::holds_alternative<AlgebraicRoot>(metadata))
            return Failure{ErrorCode::InvalidArgument, "algebraic root requires its controlled identity"};
        return std::optional<Shape>{Shape{}};
    }
    if (kind == Kind::Limit) {
        const auto *binding = std::get_if<LimitVariable>(&metadata);
        if (!binding || (binding->domain != BindingDomain::Real && binding->domain != BindingDomain::Complex) ||
            binding->direction < LimitDirection::Both || binding->direction > LimitDirection::FromAbove)
            return Failure{ErrorCode::InvalidArgument, "invalid limit domain or direction"};
        if (children.size() != 2 || !scalar(children[0]) || !scalar(children[1]))
            return Failure{ErrorCode::InvalidArgument, "limit requires a scalar body and approach point"};
        return scalar_result();
    }
    if (kind == Kind::Primitive) {
        if (children.size() != 2 || !scalar(children[0]) || !scalar(children[1]))
            return Failure{ErrorCode::InvalidArgument, "primitive requires a scalar body and evaluation point"};
        return scalar_result();
    }
    if (kind == Kind::Derivative) {
        if (children.size() != 2 || !scalar(children[1]) || !numeric(children[0]))
            return Failure{ErrorCode::InvalidArgument, "derivative requires a numeric body and a scalar evaluation point"};
        return children[1].shape() ? children[0].shape() : std::optional<Shape>{};
    }
    if (kind == Kind::Integral || kind == Kind::Summation || kind == Kind::Product) {
        if (children.size() != 3)
            return Failure{ErrorCode::InvalidArgument, "range binding requires a body and two bounds"};
        for (const auto &child : children)
            if (!scalar(child)) return Failure{ErrorCode::InvalidArgument, "range binding arguments must be scalar"};
        return scalar_result();
    }
    if (kind == Kind::Call) {
        auto arity = check_function_arity(metadata, children.size());
        if (!arity) return arity.error();
        if (const auto *function = std::get_if<Function>(&metadata); function && *function == Function::RootOf) {
            auto index = root_index(children, execution);
            if (!index) return index.error();
        }
        if (const auto *function = std::get_if<SymbolicFunction>(&metadata);
            function && function->result_domain() == SymbolDomain::Value)
            return std::optional<Shape>{};
        for (const auto &child : children)
            if (!scalar(child) && !(std::holds_alternative<SymbolicFunction>(metadata) &&
                                   compatible(child, ShapeKind::Proposition)))
                return Failure{ErrorCode::InvalidArgument, "function argument has an incompatible mathematical shape"};
        return scalar_result();
    }
    if (kind == Kind::FiniteSet) return std::optional<Shape>{{ShapeKind::Set, 0, 0}};
    if (kind == Kind::NumberDomain) {
        const auto *domain = std::get_if<NumberDomain>(&metadata);
        if (!children.empty() || !domain || *domain < NumberDomain::Integers || *domain > NumberDomain::NumericExpressions)
            return Failure{ErrorCode::InvalidArgument, "number domain requires a valid domain identity"};
        return std::optional<Shape>{{ShapeKind::Set, 0, 0}};
    }
    if (kind == Kind::Interval) {
        const auto *closure = std::get_if<IntervalClosure>(&metadata);
        if (!closure || children.size() != 2 || !scalar(children[0]) || !scalar(children[1]))
            return Failure{ErrorCode::InvalidArgument, "interval requires two scalar endpoints and openness"};
        for (std::size_t i = 0; i < 2; ++i)
            if (const auto *endpoint = number(children[i]); endpoint && !endpoint->is_finite() &&
                (i == 0 ? closure->lower_closed : closure->upper_closed))
                return Failure{ErrorCode::InvalidArgument, "infinite interval endpoints must be open"};
        return std::optional<Shape>{{ShapeKind::Set, 0, 0}};
    }
    if (kind == Kind::IntervalUnion) {
        for (const auto &child : children)
            if (child.kind() != Kind::Interval)
                return Failure{ErrorCode::InvalidArgument, "interval union requires interval children"};
        return std::optional<Shape>{{ShapeKind::Set, 0, 0}};
    }
    if (kind == Kind::Tensor) {
        const auto *dimensions = std::get_if<TensorDimensions>(&metadata);
        if (!dimensions || !*dimensions)
            return Failure{ErrorCode::InvalidArgument, "missing tensor dimensions"};
        auto count = tensor_size(**dimensions);
        if (!count) return count.error();
        if (count.value() != children.size())
            return Failure{ErrorCode::InvalidArgument, "tensor dimensions do not match elements"};
        for (const auto &child : children)
            if (!scalar(child)) return Failure{ErrorCode::InvalidArgument, "tensor elements must be scalar"};
        return std::optional<Shape>{{ShapeKind::Tensor, 0, 0, *dimensions}};
    }
    if (kind == Kind::Vector || kind == Kind::Matrix) {
        for (const auto &child : children)
            if (!scalar(child) && !compatible(child, ShapeKind::Proposition))
                return Failure{ErrorCode::InvalidArgument, "aggregate elements must be scalar mathematical values"};
        if (kind == Kind::Vector) return std::optional<Shape>{{ShapeKind::Vector, children.size(), 1}};
        if ((cols && rows > std::numeric_limits<std::size_t>::max() / cols) || rows * cols != children.size())
            return Failure{ErrorCode::InvalidArgument, "matrix dimensions do not match elements"};
        return std::optional<Shape>{{ShapeKind::Matrix, rows, cols}};
    }
    if (kind == Kind::NaryAdd || kind == Kind::NaryMultiply) {
        if (children.empty()) return Failure{ErrorCode::InvalidArgument, "n-ary arithmetic requires operands"};
        auto result = children[0].shape();
        for (std::size_t i = 0; i < children.size(); ++i) {
            if (!numeric(children[i]))
                return Failure{ErrorCode::InvalidArgument, "arithmetic requires numeric expression shapes"};
            if (!i) continue;
            const auto next = children[i].shape();
            if (!result || !next) { result.reset(); continue; }
            if (kind == Kind::NaryAdd) {
                if (*result == *next) continue;
            } else {
                if (result->kind == ShapeKind::Scalar) { result = next; continue; }
                if (next->kind == ShapeKind::Scalar) continue;
                if (result->kind == ShapeKind::Matrix && next->kind == ShapeKind::Matrix && result->cols == next->rows) {
                    result = Shape{ShapeKind::Matrix, result->rows, next->cols};
                    continue;
                }
                if (result->kind == ShapeKind::Matrix && next->kind == ShapeKind::Vector && result->cols == next->rows) {
                    result = Shape{ShapeKind::Vector, result->rows, 1};
                    continue;
                }
            }
            return Failure{ErrorCode::InvalidArgument, "incompatible expression shapes"};
        }
        return result;
    }
    const auto arity = kind == Kind::Negate || kind == Kind::Approximate || kind == Kind::RoundResult ? 1U : 2U;
    if (children.size() != arity) return Failure{ErrorCode::InvalidArgument, "invalid operation arity"};
    const auto left = children[0].shape();
    if (arity == 1) {
        if (numeric(children[0]) ||
            (left && left->kind == ShapeKind::Set && (kind == Kind::Approximate || kind == Kind::RoundResult))) return left;
        return Failure{ErrorCode::InvalidArgument, "arithmetic requires numeric expression shapes"};
    }
    const auto right = children[1].shape();
    if (!numeric(children[0]) || !numeric(children[1]))
        return Failure{ErrorCode::InvalidArgument, "arithmetic requires numeric expression shapes"};
    if ((kind == Kind::Complex || kind == Kind::Power) && (!scalar(children[0]) || !scalar(children[1])))
        return Failure{ErrorCode::InvalidArgument, "incompatible expression shapes"};
    if (kind == Kind::Divide && !scalar(children[1]))
        return Failure{ErrorCode::InvalidArgument, "incompatible expression shapes"};
    if (!left || !right) return std::optional<Shape>{};
    switch (kind) {
    case Kind::Complex:
    case Kind::Power:
        return std::optional<Shape>{Shape{}};
    case Kind::Add:
    case Kind::Subtract:
        if (left == right) return left;
        break;
    case Kind::Multiply:
        if (scalar(children[0])) return right;
        if (scalar(children[1])) return left;
        if (left->kind == ShapeKind::Matrix && right->kind == ShapeKind::Matrix && left->cols == right->rows)
            return std::optional<Shape>{{ShapeKind::Matrix, left->rows, right->cols}};
        if (left->kind == ShapeKind::Matrix && right->kind == ShapeKind::Vector && left->cols == right->rows)
            return std::optional<Shape>{{ShapeKind::Vector, left->rows, 1}};
        break;
    case Kind::Divide:
        return left;
    default: break;
    }
    return Failure{ErrorCode::InvalidArgument, "incompatible expression shapes"};
}
}

bool identifier(std::string_view name) noexcept {
    const auto first = [](char ch) { return (ch >= 'a' && ch <= 'z') || (ch >= 'A' && ch <= 'Z') || ch == '_'; };
    if (name.empty() || !first(name.front())) return false;
    for (char ch : name)
        if (!first(ch) && !(ch >= '0' && ch <= '9')) return false;
    return true;
}

Outcome<void> measure(const Expression &value, Execution &execution) {
    const auto *node = ExpressionAccess::get(value);
    if (!node) return Failure{ErrorCode::InvalidArgument, "moved-from expression"};
    if (node->depth > execution.limits().max_depth)
        return Failure{ErrorCode::ResourceLimit, "expression depth budget exhausted"};
    if (const auto *info = value.quantity()) {
        auto checked = validate_quantity_info(*info, execution);
        if (!checked) return checked.error();
    }
    return execution.nodes(node->occurrences);
}

const Expression *binding_variable(const CompoundMetadata &metadata) noexcept {
    if (const auto *binding = std::get_if<BoundVariable>(&metadata)) return &binding->variable;
    if (const auto *binding = std::get_if<LimitVariable>(&metadata)) return &binding->variable;
    if (const auto *binding = std::get_if<IntegerBoundVariable>(&metadata)) return &binding->variable;
    if (const auto *binding = std::get_if<TransformVariable>(&metadata)) return &binding->variable;
    if (const auto *binding = std::get_if<QuantifiedVariable>(&metadata)) return &binding->variable;
    if (const auto *binding = std::get_if<SetVariable>(&metadata)) return &binding->variable;
    const auto *binding = std::get_if<ComplexBoundVariable>(&metadata);
    return binding ? &binding->variable : nullptr;
}

BindingDomain binding_domain(const CompoundMetadata &metadata) noexcept {
    if (const auto *binding = std::get_if<LimitVariable>(&metadata)) return binding->domain;
    if (std::holds_alternative<IntegerBoundVariable>(metadata)) return BindingDomain::Integer;
    if (std::holds_alternative<QuantifiedVariable>(metadata) || std::holds_alternative<SetVariable>(metadata))
        return BindingDomain::Value;
    if (const auto *binding = std::get_if<TransformVariable>(&metadata))
        return binding->type == TransformType::ZTransform ? BindingDomain::Integer :
            binding->type == TransformType::InverseLaplace ? BindingDomain::Complex : BindingDomain::Real;
    return std::holds_alternative<ComplexBoundVariable>(metadata) ? BindingDomain::Complex : BindingDomain::Real;
}

const Expression *binding_variable(const Expression &value) noexcept {
    const auto *node = ExpressionAccess::get(value);
    if (!node || !is_binding(node->kind))
        return nullptr;
    return binding_variable(compound(*node)->metadata);
}

Outcome<bool> occurs_free(const Expression &value, const Expression &variable, Execution &execution) {
    if (!variable || variable.kind() != Kind::Symbol)
        return Failure{ErrorCode::InvalidArgument, "free occurrence query requires a symbol"};
    auto checked = measure(value, execution);
    if (!checked) return checked.error();
    std::unordered_set<const Node *> visited;
    const auto visit = [&](auto &&self, const Expression &current) -> Outcome<bool> {
        Recursion recursion(execution);
        if (!recursion) return recursion.error();
        auto step = execution.step();
        if (!step) return step.error();
        if (current.kind() == Kind::Symbol)
            return structural_equal(current, variable, execution);
        const auto *node = ExpressionAccess::get(current);
        if (!node->has_symbol) return false;
        if (ExpressionAccess::shared(current) && !visited.insert(node).second) return false;
        const auto *data = compound(*node);
        bool shadows = false;
        if (const auto *declaration = binding_variable(current)) {
            auto same = structural_equal(*declaration, variable, execution);
            if (!same) return same.error();
            shadows = same.value();
        }
        const auto scope = current.binding_scope();
        for (std::size_t i = 0; i < data->children.size(); ++i) {
            if (shadows && scope && i == scope->body_child) continue;
            auto found = self(self, data->children[i]);
            if (!found || found.value()) return found;
        }
        return false;
    };
    return guarded([&] { return visit(visit, value); });
}

Outcome<Expression> make_number(Outcome<Number> value, Execution &execution) {
    if (!value) return value.error();
    auto checked = leaf(execution);
    if (!checked) return checked.error();
    const auto hash = mix(static_cast<std::uint64_t>(Kind::Number), value.value().hash());
    LMCAS_PROFILE_COUNT(Expression);
    return ExpressionAccess::make(std::make_shared<const Node>(std::move(value).value(), hash));
}

Outcome<NumericParts> numeric_parts(const Expression &value, Execution &execution) {
    if (const auto *num = number(value)) return NumericParts{num, nullptr};
    const auto *node = ExpressionAccess::get(value);
    if (!node) return Failure{ErrorCode::InvalidArgument, "moved-from expression"};
    if (node->kind != Kind::Complex) return NumericParts{};
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    const auto &children = compound(*node)->children;
    auto real = numeric_parts(children[0], execution);
    if (!real) return real.error();
    auto imaginary = numeric_parts(children[1], execution);
    if (!imaginary) return imaginary.error();
    if (!real.value().real || !imaginary.value().real ||
        (real.value().imaginary && !real.value().imaginary->is_zero()) ||
        (imaginary.value().imaginary && !imaginary.value().imaginary->is_zero()))
        return NumericParts{};
    if (!real.value().real->is_finite() || !imaginary.value().real->is_finite())
        return Failure{ErrorCode::Domain, "complex components must be finite real values"};
    return NumericParts{real.value().real, imaginary.value().real};
}

Outcome<const Expression *> numeric_real(const Expression &value, Execution &execution) {
    auto checked = execution.step();
    if (!checked) return checked.error();
    if (number(value)) return &value;
    if (const auto *root = algebraic(value))
        return root->properties().real ? &value : static_cast<const Expression *>(nullptr);
    if (value.kind() != Kind::Complex) return static_cast<const Expression *>(nullptr);
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    const auto &children = compound(*ExpressionAccess::get(value))->children;
    auto imaginary = numeric_real(children[1], execution);
    if (!imaginary) return imaginary.error();
    if (!imaginary.value()) return static_cast<const Expression *>(nullptr);
    if (const auto *component = number(*imaginary.value())) {
        if (!component->is_finite()) return Failure{ErrorCode::Domain, "complex components must be finite real values"};
        if (!component->is_zero()) return static_cast<const Expression *>(nullptr);
    } else if (algebraic(*imaginary.value())->properties().sign)
        return static_cast<const Expression *>(nullptr);
    auto real = numeric_real(children[0], execution);
    if (!real) return real.error();
    if (real.value()) {
        const auto *component = number(*real.value());
        if (component && !component->is_finite())
            return Failure{ErrorCode::Domain, "complex components must be finite real values"};
    }
    return real;
}

NumberNumericAccess::Real NumberNumericAccess::lower(
    Expression value, std::int64_t precision, Execution &execution, const char *domain_message) {
    const auto take = [](auto result) {
        if (!result) throw result.error();
        return std::move(result).value();
    };
    auto measured = measure(value, execution);
    if (!measured) throw measured.error();
    if (!number(value)) value = take(round_result(std::move(value), precision, execution));
    const auto *scalar = take(numeric_real(value, execution));
    if (!scalar || !number(*scalar) || !number(*scalar)->is_finite())
        throw Failure{ErrorCode::Domain, domain_message};
    return lower(*number(*scalar), precision, execution);
}

Outcome<std::optional<bool>> numeric_identity(const Expression &left, const Expression &right,
                                             Execution &execution) {
    if (const auto *root = algebraic(left)) {
        if (right.kind() != Kind::Number && right.kind() != Kind::Complex && !algebraic(right))
            return std::optional<bool>{};
        return root->equal(right, execution);
    }
    if (algebraic(right)) return numeric_identity(right, left, execution);
    if ((ExpressionAccess::get(left)->has_algebraic || ExpressionAccess::get(right)->has_algebraic) &&
        (left.kind() == Kind::Complex || right.kind() == Kind::Complex)) {
        Recursion recursion(execution);
        if (!recursion) return recursion.error();
        const auto *a = left.kind() == Kind::Complex ? &compound(*ExpressionAccess::get(left))->children : nullptr;
        const auto *b = right.kind() == Kind::Complex ? &compound(*ExpressionAccess::get(right))->children : nullptr;
        std::optional<Expression> zero;
        if (!a || !b) {
            auto created = make_number(Number::integer(0, execution), execution);
            if (!created) return created.error();
            zero.emplace(std::move(created).value());
        }
        auto real = numeric_identity(a ? (*a)[0] : left, b ? (*b)[0] : right, execution);
        if (!real || !real.value()) return real;
        auto imaginary = numeric_identity(a ? (*a)[1] : *zero, b ? (*b)[1] : *zero, execution);
        if (!imaginary || !imaginary.value()) return imaginary;
        return std::optional<bool>{*real.value() && *imaginary.value()};
    }
    auto a = numeric_parts(left, execution);
    if (!a) return a.error();
    auto b = numeric_parts(right, execution);
    if (!b) return b.error();
    if (!a.value().real || !b.value().real) return std::optional<bool>{};
    auto real = a.value().real->compare(*b.value().real, execution);
    if (!real) return real.error();
    if (real.value() != 0) return std::optional<bool>{false};
    const auto *ai = a.value().imaginary, *bi = b.value().imaginary;
    if (!ai) return std::optional<bool>{!bi || bi->is_zero()};
    if (!bi) return std::optional<bool>{ai->is_zero()};
    auto imaginary = ai->compare(*bi, execution);
    if (!imaginary) return imaginary.error();
    return std::optional<bool>{imaginary.value() == 0};
}

Outcome<Expression> make_complex(Outcome<std::array<Number, 2>> value, Execution &execution) {
    if (!value) return value.error();
    auto &parts = value.value();
    if (parts[1].is_zero() &&
        (!parts[0].is_finite() || (!parts[0].is_approximate() && !parts[1].is_approximate())))
        return make_number(std::move(parts[0]), execution);
    auto real = make_number(std::move(parts[0]), execution);
    if (!real) return real.error();
    auto imaginary = make_number(std::move(parts[1]), execution);
    if (!imaginary) return imaginary.error();
    return checked_compound(Kind::Complex,
        {std::move(real).value(), std::move(imaginary).value()}, 0, 0, 0, execution);
}

Outcome<std::optional<bool>> boolean_value(const Expression &value, Execution &execution) {
    const auto *constant = number(value);
    if (!constant || !constant->is_finite() || !constant->is_integer()) return std::optional<bool>{};
    if (constant->is_zero()) return std::optional<bool>{false};
    auto one = Number::integer(1, execution);
    if (!one) return one.error();
    auto comparison = constant->compare(one.value(), execution);
    if (!comparison) return comparison.error();
    return comparison.value() == 0 ? std::optional<bool>{true} : std::optional<bool>{};
}

Outcome<Expression> make_symbol(std::string_view name, Execution &execution, SymbolDomain domain) {
    if (domain != SymbolDomain::Complex && domain != SymbolDomain::Value)
        return Failure{ErrorCode::InvalidArgument, "invalid symbol domain"};
    auto checked = execution.input_bytes(name.size());
    if (!checked) return checked.error();
    checked = execution.step(name.size());
    if (!checked) return checked.error();
    checked = leaf(execution);
    if (!checked) return checked.error();
    std::uint64_t hash = static_cast<std::uint64_t>(Kind::Symbol);
    for (unsigned char ch : name) hash = mix(hash, ch);
    if (domain != SymbolDomain::Complex) hash = mix(hash, static_cast<std::uint64_t>(domain));
    LMCAS_PROFILE_COUNT(Expression);
    return ExpressionAccess::make(std::make_shared<const Node>(std::string(name), hash, domain));
}

Outcome<Expression> make_compound(Kind kind, Children children,
                                  std::size_t rows, std::size_t cols,
                                  std::int64_t precision, Execution &execution, CompoundMetadata metadata) {
    auto checked = execution.step();
    if (!checked) return checked.error();
    if (kind == Kind::Number || kind == Kind::Symbol)
        return Failure{ErrorCode::InvalidArgument, "invalid compound kind"};
    if (kind == Kind::Approximate || kind == Kind::RoundResult) {
        auto policy = execution.decimal_context(precision);
        if (!policy) return policy.error();
    } else if (precision != 0) return Failure{ErrorCode::InvalidArgument, "unexpected precision metadata"};
    if (kind == Kind::FiniteSet) {
        checked = children.normalize_set(execution);
        if (!checked) return checked.error();
    }
    std::size_t count = 1, depth = 1;
    const auto *function = std::get_if<Function>(&metadata);
    bool has_algebraic = kind == Kind::AlgebraicRoot ||
        (kind == Kind::Call && function && *function == Function::RootOf);
    bool numeric_elements = true;
    bool has_quantity = kind == Kind::Quantity;
    bool has_approximation = precision != 0;
    bool has_symbol = false, has_algebraic_factor = false;
    bool pending = is_binding(kind) || kind == Kind::Approximate || kind == Kind::RoundResult;
    bool finite = kind == Kind::Add || kind == Kind::Subtract || kind == Kind::Multiply ||
        kind == Kind::NaryAdd || kind == Kind::NaryMultiply ||
        kind == Kind::Negate || kind == Kind::AlgebraicRoot;
    if (kind == Kind::Complex && children.size() == 2)
        finite = number(children[0]) && number(children[1]);
    if (kind == Kind::Call && children.size() == 1) {
        if (const auto *function = std::get_if<Function>(&metadata)) {
            switch (*function) {
            case Function::Sign: has_algebraic_factor = true; break;
            case Function::Sin: case Function::Cos: case Function::Sinh: case Function::Cosh:
            case Function::Asin: case Function::Acos:
            case Function::Exp: case Function::Expm1: case Function::Sqrt: case Function::Abs:
            case Function::RealPart: case Function::ImagPart: case Function::Conjugate:
                finite = true;
                break;
            default: break;
            }
        }
    }
    if ((kind == Kind::Divide || kind == Kind::Power) && children.size() == 2) {
        const auto *right = number(children[1]);
        has_algebraic_factor = kind == Kind::Power && right && right->is_finite() && !right->is_integer();
        finite = right && right->is_finite() && !right->is_zero() &&
            (kind == Kind::Divide || !right->is_negative());
    }
    std::uint64_t hash = mix(static_cast<std::uint64_t>(kind), static_cast<std::uint64_t>(precision));
    if (is_binding(kind)) {
        const auto *variable = binding_variable(metadata);
        if (!variable || !*variable || variable->kind() != Kind::Symbol)
            return Failure{ErrorCode::InvalidArgument, "binding variable must be a symbol"};
        if (kind == Kind::Integral && binding_domain(metadata) != BindingDomain::Real)
            return Failure{ErrorCode::InvalidArgument, "integral variable must have a real domain"};
        if (kind != Kind::Transform && kind != Kind::Quantifier && kind != Kind::SetBuilder &&
            (kind == Kind::Summation || kind == Kind::Product) != (binding_domain(metadata) == BindingDomain::Integer))
            return Failure{ErrorCode::InvalidArgument, "integer binding domain does not match its operation"};
        if ((kind == Kind::Quantifier || kind == Kind::SetBuilder) &&
            variable->symbol_domain() != SymbolDomain::Value)
            return Failure{ErrorCode::InvalidArgument, "set binding requires a general-value variable"};
        if (kind != Kind::Quantifier && kind != Kind::SetBuilder && variable->symbol_domain() != SymbolDomain::Complex)
            return Failure{ErrorCode::InvalidArgument, "numeric binding requires a scalar symbol"};
        checked = measure(*variable, execution);
        if (!checked) return checked.error();
        count = 2;
        depth = 2;
    }
    if (kind == Kind::AlgebraicRoot) {
        const auto *root = std::get_if<AlgebraicRoot>(&metadata);
        if (!root) return Failure{ErrorCode::InvalidArgument, "missing algebraic root identity"};
        if (root->coefficients().size() == std::numeric_limits<std::size_t>::max())
            return Failure{ErrorCode::ResourceLimit, "algebraic root size overflow"};
        count += root->coefficients().size();
        depth = 2;
    }
    if (kind == Kind::Quantity) {
        const auto *info = std::get_if<QuantityMetadata>(&metadata);
        if (!info || !*info) return Failure{ErrorCode::InvalidArgument, "missing quantity metadata"};
        checked = validate_quantity_info(**info, execution);
        if (!checked) return checked.error();
        const auto powers = (*info)->unit.dimension().powers().size();
        if (powers > std::numeric_limits<std::size_t>::max() - count - 1)
            return Failure{ErrorCode::ResourceLimit, "quantity metadata size overflow"};
        count += powers + 1;
        depth = 2;
    }
    if (kind == Kind::Tensor) {
        const auto *dimensions = std::get_if<TensorDimensions>(&metadata);
        if (!dimensions || !*dimensions)
            return Failure{ErrorCode::InvalidArgument, "missing tensor dimensions"};
        checked = execution.terms((*dimensions)->size());
        if (!checked) return checked.error();
        checked = execution.step((*dimensions)->size());
        if (!checked) return checked.error();
        if ((*dimensions)->size() > std::numeric_limits<std::size_t>::max() - count)
            return Failure{ErrorCode::ResourceLimit, "tensor metadata size overflow"};
        count += (*dimensions)->size();
        depth = 2;
    }
    if (kind == Kind::Call || is_binding(kind) ||
        kind == Kind::AlgebraicRoot || kind == Kind::Interval || kind == Kind::NumberDomain ||
        kind == Kind::Relation || kind == Kind::Quantity)
        hash = mix(hash, metadata_hash(metadata));
    // Exact scalar zeros compare alike. In an explicit complex pair their
    // imaginary sign distinguishes the two banks of a cut.
    if (kind == Kind::Complex && children.size() == 2) {
        const auto *imaginary = number(children[1]);
        if (imaginary && imaginary->is_zero() && imaginary->is_negative()) hash = mix(hash, 1);
    }
    checked = execution.step(children.size());
    if (!checked) return checked.error();
    const auto arity = children.size();
    for (std::size_t i = 0; i < arity; ++i) {
        const auto &child = children[i];
        checked = measure(child, execution);
        if (!checked) return checked.error();
        const auto &node = *ExpressionAccess::get(child);
        has_algebraic = has_algebraic || node.has_algebraic;
        has_quantity = has_quantity || node.has_quantity;
        has_approximation = has_approximation || node.has_approximation;
        has_symbol = has_symbol || node.has_symbol;
        pending = pending || node.has_pending_operation;
        if (kind == Kind::Multiply || kind == Kind::NaryMultiply)
            has_algebraic_factor = has_algebraic_factor || node.has_algebraic_factor;
        finite = finite && node.intrinsically_finite;
        if (kind != Kind::Piecewise || i % 2 == 0)
            numeric_elements = numeric_elements && (!node.shape || node.shape->kind == ShapeKind::Scalar ||
                ((node.shape->kind == ShapeKind::Vector || node.shape->kind == ShapeKind::Matrix || node.shape->kind == ShapeKind::Tensor) && node.numeric_elements));
        if (node.occurrences > std::numeric_limits<std::size_t>::max() - count || node.depth == std::numeric_limits<std::size_t>::max())
            return Failure{ErrorCode::ResourceLimit, "expression size overflow"};
        count += node.occurrences;
        depth = std::max(depth, node.depth + 1);
        hash = mix(hash, node.hash);
        if (kind != Kind::Approximate && kind != Kind::RoundResult) precision = std::max(precision, child.precision());
    }
    checked = execution.nodes(count);
    if (!checked) return checked.error();
    if (depth > execution.limits().max_depth)
        return Failure{ErrorCode::ResourceLimit, "expression depth budget exhausted"};
    auto shape = shape_of(kind, children, rows, cols, metadata, execution);
    if (!shape) return shape.error();
    if (kind == Kind::Quantity) numeric_elements = ExpressionAccess::get(children[0])->numeric_elements;
    hash = mix(hash, shape.value().has_value());
    if (shape.value())
        hash = mix(mix(mix(hash, static_cast<std::uint64_t>(shape.value()->kind)), shape.value()->rows), shape.value()->cols);
    if (shape.value() && shape.value()->dimensions)
        for (auto dimension : *shape.value()->dimensions) hash = mix(hash, dimension);
    LMCAS_PROFILE_COUNT(Expression);
#ifdef LMCAS_KERNEL_PROFILE
    profile::primitive_nodes(count);
#endif
    return ExpressionAccess::make(std::make_shared<const Node>(kind,
        Compound{std::move(children), precision, std::move(metadata)}, shape.value(), hash, count, depth,
        has_algebraic, numeric_elements, has_quantity, has_approximation, finite && shape.value() == Shape{},
        has_symbol, has_algebraic_factor, pending));
}

Outcome<Expression> rebuild_structure(const Expression &original, Children children, Execution &execution,
                                      const Expression *variable) {
    auto checked = measure(original, execution);
    if (!checked) return checked.error();
    const auto &node = *ExpressionAccess::get(original);
    if (variable && !binding_variable(original))
        return Failure{ErrorCode::InvalidArgument, "declaration override requires a binding"};
    const auto *data = compound(node);
    if (!data) {
        if (children.empty()) return original;
        return Failure{ErrorCode::InvalidArgument, "leaf expression cannot have children"};
    }
    const auto *binding = std::get_if<LimitVariable>(&data->metadata);
    const auto *transform = std::get_if<TransformVariable>(&data->metadata);
    const auto *quantifier = std::get_if<QuantifiedVariable>(&data->metadata);
    auto metadata = !variable ? data->metadata :
        binding ? CompoundMetadata(LimitVariable{*variable, binding->domain, binding->direction}) :
        transform ? CompoundMetadata(TransformVariable{*variable, transform->type}) :
        quantifier ? CompoundMetadata(QuantifiedVariable{*variable, quantifier->type}) :
        std::holds_alternative<SetVariable>(data->metadata) ? CompoundMetadata(SetVariable{*variable}) :
        binding_domain(data->metadata) == BindingDomain::Integer ?
            CompoundMetadata(IntegerBoundVariable{*variable}) :
        binding_domain(data->metadata) == BindingDomain::Complex ?
            CompoundMetadata(ComplexBoundVariable{*variable}) : CompoundMetadata(BoundVariable{*variable});
    return make_compound(node.kind, std::move(children),
                         node.kind == Kind::Matrix ? node.shape->rows : 0,
                         node.kind == Kind::Matrix ? node.shape->cols : 0,
                         node.kind == Kind::Approximate || node.kind == Kind::RoundResult ? data->precision : 0,
                         execution, std::move(metadata));
}

Outcome<Expression> binary(Kind kind, Expression left, Expression right, Execution &execution,
                           std::int64_t participating_precision) {
    auto checked = execution.step();
    if (!checked) return checked.error();
    checked = measure(left, execution);
    if (!checked) return checked.error();
    checked = measure(right, execution);
    if (!checked) return checked.error();
    if (left.quantity() || right.quantity()) {
        if ((!left.quantity() && ExpressionAccess::get(left)->has_quantity) ||
            (!right.quantity() && ExpressionAccess::get(right)->has_quantity))
            return checked_compound(kind, {std::move(left), std::move(right)}, 0, 0, 0, execution);
        return quantity_binary(kind, left, right, execution.context(), participating_precision);
    }
    const auto *a = number(left), *b = number(right);
    if (a && b) {
        // Arithmetic strips lexical cohorts and rounds stored operands, even
        // when the other operand is a neutral element.
        if (!participating_precision && !a->is_approximate() && !b->is_approximate()) {
            if (a->is_canonical() &&
                (((kind == Kind::Add || kind == Kind::Subtract) && b->is_zero()) ||
                 ((kind == Kind::Multiply || kind == Kind::Divide) && b->is_exact_one()))) {
                checked = a->check_exact(execution);
                if (!checked) return checked.error();
                return left;
            }
            if (b->is_canonical() &&
                ((kind == Kind::Add && a->is_zero()) || (kind == Kind::Multiply && a->is_exact_one()))) {
                checked = b->check_exact(execution);
                if (!checked) return checked.error();
                return right;
            }
        }
        switch (kind) {
        case Kind::Add: return make_number(Number::add(*a, *b, execution, participating_precision), execution);
        case Kind::Subtract: return make_number(Number::subtract(*a, *b, execution), execution);
        case Kind::Multiply: return make_number(Number::multiply(*a, *b, execution, participating_precision), execution);
        case Kind::Divide: return make_number(Number::divide(*a, *b, execution), execution);
        case Kind::Power:
            if (!a->is_finite() || !b->is_finite())
                return make_number(Number::extended_power(*a, *b, execution), execution);
            if (a->is_approximate() || b->is_approximate())
                return evaluate_real_power(*a, *b, std::max(a->precision(), b->precision()), execution);
            if (b->is_integer()) return make_number(Number::exact_integer_power(*a, *b, execution), execution);
            break;
        default: return Failure{ErrorCode::InvalidArgument, "invalid binary operation"};
        }
    }
    if (kind == Kind::Divide && !a && !b &&
        (left.function() == Function::Gamma || left.function() == Function::Sqrt || left.kind() == Kind::Multiply)) {
        auto result = gamma_ratio(left, right, execution);
        if (!result) return result.error();
        if (result.value()) return std::move(*result.value());
    }
    if (left.kind() != Kind::Complex && right.kind() != Kind::Complex)
        return checked_compound(kind, {std::move(left), std::move(right)}, 0, 0, 0, execution);
    if (kind == Kind::Power) {
        auto left_parts = numeric_parts(left, execution);
        if (!left_parts) return left_parts.error();
        auto right_parts = numeric_parts(right, execution);
        if (!right_parts) return right_parts.error();
        const auto &base = left_parts.value(), &exponent = right_parts.value();
        if (base.real && exponent.real && (!base.real->is_finite() || !exponent.real->is_finite())) {
            if ((base.imaginary && !base.imaginary->is_zero()) ||
                (exponent.imaginary && !exponent.imaginary->is_zero()))
                return Failure{ErrorCode::Domain, "infinite powers require extended-real operands"};
            return make_number(Number::extended_power(*base.real, *exponent.real, execution,
                std::max(left.precision(), right.precision())), execution);
        }
        if (base.real && exponent.real && exponent.real->is_integer() &&
            (!exponent.imaginary || exponent.imaginary->is_zero())) {
            auto zero = Number::integer(0, execution);
            if (!zero) return zero.error();
            return make_complex(Number::complex_integer_power(*base.real,
                base.imaginary ? *base.imaginary : zero.value(), *exponent.real, execution,
                std::max(left.precision(), right.precision())), execution);
        }
    } else {
        auto left_parts = numeric_parts(left, execution);
        if (!left_parts) return left_parts.error();
        auto right_parts = numeric_parts(right, execution);
        if (!right_parts) return right_parts.error();
        if (left_parts.value().real && right_parts.value().real) {
            NumericBinary operation;
            switch (kind) {
            case Kind::Add: operation = NumericBinary::Add; break;
            case Kind::Subtract: operation = NumericBinary::Subtract; break;
            case Kind::Multiply: operation = NumericBinary::Multiply; break;
            case Kind::Divide: operation = NumericBinary::Divide; break;
            default: return Failure{ErrorCode::InvalidArgument, "invalid binary operation"};
            }
            const auto &a_parts = left_parts.value(), &b_parts = right_parts.value();
            if (!a_parts.real->is_finite() || !b_parts.real->is_finite()) {
                if ((a_parts.imaginary && !a_parts.imaginary->is_zero()) ||
                    (b_parts.imaginary && !b_parts.imaginary->is_zero()))
                    return Failure{ErrorCode::Domain, "infinite arithmetic requires extended-real operands"};
                return make_number(Number::extended_arithmetic(*a_parts.real, *b_parts.real, operation,
                    execution, std::max({left.precision(), right.precision(), participating_precision})), execution);
            }
            std::optional<Number> zero;
            if (!left_parts.value().imaginary || !right_parts.value().imaginary) {
                auto value = Number::integer(0, execution);
                if (!value) return value.error();
                zero.emplace(std::move(value).value());
            }
            return make_complex(Number::complex_arithmetic(
                *left_parts.value().real,
                left_parts.value().imaginary ? *left_parts.value().imaginary : *zero,
                *right_parts.value().real,
                right_parts.value().imaginary ? *right_parts.value().imaginary : *zero,
                operation, execution, std::max({left.precision(), right.precision(), participating_precision})), execution);
        }
    }
    return checked_compound(kind, {std::move(left), std::move(right)}, 0, 0, 0, execution);
}

Outcome<Expression> make_rational(Expression numerator, Expression denominator, Execution &execution) {
    const auto *a = number(numerator), *b = number(denominator);
    if (!a || !b || a->is_approximate() || b->is_approximate() || !a->is_integer() || !b->is_integer())
        return Failure{ErrorCode::InvalidArgument, "rational requires exact integer operands"};
    return binary(Kind::Divide, std::move(numerator), std::move(denominator), execution);
}

Outcome<Expression> unary(Kind kind, Expression value, std::int64_t precision, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    auto checked = measure(value, execution);
    if (!checked) return checked.error();
    if (kind == Kind::Approximate) {
        auto policy = execution.decimal_context(precision);
        if (!policy) return policy.error();
    }
    if (value.quantity()) {
        if (kind == Kind::Negate) return quantity_negate(value, execution.context());
        const auto &data = *compound(*ExpressionAccess::get(value));
        auto coefficient = unary(kind, data.children[0], precision, execution);
        if (!coefficient) return coefficient.error();
        return checked_compound(Kind::Quantity, {std::move(coefficient).value()}, 0, 0, 0, execution, data.metadata);
    }
    if (const auto *num = number(value))
        return make_number(kind == Kind::Negate ? num->negate(execution) : num->approximate(precision, execution), execution);
    const auto *node = ExpressionAccess::get(value);
    if (kind == Kind::Approximate && node->kind == Kind::AlgebraicRoot)
        return algebraic(value)->approximate(precision, execution);
    if (kind == Kind::Negate && node->kind == Kind::Complex) {
        auto parts = numeric_parts(value, execution);
        if (!parts) return parts.error();
        if (parts.value().real)
            return make_complex(Number::complex_negate(*parts.value().real, *parts.value().imaginary,
                execution, value.precision()), execution);
    }
    if (kind == Kind::Approximate && !execution.stepwise() && node->kind != Kind::Complex &&
        !value.symbolic_function() && !node->has_approximation &&
        node->shape && node->shape->kind == ShapeKind::Scalar) {
        if (node->has_symbol && !node->has_pending_operation && !execution.context().assumptions())
            return checked_compound(kind, {std::move(value)}, 0, 0, precision, execution);
        auto result = round_result(value, precision, execution);
        if (!result || result.value().kind() != Kind::RoundResult) return result;
        if (!node->has_symbol && !node->has_pending_operation) {
            auto refined = adaptive_approximation(value, precision, execution);
            if (!refined) return refined.error();
            if (refined.value()) return std::move(*refined.value());
        }
        return checked_compound(kind, {std::move(value)}, 0, 0, precision, execution);
    }
    if (kind == Kind::Approximate && node->kind == Kind::Call) {
        const auto &call = *compound(*node);
        if (const auto *builtin = std::get_if<Function>(&call.metadata))
            return evaluate_call(*builtin, call.children, precision, execution);
    }
    if (kind == Kind::Approximate && node->kind == Kind::Complex) {
        auto parts = numeric_parts(value, execution);
        if (!parts) return parts.error();
        if (parts.value().real) {
            auto real = parts.value().real->approximate(precision, execution);
            if (!real) return real.error();
            auto imaginary = parts.value().imaginary->approximate(precision, execution);
            if (!imaginary) return imaginary.error();
            return make_complex(std::array<Number, 2>{
                std::move(real).value(), std::move(imaginary).value()}, execution);
        }
        const auto &source = compound(*node)->children;
        auto real = unary(kind, source[0], precision, execution);
        if (!real) return real.error();
        auto imaginary = unary(kind, source[1], precision, execution);
        if (!imaginary) return imaginary.error();
        return checked_compound(Kind::Complex,
            {std::move(real).value(), std::move(imaginary).value()}, 0, 0, 0, execution);
    }
    if (kind == Kind::Approximate &&
        (node->kind == Kind::Vector || node->kind == Kind::Matrix || node->kind == Kind::Tensor ||
         (node->kind != Kind::Piecewise && node->shape && node->shape->kind == ShapeKind::Set))) {
        const auto &source = compound(*node)->children;
        std::vector<Expression> children;
        children.reserve(source.size());
        for (const auto &child : source) {
            auto result = unary(kind, child, precision, execution);
            if (!result) return result.error();
            children.push_back(std::move(result).value());
        }
        return checked_compound(node->kind, std::move(children), node->shape->rows, node->shape->cols, 0,
                                execution, compound(*node)->metadata);
    }
    if (kind == Kind::Approximate) {
        auto evaluated = evaluate_numeric(std::move(value), precision, execution);
        if (!evaluated) return evaluated.error();
        if (const auto *num = number(evaluated.value()))
            return make_number(num->approximate(precision, execution), execution);
        if (evaluated.value().kind() == Kind::Complex || evaluated.value().kind() == Kind::Vector ||
            evaluated.value().kind() == Kind::Matrix || evaluated.value().kind() == Kind::Tensor || evaluated.value().quantity())
            return unary(kind, std::move(evaluated).value(), precision, execution);
        return checked_compound(kind, {std::move(evaluated).value()}, 0, 0, precision, execution);
    }
    return checked_compound(kind, {std::move(value)}, 0, 0, precision, execution);
}
Outcome<Expression> fresh_variable(std::string_view stem,
    std::initializer_list<const Expression *> expressions, Execution &execution) {
    return guarded([&]() -> Outcome<Expression> {
        try {
            std::string name(stem);
            name += "_local";
            for (;;) {
                auto candidate = make_symbol(name, execution);
                if (!candidate) return candidate.error();
                const auto used = [&](const Expression &value) {
                    auto result = occurs_free(value, candidate.value(), execution);
                    if (!result) throw result.error();
                    return result.value();
                };
                const auto mentions = [&](const std::vector<semantics::Condition> &facts) {
                    for (const auto &fact : facts)
                        if (used(fact.subject) ||
                            (fact.scope && (used(fact.scope->variable) || used(fact.scope->interval)))) return true;
                    return false;
                };
                bool occupied = false;
                for (const auto *value : expressions)
                    if (used(*value)) { occupied = true; break; }
                const auto &context = execution.context();
                if (!occupied && context.assumptions())
                    occupied = mentions(context.assumptions()->facts());
                for (auto scope = AssumptionScope::current(context); scope && !occupied; scope = scope->parent()) {
                    occupied = (scope->variable() && same_structure(*scope->variable(), candidate.value())) ||
                        (scope->conditions() && mentions(*scope->conditions()));
                }
                if (!occupied) return candidate;
                name += '_';
            }
        } catch (const Failure &failure) { return failure; }
    });
}

} // namespace lmcas::detail

namespace lmcas {
using detail::Execution;
using detail::Kind;

Outcome<Expression> symbol(std::string_view name, SymbolDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::make_symbol(name, execution, domain);
    });
}

Outcome<Expression> transform(TransformType type, Expression variable, Expression target,
                               Expression body, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::make_compound(Kind::Transform, {std::move(body), std::move(target)},
            0, 0, 0, execution, detail::TransformVariable{std::move(variable), type});
    });
}

namespace {
Outcome<Expression> rebind_symbol(const Expression &value, const Expression &variable,
    const Expression &replacement, Execution &execution,
    std::unordered_map<const detail::Node *, Expression> &rebound) {
    using detail::ExpressionAccess;
    detail::Recursion recursion(execution);
    if (!recursion) return recursion.error();
    const auto *node = ExpressionAccess::get(value);
    if (!node->has_symbol) return value;
    if (node->kind == Kind::Symbol) {
        auto same = detail::structural_equal(value, variable, execution);
        if (!same) return same.error();
        return same.value() ? replacement : value;
    }
    const bool shared = ExpressionAccess::shared(value);
    if (shared) {
        const auto found = rebound.find(node);
        if (found != rebound.end()) return found->second;
    }
    const auto *data = detail::compound(*node);
    const auto scope = value.binding_scope();
    bool shadows = false;
    if (scope) {
        auto same = detail::structural_equal(*detail::binding_variable(value), variable, execution);
        if (!same) return same.error();
        shadows = same.value();
    }
    std::size_t index = 0;
    bool changed = false;
    auto children = detail::map_children(data->children, [&](const Expression &child) -> Outcome<Expression> {
        if (shadows && index++ == scope->body_child) return child;
        auto result = rebind_symbol(child, variable, replacement, execution, rebound);
        if (result && ExpressionAccess::get(result.value()) != ExpressionAccess::get(child)) changed = true;
        return result;
    });
    if (!children) return children.error();
    Outcome<Expression> result = changed ?
        detail::rebuild_structure(value, std::move(children).value(), execution) : value;
    if (result && shared) rebound.emplace(node, result.value());
    return result;
}
Outcome<Expression> set_binding(Kind kind, QuantifierType type, Expression variable,
    Expression domain, Expression predicate, Context &context) {
    Execution execution(context);
    auto checked = detail::measure(variable, execution);
    if (!checked) return checked.error();
    if (variable.kind() != Kind::Symbol)
        return Failure{ErrorCode::InvalidArgument, "binding variable must be a symbol"};
    if (variable.symbol_domain() != SymbolDomain::Value) {
        auto general = detail::make_symbol(variable.symbol_name(), execution, SymbolDomain::Value);
        if (!general) return general.error();
        auto captures = detail::occurs_free(predicate, general.value(), execution);
        if (!captures) return captures.error();
        if (captures.value()) {
            auto fresh = detail::fresh_variable("__binding", {&predicate, &domain, &variable}, execution);
            if (!fresh) return fresh.error();
            general = detail::make_symbol(fresh.value().symbol_name(), execution, SymbolDomain::Value);
            if (!general) return general.error();
        }
        std::unordered_map<const detail::Node *, Expression> rebound;
        auto body = rebind_symbol(predicate, variable, general.value(), execution, rebound);
        if (!body) return body.error();
        predicate = std::move(body).value();
        variable = std::move(general).value();
    }
    auto metadata = kind == Kind::Quantifier ?
        detail::CompoundMetadata(detail::QuantifiedVariable{std::move(variable), type}) :
        detail::CompoundMetadata(detail::SetVariable{std::move(variable)});
    return detail::make_compound(kind, {std::move(predicate), std::move(domain)},
        0, 0, 0, execution, std::move(metadata));
}
}

Outcome<Expression> quantifier(QuantifierType type, Expression variable, Expression domain,
                                Expression predicate, Context &context) {
    return detail::guarded([&]() {
        return set_binding(Kind::Quantifier, type, std::move(variable), std::move(domain),
            std::move(predicate), context);
    });
}
Outcome<Expression> set_builder(Expression variable, Expression domain,
                                 Expression predicate, Context &context) {
    return detail::guarded([&]() {
        return set_binding(Kind::SetBuilder, QuantifierType::ForAll, std::move(variable),
            std::move(domain), std::move(predicate), context);
    });
}

Outcome<Expression> integral(Expression integrand, IntegrationDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        auto checked = execution.step();
        if (!checked) return checked.error();
        std::vector<Expression> children;
        children.reserve(3);
        children.push_back(std::move(integrand));
        children.push_back(std::move(domain.lower));
        children.push_back(std::move(domain.upper));
        return detail::make_compound(Kind::Integral, std::move(children), 0, 0, 0, execution,
            detail::BoundVariable{std::move(domain.variable)});
    });
}

Outcome<Expression> derivative(Expression value, DifferentiationPoint point, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        auto checked = execution.step();
        if (!checked) return checked.error();
        if (point.domain != BindingDomain::Real && point.domain != BindingDomain::Complex)
            return Failure{ErrorCode::InvalidArgument, "invalid differentiation domain"};
        auto metadata = point.domain == BindingDomain::Real ?
            detail::CompoundMetadata(detail::BoundVariable{std::move(point.variable)}) :
            detail::CompoundMetadata(detail::ComplexBoundVariable{std::move(point.variable)});
        return detail::make_compound(Kind::Derivative, {std::move(value), std::move(point.at)},
                                     0, 0, 0, execution, std::move(metadata));
    });
}

Outcome<Expression> primitive(Expression value, PrimitivePoint point, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        auto checked = execution.step();
        if (!checked) return checked.error();
        if (point.domain != BindingDomain::Real && point.domain != BindingDomain::Complex)
            return Failure{ErrorCode::InvalidArgument, "invalid primitive domain"};
        auto metadata = point.domain == BindingDomain::Real ?
            detail::CompoundMetadata(detail::BoundVariable{std::move(point.variable)}) :
            detail::CompoundMetadata(detail::ComplexBoundVariable{std::move(point.variable)});
        return detail::make_compound(Kind::Primitive, {std::move(value), std::move(point.at)},
                                     0, 0, 0, execution, std::move(metadata));
    });
}

Outcome<Expression> limit(Expression value, LimitPoint point, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::make_compound(Kind::Limit, {std::move(value), std::move(point.at)}, 0, 0, 0, execution,
            detail::LimitVariable{std::move(point.variable), point.domain, point.direction});
    });
}

Outcome<Expression> integer(std::int64_t value, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::make_number(detail::Number::integer(value, e), e); });
}
Outcome<Expression> infinity(InfinitySign sign, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::make_number(detail::Number::infinity(sign, execution), execution);
    });
}
Outcome<Expression> exact(std::string_view value, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::make_number(detail::Number::exact(value, e), e); });
}
Outcome<Expression> import_binary64(double value, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::make_number(detail::Number::from_binary64(value, e), e); });
}
Outcome<Expression> symbol(std::string_view name, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::make_symbol(name, e); });
}
Outcome<Expression> rational(Expression numerator, Expression denominator, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::make_rational(std::move(numerator), std::move(denominator), e); });
}
Outcome<Expression> complex(Expression real, Expression imag, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::checked_compound(Kind::Complex, {std::move(real), std::move(imag)}, 0, 0, 0, e); });
}
Outcome<Expression> vector(std::vector<Expression> elements, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::checked_compound(Kind::Vector, std::move(elements), 0, 0, 0, e); });
}
Outcome<Expression> matrix(std::size_t rows, std::size_t cols, std::vector<Expression> elements, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::checked_compound(Kind::Matrix, std::move(elements), rows, cols, 0, e); });
}
#define LMCAS_BINARY(NAME, TAG) \
Outcome<Expression> NAME(Expression left, Expression right, Context &context) { \
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::binary(Kind::TAG, std::move(left), std::move(right), e); }); \
}
LMCAS_BINARY(add, Add)
LMCAS_BINARY(subtract, Subtract)
LMCAS_BINARY(multiply, Multiply)
LMCAS_BINARY(divide, Divide)
LMCAS_BINARY(power, Power)
#undef LMCAS_BINARY
Outcome<Expression> negate(Expression value, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::unary(Kind::Negate, std::move(value), 0, e); });
}
Outcome<Expression> approximate(Expression value, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::unary(Kind::Approximate, std::move(value), precision, e); });
}
Outcome<Expression> round_result(Expression value, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> { Execution e(context); return detail::round_result(std::move(value), precision, e); });
}
Outcome<double> export_binary64(Expression value, Context &context) {
    return detail::guarded([&]() -> Outcome<double> {
        Execution e(context);
        auto checked = detail::measure(value, e);
        if (!checked) return checked.error();
        auto real = detail::numeric_real(value, e);
        if (!real) return real.error();
        if (!real.value()) return detail::export_closed_real(value, e);
        if (const auto *root = detail::algebraic(*real.value())) return root->to_binary64(e);
        const auto *number = detail::number(*real.value());
        return number->to_binary64(e);
    });
}
Outcome<int> numeric_compare(Expression left, Expression right, Context &context) {
    return detail::guarded([&]() -> Outcome<int> {
        Execution e(context);
        auto checked = detail::measure(left, e);
        if (!checked) return checked.error();
        checked = detail::measure(right, e);
        if (!checked) return checked.error();
        auto a = detail::numeric_real(left, e);
        if (!a) return a.error();
        auto b = detail::numeric_real(right, e);
        if (!b) return b.error();
        if (!a.value() || !b.value())
            return Failure{ErrorCode::InvalidArgument, "numeric comparison requires numeric real scalars"};
        if (const auto *root = detail::algebraic(*a.value())) return root->compare(*b.value(), e);
        if (const auto *root = detail::algebraic(*b.value())) {
            auto order = root->compare(*a.value(), e);
            if (!order) return order.error();
            return -order.value();
        }
        return detail::number(*a.value())->compare(*detail::number(*b.value()), e);
    });
}
Outcome<bool> numeric_equal(Expression left, Expression right, Context &context) {
    return detail::guarded([&]() -> Outcome<bool> {
        Execution e(context);
        auto checked = detail::measure(left, e);
        if (!checked) return checked.error();
        checked = detail::measure(right, e);
        if (!checked) return checked.error();
        auto result = detail::numeric_identity(left, right, e);
        if (!result) return result.error();
        if (!result.value())
            return Failure{ErrorCode::InvalidArgument, "numeric equality requires numeric scalars"};
        return *result.value();
    });
}

namespace {
struct PureComparison {
    struct Depth {
        explicit Depth(PureComparison &) noexcept {}
        void enter() const noexcept {}
    };
    void step(std::size_t = 1) const noexcept {}
    bool metadata(const detail::CompoundMetadata &left, const detail::CompoundMetadata &right) const noexcept {
        return detail::same_metadata(left, right);
    }
};
struct BoundedComparison {
    detail::Execution &execution;
    struct Depth {
        explicit Depth(BoundedComparison &comparison) noexcept : execution(comparison.execution) {}
        ~Depth() {
            while (count) {
                --count;
                execution.leave();
            }
        }
        void enter() {
            auto checked = execution.enter();
            if (!checked) throw checked.error();
            ++count;
        }
        detail::Execution &execution;
        std::size_t count = 0;
    };
    void step(std::size_t count = 1) {
        auto checked = execution.step(count);
        if (!checked) throw checked.error();
    }
    bool metadata(const detail::CompoundMetadata &left, const detail::CompoundMetadata &right) {
        auto equal = detail::same_metadata(left, right, execution);
        if (!equal) throw equal.error();
        return equal.value();
    }
};

/* Both identity paths use these metadata decisions. The pure specialization
 * removes budget work; pattern heads compare their own metadata before captures. */
template<class Comparison>
bool same_head_impl(const detail::Node &left, const detail::Node &right, Comparison &comparison)
    noexcept(noexcept(comparison.step())) {
    if (left.shape && right.shape && left.shape->dimensions && right.shape->dimensions)
        comparison.step(std::min(left.shape->dimensions->size(), right.shape->dimensions->size()));
    if (left.kind != right.kind || !(left.shape == right.shape)) return false;
    if (const auto *number = std::get_if<detail::Number>(&left.payload))
        return number->same_structure(std::get<detail::Number>(right.payload));
    if (const auto *name = std::get_if<std::string>(&left.payload)) {
        const auto &other = std::get<std::string>(right.payload);
        if (name->size() != other.size()) return false;
        comparison.step(name->size());
        return *name == other;
    }
    const auto &a = std::get<detail::Compound>(left.payload);
    const auto &b = std::get<detail::Compound>(right.payload);
    if (a.children.size() != b.children.size()) return false;
    if (left.kind == Kind::Complex) {
        const auto *ai = detail::number(a.children[1]), *bi = detail::number(b.children[1]);
        if (ai && bi && ai->is_zero() && bi->is_zero() && ai->is_negative() != bi->is_negative()) return false;
    }
    if ((left.kind == Kind::Approximate || left.kind == Kind::RoundResult) &&
        a.precision != b.precision) return false;
    return (left.kind != Kind::Call && !detail::is_binding(left.kind) &&
            left.kind != Kind::AlgebraicRoot && left.kind != Kind::Interval && left.kind != Kind::NumberDomain &&
            left.kind != Kind::Relation && left.kind != Kind::Quantity) ||
        comparison.metadata(a.metadata, b.metadata);
}

/* Recursive edges visit smaller children; the largest child uses the loop.
 * Each recursive edge halves occurrence count, bounding stack use by size_t width. */
template<class Comparison>
bool same_nodes(const Expression *a_value, const Expression *b_value, Comparison &comparison,
                detail::ComparedNodes &compared)
    noexcept(noexcept(comparison.step())) {
    typename Comparison::Depth depth(comparison);
    for (;;) {
        const auto *left = detail::ExpressionAccess::get(*a_value);
        const auto *right = detail::ExpressionAccess::get(*b_value);
        if (left == right) {
            comparison.step();
            return true;
        }
        if (!left || !right || left->hash != right->hash || left->occurrences != right->occurrences ||
            left->depth != right->depth) {
            comparison.step();
            return false;
        }
        depth.enter();
        if (left->depth > 1 && compared.seen(*a_value, *b_value)) return true;
        if (!same_head_impl(*left, *right, comparison)) return false;
        const auto *a = detail::compound(*left);
        if (!a || a->children.empty()) return true;
        const auto &b = *detail::compound(*right);
        if (a->precision != b.precision) return false;
        const auto count = a->children.size();
        auto *largest = &a->children[0];
        auto *other = &b.children[0];
        for (std::size_t i = 1; i < count; ++i) {
            comparison.step();
            auto *first = &a->children[i], *second = &b.children[i];
            if (detail::ExpressionAccess::get(*first)->occurrences >
                detail::ExpressionAccess::get(*largest)->occurrences) {
                std::swap(largest, first);
                std::swap(other, second);
            }
            if (!same_nodes(first, second, comparison, compared)) return false;
        }
        a_value = largest;
        b_value = other;
    }
}
} // namespace

Outcome<bool> detail::same_head(const Expression &left, const Expression &right, Execution &execution) {
    try {
        auto checked = measure(left, execution);
        if (!checked) return checked.error();
        checked = measure(right, execution);
        if (!checked) return checked.error();
        BoundedComparison comparison{execution};
        comparison.step();
        if (ExpressionAccess::get(left) == ExpressionAccess::get(right)) return true;
        return same_head_impl(*ExpressionAccess::get(left), *ExpressionAccess::get(right), comparison);
    } catch (const Failure &failure) {
        return failure;
    }
}

Outcome<bool> detail::structural_equal(const Expression &left, const Expression &right, Execution &execution) {
    try {
        auto checked = measure(left, execution);
        if (!checked) return checked.error();
        checked = measure(right, execution);
        if (!checked) return checked.error();
        BoundedComparison comparison{execution};
        ComparedNodes compared;
        return same_nodes(&left, &right, comparison, compared);
    } catch (const Failure &failure) {
        return failure;
    }
}

bool same_structure(const Expression &left, const Expression &right) noexcept {
    PureComparison comparison;
    detail::ComparedNodes compared;
    return same_nodes(&left, &right, comparison, compared);
}
std::uint64_t structural_hash(const Expression &value) noexcept {
    const auto *node = detail::ExpressionAccess::get(value);
    return node ? node->hash : 0;
}
} // namespace lmcas

namespace lmcas {
ExpressionKind Expression::kind() const noexcept { return node_->kind; }
std::optional<Shape> Expression::shape() const noexcept { return node_->shape; }
std::int64_t Expression::precision() const noexcept {
    if (const auto *num = detail::number(*this)) return num->precision();
    const auto *data = detail::compound(*node_);
    return data ? data->precision : 0;
}
std::string_view Expression::symbol_name() const noexcept {
    const auto *name = std::get_if<std::string>(&node_->payload);
    return name ? std::string_view(*name) : std::string_view{};
}
std::optional<SymbolDomain> Expression::symbol_domain() const noexcept {
    return node_->kind == ExpressionKind::Symbol ? std::optional<SymbolDomain>(node_->symbol_domain) : std::nullopt;
}
std::size_t Expression::child_count() const noexcept {
    const auto *data = detail::compound(*node_);
    return data ? data->children.size() : 0;
}
Outcome<Expression> Expression::child(std::size_t index) const noexcept {
    const auto *data = detail::compound(*node_);
    if (!data || index >= data->children.size())
        return Failure{ErrorCode::InvalidArgument, "child index out of range"};
    return data->children[index];
}
std::optional<NumberProperties> Expression::number_properties() const noexcept {
    const auto *number = detail::number(*this);
    if (!number) return std::nullopt;
    return NumberProperties{number->is_integer(), number->is_zero(), number->is_negative(), number->is_finite()};
}
std::optional<Function> Expression::function() const noexcept {
    if (node_->kind != ExpressionKind::Call) return std::nullopt;
    const auto *builtin = std::get_if<Function>(&std::get<detail::Compound>(node_->payload).metadata);
    return builtin ? std::optional<Function>(*builtin) : std::nullopt;
}
const SymbolicFunction *Expression::symbolic_function() const noexcept {
    if (node_->kind != ExpressionKind::Call) return nullptr;
    return std::get_if<SymbolicFunction>(&std::get<detail::Compound>(node_->payload).metadata);
}
bool Expression::has_pending_operation() const noexcept {
    return node_->has_pending_operation;
}
std::optional<BindingScope> Expression::binding_scope() const noexcept {
    const auto *variable = detail::binding_variable(*this);
    return variable ? std::optional<BindingScope>{{variable->symbol_name(), 0,
        detail::binding_domain(std::get<detail::Compound>(node_->payload).metadata)}} : std::nullopt;
}
std::optional<IntervalClosure> Expression::interval_closure() const noexcept {
    if (node_->kind != ExpressionKind::Interval) return std::nullopt;
    return std::get<IntervalClosure>(std::get<detail::Compound>(node_->payload).metadata);
}
std::optional<NumberDomain> Expression::number_domain() const noexcept {
    if (node_->kind != ExpressionKind::NumberDomain) return std::nullopt;
    return std::get<NumberDomain>(std::get<detail::Compound>(node_->payload).metadata);
}
std::optional<LimitDirection> Expression::limit_direction() const noexcept {
    if (node_->kind != ExpressionKind::Limit) return std::nullopt;
    return std::get<detail::LimitVariable>(std::get<detail::Compound>(node_->payload).metadata).direction;
}
std::optional<RelationOp> Expression::relation_op() const noexcept {
    if (node_->kind != ExpressionKind::Relation) return std::nullopt;
    return std::get<RelationOp>(std::get<detail::Compound>(node_->payload).metadata);
}
std::optional<TransformType> Expression::transform_type() const noexcept {
    if (node_->kind != ExpressionKind::Transform) return std::nullopt;
    return std::get<detail::TransformVariable>(std::get<detail::Compound>(node_->payload).metadata).type;
}
std::optional<QuantifierType> Expression::quantifier_type() const noexcept {
    if (node_->kind != ExpressionKind::Quantifier) return std::nullopt;
    return std::get<detail::QuantifiedVariable>(std::get<detail::Compound>(node_->payload).metadata).type;
}
const units::QuantityInfo *Expression::quantity() const noexcept {
    if (node_->kind != ExpressionKind::Quantity) return nullptr;
    return std::get<detail::QuantityMetadata>(std::get<detail::Compound>(node_->payload).metadata).get();
}
} // namespace lmcas
