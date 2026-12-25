#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string_view>
#include <vector>

#include <lmcas/context.hpp>

namespace lmcas {
namespace detail { struct Node; struct ExpressionAccess; }
namespace units { struct QuantityInfo; }
enum class Function;
class SymbolicFunction;

enum class ExpressionKind { Number, Symbol, Complex, Vector, Matrix, Add, Subtract, Multiply, Divide, Power, Negate, Approximate, Call, Integral, Derivative, RoundResult, AlgebraicRoot, FiniteSet, Interval, IntervalUnion, NumberDomain, Limit, Relation, LogicalAnd, LogicalOr, LogicalNot, Membership, LogicalImplies, Quantity, Piecewise, Summation, Product, Primitive, Tensor, Transform, Quantifier, SetBuilder, NaryAdd, NaryMultiply };
enum class ShapeKind { Scalar, Vector, Matrix, Set, Proposition, Tensor };
enum class InfinitySign { Negative = -1, Positive = 1 };
enum class BindingDomain { Real, Complex, Integer, Value };
enum class SymbolDomain { Complex, Value };
enum class TransformType { Laplace, InverseLaplace, Fourier, InverseFourier, ZTransform };
enum class QuantifierType { ForAll, Exists };
enum class LimitDirection { Both, FromBelow, FromAbove };
/* NumericExpressions contains scalar and propositional graphs, including held
 * partial expressions. Expressions contains every mathematical graph shape. */
enum class NumberDomain { Integers, Rationals, Reals, Complexes, Expressions, NumericExpressions };
enum class RelationOp { Equal, NotEqual, Less, LessEqual, Greater, GreaterEqual };
struct Shape {
    ShapeKind kind = ShapeKind::Scalar;
    std::size_t rows = 0;
    std::size_t cols = 0;
    /* Tensor dimensions share immutable storage; shape queries do not allocate. */
    std::shared_ptr<const std::vector<std::size_t>> dimensions{};
    bool operator==(const Shape &other) const noexcept {
        return kind == other.kind && rows == other.rows && cols == other.cols &&
            (dimensions == other.dimensions || (dimensions && other.dimensions && *dimensions == *other.dimensions));
    }
};

struct NumberProperties {
    bool integer;
    bool zero;
    bool signbit;
    bool finite;
};

struct IntervalClosure {
    bool lower_closed;
    bool upper_closed;
    bool operator==(const IntervalClosure &other) const noexcept {
        return lower_closed == other.lower_closed && upper_closed == other.upper_closed;
    }
};

/* The declaration name borrows storage from the expression. */
struct BindingScope {
    std::string_view variable;
    std::size_t body_child;
    BindingDomain domain;
};

/* Copies share immutable storage. Read-only queries require a live value.
 * Checked operations diagnose moved-from arguments as invalid. */
class Expression {
public:
    Expression(const Expression &) noexcept = default;
    Expression(Expression &&) noexcept = default;
    Expression &operator=(const Expression &) noexcept = default;
    Expression &operator=(Expression &&) noexcept = default;
    ~Expression() = default;
    explicit operator bool() const noexcept { return static_cast<bool>(node_); }

    LMCAS_KERNEL_API ExpressionKind kind() const noexcept;
    /** True if a binding or deferred numeric operation remains anywhere in this graph. */
    LMCAS_KERNEL_API bool has_pending_operation() const noexcept;
    /* Empty when branch selection is needed to determine the shape. */
    LMCAS_KERNEL_API std::optional<Shape> shape() const noexcept;
    LMCAS_KERNEL_API std::int64_t precision() const noexcept;
    LMCAS_KERNEL_API std::string_view symbol_name() const noexcept;
    LMCAS_KERNEL_API std::optional<SymbolDomain> symbol_domain() const noexcept;
    LMCAS_KERNEL_API std::size_t child_count() const noexcept;
    LMCAS_KERNEL_API Outcome<Expression> child(std::size_t index) const noexcept;
    LMCAS_KERNEL_API std::optional<NumberProperties> number_properties() const noexcept;
    LMCAS_KERNEL_API std::optional<Function> function() const noexcept;
    /* Borrows the declaration for an uninterpreted call; other nodes return null. */
    LMCAS_KERNEL_API const SymbolicFunction *symbolic_function() const noexcept;
    LMCAS_KERNEL_API std::optional<BindingScope> binding_scope() const noexcept;
    LMCAS_KERNEL_API std::optional<IntervalClosure> interval_closure() const noexcept;
    LMCAS_KERNEL_API std::optional<NumberDomain> number_domain() const noexcept;
    LMCAS_KERNEL_API std::optional<LimitDirection> limit_direction() const noexcept;
    LMCAS_KERNEL_API std::optional<RelationOp> relation_op() const noexcept;
    LMCAS_KERNEL_API std::optional<TransformType> transform_type() const noexcept;
    LMCAS_KERNEL_API std::optional<QuantifierType> quantifier_type() const noexcept;
    /* Borrows the resolved annotation; other nodes return null. */
    LMCAS_KERNEL_API const units::QuantityInfo *quantity() const noexcept;

private:
    explicit Expression(std::shared_ptr<const detail::Node> node) noexcept : node_(std::move(node)) {}
    friend struct detail::ExpressionAccess;
    std::shared_ptr<const detail::Node> node_;
};

LMCAS_KERNEL_API Outcome<Expression> integer(std::int64_t value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> infinity(InfinitySign sign, Context &context);
LMCAS_KERNEL_API Outcome<Expression> exact(std::string_view value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> rational(Expression numerator, Expression denominator, Context &context);
LMCAS_KERNEL_API Outcome<Expression> symbol(std::string_view name, Context &context);
/* Value symbols range over arbitrary expression values and have no fixed shape. */
LMCAS_KERNEL_API Outcome<Expression> symbol(std::string_view name, SymbolDomain domain, Context &context);
/* Only body/predicate is bound; target/domain remains outside the binding.
 * Set binders promote their variable and its bound occurrences to Value symbols.
 * Predicates admit propositions and scalar boolean expressions: numerical 0/1
 * is false/true; unresolved scalar predicates remain held without changing call identity. */
LMCAS_KERNEL_API Outcome<Expression> transform(TransformType type, Expression variable,
    Expression target, Expression body, Context &context);
LMCAS_KERNEL_API Outcome<Expression> quantifier(QuantifierType type, Expression variable,
    Expression domain, Expression predicate, Context &context);
LMCAS_KERNEL_API Outcome<Expression> set_builder(Expression variable,
    Expression domain, Expression predicate, Context &context);
LMCAS_KERNEL_API Outcome<Expression> complex(Expression real, Expression imag, Context &context);
LMCAS_KERNEL_API Outcome<Expression> vector(std::vector<Expression> elements, Context &context);
LMCAS_KERNEL_API Outcome<Expression> matrix(std::size_t rows, std::size_t cols,
                                          std::vector<Expression> elements, Context &context);
LMCAS_KERNEL_API Outcome<Expression> add(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> subtract(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> multiply(Expression left, Expression right, Context &context);
/* Ordered n-ary operations retain their joint participating precision boundary.
 * Empty inputs return the corresponding exact identity. */
LMCAS_KERNEL_API Outcome<Expression> add(std::vector<Expression> operands, Context &context);
LMCAS_KERNEL_API Outcome<Expression> multiply(std::vector<Expression> operands, Context &context);
LMCAS_KERNEL_API Outcome<Expression> divide(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> remainder(Expression dividend, Expression divisor, Context &context);
LMCAS_KERNEL_API Outcome<Expression> power(Expression base, Expression exponent, Context &context);
LMCAS_KERNEL_API Outcome<Expression> negate(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> approximate(Expression value, std::int64_t precision, Context &context);
/* Exact arithmetic and certified real enclosures precede final rounding.
 * Unresolved scalars retain an explicit RoundResult boundary. */
LMCAS_KERNEL_API Outcome<Expression> round_result(Expression value, std::int64_t precision, Context &context);
LMCAS_KERNEL_API Outcome<Expression> import_binary64(double value, Context &context);
/* Preserves the stored finite binary64 payload and sign without rounding;
 * working_precision is positive provenance metadata. */
LMCAS_KERNEL_API Outcome<Expression> import_binary64(double value, std::int64_t working_precision, Context &context);
/* Export and ordering accept closed numeric extended-real values, including
 * finite Complex values whose imaginary component is exactly zero. */
LMCAS_KERNEL_API Outcome<double> export_binary64(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<int> numeric_compare(Expression left, Expression right, Context &context);
/* Actual-value equality ignores precision metadata and the sign of zero.
 * Both operands must be closed numeric real or complex values. */
LMCAS_KERNEL_API Outcome<bool> numeric_equal(Expression left, Expression right, Context &context);
/* Compares kinds, ordered children, shapes and numeric identities independently
 * of assumptions; definedness and mathematical equivalence have separate queries. */
LMCAS_KERNEL_API bool same_structure(const Expression &left, const Expression &right) noexcept;
LMCAS_KERNEL_API std::uint64_t structural_hash(const Expression &value) noexcept;

} // namespace lmcas
