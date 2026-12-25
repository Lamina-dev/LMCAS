#pragma once

#include <algorithm>
#include <array>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <variant>

#include <lmcas/functions.hpp>
#include <lmcas/quantity.hpp>
#include "execution.hpp"
#include "number.hpp"
#include "algebra/algebraic_root.hpp"

namespace lmcas::detail {

using Kind = ExpressionKind;
inline constexpr bool is_binding(Kind kind) noexcept {
    return kind == Kind::Integral || kind == Kind::Derivative || kind == Kind::Limit ||
        kind == Kind::Summation || kind == Kind::Product || kind == Kind::Primitive ||
        kind == Kind::Transform || kind == Kind::Quantifier || kind == Kind::SetBuilder;
}
struct BoundVariable { Expression variable; };
struct ComplexBoundVariable { Expression variable; };
struct IntegerBoundVariable { Expression variable; };
struct LimitVariable {
    Expression variable;
    BindingDomain domain;
    LimitDirection direction;
};
struct TransformVariable { Expression variable; TransformType type; };
struct QuantifiedVariable { Expression variable; QuantifierType type; };
struct SetVariable { Expression variable; };
using QuantityMetadata = std::shared_ptr<const units::QuantityInfo>;
using TensorDimensions = std::shared_ptr<const std::vector<std::size_t>>;
Outcome<std::size_t> tensor_size(const std::vector<std::size_t> &dimensions) noexcept;
using CompoundMetadata = std::variant<Function, SymbolicFunction, BoundVariable, ComplexBoundVariable, AlgebraicRoot, IntervalClosure, NumberDomain, LimitVariable, RelationOp, QuantityMetadata, IntegerBoundVariable, TensorDimensions, TransformVariable, QuantifiedVariable, SetVariable>;
inline constexpr std::array<std::string_view, 5> transform_names{"laplace", "inverse_laplace", "fourier", "inverse_fourier", "z_transform"};
inline constexpr std::array<std::string_view, 2> quantifier_names{"forall", "exists"};
inline constexpr std::array<std::string_view, 3> limit_direction_names{"both", "below", "above"};
inline constexpr std::array<std::string_view, 6> relation_names{"eq", "ne", "lt", "le", "gt", "ge"};

Outcome<void> check_function_arity(const CompoundMetadata &metadata, std::size_t count) noexcept;
std::uint64_t metadata_hash(const CompoundMetadata &metadata) noexcept;
bool same_metadata(const CompoundMetadata &left, const CompoundMetadata &right) noexcept;
Outcome<bool> same_metadata(const CompoundMetadata &left, const CompoundMetadata &right,
                            Execution &execution) noexcept;
Outcome<SymbolicFunction> make_symbolic_function(std::string_view name, std::size_t arity,
                                                Execution &execution, SymbolDomain result_domain = SymbolDomain::Complex);

struct ChildView;
/* Unary and binary edges stay inline. Aggregate views retain immutable storage. */
class Children {
public:
    Children() : storage_(std::in_place_index<2>) {}
    Children(Expression child) : storage_(std::in_place_index<0>, std::move(child)) {}
    Children(Expression left, Expression right)
        : storage_(std::in_place_index<1>, std::array<Expression, 2>{std::move(left), std::move(right)}) {}
    Children(std::vector<Expression> children)
        : storage_(std::in_place_index<2>, std::move(children)) {
        auto &values = std::get<2>(storage_);
        if (values.size() == 1) {
            auto child = std::move(values[0]);
            storage_.emplace<0>(std::move(child));
        } else if (values.size() == 2) {
            auto pair = std::array<Expression, 2>{std::move(values[0]), std::move(values[1])};
            storage_.emplace<1>(std::move(pair));
        }
    }
    explicit Children(std::shared_ptr<const ChildView> view) : storage_(std::in_place_index<3>, std::move(view)) {}
    Children(Children &&) noexcept = default;
    Children(const Children &) = delete;
    std::size_t size() const noexcept;
    bool empty() const noexcept { return size() == 0; }
    const Expression &operator[](std::size_t index) const noexcept;
    const ChildView *view() const noexcept {
        const auto *value = std::get_if<3>(&storage_);
        return value ? value->get() : nullptr;
    }
    class Iterator {
    public:
        using iterator_category = std::forward_iterator_tag;
        using value_type = Expression;
        using difference_type = std::ptrdiff_t;
        using pointer = const Expression *;
        using reference = const Expression &;
        Iterator(const Children *children = nullptr, std::size_t index = 0) : children_(children), index_(index) {}
        reference operator*() const noexcept { return (*children_)[index_]; }
        pointer operator->() const noexcept { return &**this; }
        Iterator &operator++() noexcept { ++index_; return *this; }
        Iterator operator++(int) noexcept { auto old = *this; ++*this; return old; }
        bool operator==(const Iterator &other) const noexcept { return children_ == other.children_ && index_ == other.index_; }
        bool operator!=(const Iterator &other) const noexcept { return !(*this == other); }
    private:
        const Children *children_;
        std::size_t index_;
    };
    Iterator begin() const noexcept { return {this, 0}; }
    Iterator end() const noexcept { return {this, size()}; }
    Outcome<void> normalize_set(Execution &execution);

private:
    std::variant<Expression, std::array<Expression, 2>, std::vector<Expression>, std::shared_ptr<const ChildView>> storage_;
};
Outcome<std::size_t> root_index(const Children &arguments, Execution &execution);
Outcome<std::optional<Expression>> specialize_root(const Children &arguments, Execution &execution);

template<class F>
Outcome<Children> map_children(const Children &source, F &&transform) {
    if (source.empty()) return Children{};
    auto first = transform(source[0]);
    if (!first) return first.error();
    if (source.size() == 1) return Children(std::move(first).value());
    auto second = transform(source[1]);
    if (!second) return second.error();
    if (source.size() == 2) return Children(std::move(first).value(), std::move(second).value());
    std::vector<Expression> result;
    result.reserve(source.size());
    result.push_back(std::move(first).value());
    result.push_back(std::move(second).value());
    for (std::size_t i = 2; i < source.size(); ++i) {
        auto value = transform(source[i]);
        if (!value) return value.error();
        result.push_back(std::move(value).value());
    }
    return Children(std::move(result));
}

struct Compound {
    Children children;
    std::int64_t precision = 0;
    CompoundMetadata metadata = Function::Sin;
};
struct Node {
    Kind kind;
    std::variant<Number, std::string, Compound> payload;
    std::optional<Shape> shape;
    std::uint64_t hash;
    std::size_t occurrences;
    std::size_t depth;
    bool has_algebraic = false;
    bool numeric_elements = true;
    bool has_quantity = false;
    bool has_approximation = false;
    bool intrinsically_finite = false;
    bool has_symbol = false;
    bool has_algebraic_factor = false;
    bool has_pending_operation = false;
    SymbolDomain symbol_domain = SymbolDomain::Complex;

    Node(Number value, std::uint64_t hash_value)
        : kind(Kind::Number), payload(std::move(value)), shape(Shape{}), hash(hash_value), occurrences(1), depth(1),
          has_approximation(std::get<Number>(payload).precision() != 0),
          intrinsically_finite(std::get<Number>(payload).is_finite()) {}
    Node(std::string name, std::uint64_t hash_value, SymbolDomain domain)
        : kind(Kind::Symbol), payload(std::move(name)),
          shape(domain == SymbolDomain::Complex ? std::optional<Shape>(Shape{}) : std::nullopt),
          hash(hash_value), occurrences(1), depth(1), intrinsically_finite(domain == SymbolDomain::Complex),
          has_symbol(true), symbol_domain(domain) {}
    Node(Kind tag, Compound value, std::optional<Shape> dimensions, std::uint64_t hash_value,
         std::size_t count, std::size_t height, bool algebraic, bool numeric, bool quantity, bool approximate,
         bool finite, bool symbolic, bool algebraic_factor, bool pending)
        : kind(tag), payload(std::move(value)), shape(dimensions), hash(hash_value), occurrences(count), depth(height),
          has_algebraic(algebraic), numeric_elements(numeric), has_quantity(quantity), has_approximation(approximate),
          intrinsically_finite(finite), has_symbol(symbolic), has_algebraic_factor(algebraic_factor),
          has_pending_operation(pending) {}
};
struct ExpressionAccess {
    static const Node *get(const Expression &value) noexcept { return value.node_.get(); }
    // A unique edge cannot be reached twice without first revisiting its parent.
    static bool shared(const Expression &value) noexcept { return value.node_.use_count() > 1; }
    static Expression make(std::shared_ptr<const Node> node) noexcept { return Expression(std::move(node)); }
};

// Equality is noexcept. A collision in this bounded table costs another
// descent, never a hash-only match.
class ComparedNodes {
public:
    bool seen(const Expression &left, const Expression &right) noexcept {
        if (!ExpressionAccess::shared(left) || !ExpressionAccess::shared(right)) return false;
        const auto *a = ExpressionAccess::get(left), *b = ExpressionAccess::get(right);
        // Several common subexpressions can occupy the same level. Probe
        // with an odd stride so a sibling need not evict its predecessor.
        auto index = a->depth % pairs_.size();
        for (unsigned probe = 1; ; ++probe) {
            const auto bit = UINT64_C(1) << index;
            const auto &pair = pairs_[index];
            if (!(used_ & bit)) break;
            if (pair.left == a && pair.right == b) return true;
            if (probe == 8) break;
            index = (index + (a->hash | 1)) % pairs_.size();
        }
        // Acyclic graphs cannot revisit this pair before its descent finishes.
        // A mismatch ends the whole comparison.
        pairs_[index] = {a, b};
        used_ |= UINT64_C(1) << index;
        return false;
    }
private:
    struct Pair { const Node *left, *right; };
    std::array<Pair, 64> pairs_;
    std::uint64_t used_ = 0;
};

struct ChildView {
    Expression owner;
    TensorDimensions dimensions;
    std::vector<std::size_t> strides;
    std::size_t offset;
    std::size_t count;
    std::vector<std::size_t> index_axes{};
};
inline std::size_t Children::size() const noexcept {
    if (const auto *layout = view()) return layout->count;
    return storage_.index() == 0 ? 1 : storage_.index() == 1 ? 2 : std::get<2>(storage_).size();
}
inline const Expression &Children::operator[](std::size_t index) const noexcept {
    if (const auto *layout = view()) {
        auto offset = layout->offset;
        if (layout->index_axes.empty()) offset += index;
        else for (auto i = layout->index_axes.size(); i-- > 0;) {
            const auto axis = layout->index_axes[i];
            offset += (index % (*layout->dimensions)[axis]) * layout->strides[axis];
            index /= (*layout->dimensions)[axis];
        }
        return std::get<Compound>(ExpressionAccess::get(layout->owner)->payload).children[offset];
    }
    if (const auto *child = std::get_if<0>(&storage_)) return *child;
    if (const auto *pair = std::get_if<1>(&storage_)) return (*pair)[index];
    return std::get<2>(storage_)[index];
}
inline const Number *number(const Expression &value) noexcept {
    const auto *node = ExpressionAccess::get(value);
    return node ? std::get_if<Number>(&node->payload) : nullptr;
}
inline const Compound *compound(const Node &node) noexcept { return std::get_if<Compound>(&node.payload); }

struct NumericParts {
    const Number *real = nullptr;
    const Number *imaginary = nullptr;
};
Outcome<NumericParts> numeric_parts(const Expression &value, Execution &execution);
Outcome<const Expression *> numeric_real(const Expression &value, Execution &execution);
/* An empty result means at least one operand is not a closed numeric value. */
Outcome<std::optional<bool>> numeric_identity(const Expression &left, const Expression &right,
                                             Execution &execution);
Outcome<Expression> make_complex(Outcome<std::array<Number, 2>> value, Execution &execution);

template<class F>
auto guarded(F &&call) -> decltype(call()) {
    try { return call(); }
    catch (const std::bad_alloc &) { return Failure{ErrorCode::AllocationFailure, "expression allocation failed"}; }
    catch (const std::length_error &) { return Failure{ErrorCode::ResourceLimit, "expression storage limit exceeded"}; }
}

Outcome<void> measure(const Expression &value, Execution &execution);
const Expression *binding_variable(const CompoundMetadata &metadata) noexcept;
BindingDomain binding_domain(const CompoundMetadata &metadata) noexcept;
const Expression *binding_variable(const Expression &value) noexcept;
Outcome<bool> occurs_free(const Expression &value, const Expression &variable, Execution &execution);
Outcome<bool> structural_equal(const Expression &left, const Expression &right, Execution &execution);
Outcome<int> structural_compare(const Expression &left, const Expression &right, Execution &execution);
Outcome<bool> same_head(const Expression &left, const Expression &right, Execution &execution);
Outcome<Expression> rebuild_structure(const Expression &original, Children children, Execution &execution,
                                      const Expression *variable = nullptr);
Outcome<Expression> make_number(Outcome<Number> value, Execution &execution);
Outcome<Expression> make_symbol(std::string_view name, Execution &execution,
                                SymbolDomain domain = SymbolDomain::Complex);
Outcome<Expression> fresh_variable(std::string_view stem,
    std::initializer_list<const Expression *> expressions, Execution &execution);
/* The decoder uses this structural constructor. It validates stored children
 * and canonicalizes exact real-valued Complex nodes to their real component. */
Outcome<Expression> make_compound(Kind kind, Children children,
                                  std::size_t rows, std::size_t cols,
                                  std::int64_t precision, Execution &execution,
                                  CompoundMetadata metadata = Function::Sin);
Outcome<Expression> binary(Kind kind, Expression left, Expression right, Execution &execution,
                           std::int64_t participating_precision = 0);
Outcome<std::optional<bool>> boolean_value(const Expression &value, Execution &execution);
Outcome<Expression> evaluate_nary(Kind kind, Children children, Execution &execution);
Outcome<Expression> evaluate_aggregate(Expression value, Execution &execution, std::int64_t participating_precision = 0);
Outcome<std::optional<Expression>> matrix_product(const Expression &left, const Expression &right, Context &context,
                                                  std::int64_t participating_precision = 0);
Outcome<std::optional<Expression>> exact_stored_entry(Expression value, std::int64_t &precision, Execution &execution);
Outcome<Expression> exact_product_sum(const Expression *left, std::size_t left_stride,
    const Expression *right, std::size_t right_stride, std::size_t count, Execution &execution);
Outcome<std::vector<Expression>> exact_cross(
    const std::vector<Expression> &left, const std::vector<Expression> &right, Execution &execution);
Outcome<Expression> unary(Kind kind, Expression value, std::int64_t precision, Execution &execution);
Outcome<Expression> round_result(Expression value, std::int64_t precision, Execution &execution);
Outcome<Expression> make_rational(Expression numerator, Expression denominator, Execution &execution);
Outcome<Expression> make_call(CompoundMetadata metadata, Children arguments, Execution &execution);
struct CircularImage {
    std::optional<Expression> value;
    std::optional<int> sign;
    bool pole = false;
};
std::optional<Number> half_pi_multiple(const Expression &value, Execution &execution);
Outcome<CircularImage> circular_image(Function function, const Expression &argument, Execution &execution);
Outcome<std::optional<Number>> circular_angle_combination(
    Kind kind, const Expression &left, const Expression &right, Execution &execution);
Outcome<std::optional<Expression>> special_function_image(
    Function function, const Expression &argument, Execution &execution);
Outcome<std::optional<Expression>> special_function_image(
    Function function, const Children &arguments, Execution &execution);
Outcome<bool> exact_pi(const Expression &value, Execution &execution);
Outcome<std::size_t> gamma_shift_count(const Number &shift, Execution &execution);
Outcome<std::optional<Expression>> gamma_ratio(
    const Expression &left, const Expression &right, Execution &execution);
Outcome<std::optional<Expression>> circular_product(
    const Expression &left, const Expression &right, Execution &execution);
Outcome<Expression> evaluate_call(Function function, const Children &arguments,
                                  std::int64_t precision, Execution &execution, bool negate_result = false);
Outcome<Expression> evaluate_numeric(Expression value, std::int64_t precision, Execution &execution);
Outcome<Expression> evaluate_real_power(const Number &base, const Number &exponent,
                                        std::int64_t precision, Execution &execution);
Outcome<Expression> checked_compound(Kind kind, Children children,
                                     std::size_t rows, std::size_t cols,
                                     std::int64_t precision, Execution &execution,
                                     CompoundMetadata metadata = Function::Sin);
bool identifier(std::string_view name) noexcept;

} // namespace lmcas::detail
