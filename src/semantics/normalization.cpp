#include "reasoning.hpp"
#include "numeric/rounding_internal.hpp"

namespace lmcas::semantics::detail {

namespace {
bool sum_kind(Kind kind) {
    return kind == Kind::Add || kind == Kind::Subtract || kind == Kind::NaryAdd;
}
bool product_kind(Kind kind) {
    return kind == Kind::Multiply || kind == Kind::NaryMultiply;
}

struct ScalarNormalization {
    Execution &execution;
    Normalization mode;
    // A nested associative prefix is not a normal form outside its group.
    std::unordered_map<const lmcas::detail::Node *, Expression> normalized[2];

    Expression reduce(const Expression &value, bool defer);
    Expression normalize_child(const Expression &value, bool defer) {
        using lmcas::detail::ExpressionAccess;
        if (!value.child_count() || !ExpressionAccess::shared(value)) return reduce(value, defer);
        auto &cache = normalized[defer];
        const auto *node = ExpressionAccess::get(value);
        const auto found = cache.find(node);
        if (found != cache.end()) {
            take(execution.step());
            return found->second;
        }
        auto result = reduce(value, defer);
        cache.emplace(node, result);
        return result;
    }
};

Expression ScalarNormalization::reduce(const Expression &value, bool defer) {
    using lmcas::detail::ExpressionAccess;
    const auto &node = *ExpressionAccess::get(value);
    const auto kind = node.kind;
    const bool sum = sum_kind(kind), product = product_kind(kind);
    if (node.has_approximation || node.has_quantity || !(node.shape == Shape{}) ||
        (!sum && !product && kind != Kind::Divide && kind != Kind::Power &&
         kind != Kind::Negate && kind != Kind::Call)) return value;

    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    const auto &data = *lmcas::detail::compound(node);
    if (kind == Kind::Power && data.children[0].function() == Function::Sqrt &&
        node.intrinsically_finite && number_is(data.children[1], 2, execution))
        return normalize_child(take(data.children[0].child(0)), false);
    const bool nary = kind == Kind::NaryAdd || kind == Kind::NaryMultiply;
    if (nary) take(execution.terms(data.children.size()));
    bool changed = false, closed = true;
    auto children = take(lmcas::detail::map_children(data.children,
        [&](const Expression &child) -> Outcome<Expression> {
            // Collect a whole associative group once, not each prefix of it.
            const bool nested = node.intrinsically_finite &&
                ((sum && sum_kind(child.kind())) || (product && product_kind(child.kind())));
            auto result = normalize_child(child, nested);
            changed |= ExpressionAccess::get(result) != ExpressionAccess::get(child);
            if (nary && closed) closed = take(lmcas::detail::numeric_parts(result, execution)).real != nullptr;
            return result;
        }));
    if (kind == Kind::Call) {
        const auto function = value.function();
        const bool reduce_call = changed || mode == Normalization::Ordinary;
        if (function == Function::Log10 || (function == Function::Log && reduce_call)) {
            auto image = take(lmcas::detail::exact_log_image(children[0],
                function == Function::Log ? &children[1] : nullptr, execution));
            if (image) return std::move(*image);
        }
        if (reduce_call) {
            if (function == Function::Sqrt) {
                if (auto root = numeric_sqrt(children[0], execution)) return std::move(*root);
                if (auto root = product_sqrt(children[0], execution)) return std::move(*root);
            }
            if ((function == Function::Ln && children[0].function() == Function::Exp) ||
                (function == Function::Exp && children[0].function() == Function::Ln)) {
                const auto x = take(children[0].child(0));
                const auto proof = function == Function::Ln ? take(query(x, Property::Real, execution.context())) :
                    take(query(children[0], Property::Finite, execution.context()));
                if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return x;
            }
        }
        return changed ? take(lmcas::detail::make_call(data.metadata, std::move(children), execution)) : value;
    }
    if (kind == Kind::Negate) {
        if (children[0].kind() == Kind::Negate) return take(children[0].child(0));
        if (changed || lmcas::detail::number(children[0]))
            return take(lmcas::detail::unary(kind, children[0], 0, execution));
        return value;
    }
    if (nary) {
        if (children.size() == 1) return children[0];
        if (closed) return take(lmcas::detail::evaluate_nary(kind, std::move(children), execution));
    } else {
        const auto &a = children[0], &b = children[1];
        if (kind == Kind::Power) {
            if (number_is(b, 1, execution)) return a;
            const auto *exponent = lmcas::detail::number(b);
            if (exponent && exponent->is_finite() && !exponent->is_integer()) {
                if (lmcas::detail::number(a) && !exponent->is_negative() &&
                    number_is(take(add(b, b, execution.context())), 1, execution))
                    if (auto root = numeric_sqrt(a, execution)) return std::move(*root);
                return changed ? take(lmcas::detail::binary(kind, a, b, execution)) : value;
            }
        }
        if (take(lmcas::detail::numeric_parts(a, execution)).real &&
            take(lmcas::detail::numeric_parts(b, execution)).real)
            return take(lmcas::detail::binary(kind, a, b, execution));
        if (kind == Kind::Divide || kind == Kind::Power) {
            if (kind == Kind::Divide && number_is(b, 1, execution)) return a;
            // Collection can expose a common scale that two independent
            // numerical enclosures cannot cancel at an exact rounding boundary.
            if (kind == Kind::Divide && mode == Normalization::AfterRewrite &&
                (product_kind(a.kind()) || product_kind(b.kind()) || a.function() == Function::Ln ||
                 a.kind() == Kind::Negate || a.kind() == Kind::Divide)) {
                if (auto ratio = Reasoning(execution.context()).exact_quotient(a, b)) return std::move(*ratio);
            }
            return changed ? take(lmcas::detail::binary(kind, a, b, execution)) : value;
        }
        if (node.intrinsically_finite) {
            if (sum && number_is(b, 0, execution)) return a;
            if (kind == Kind::Add && number_is(a, 0, execution)) return b;
            if (product) {
                if (number_is(a, 1, execution) || number_is(b, 0, execution)) return b;
                if (number_is(b, 1, execution) || number_is(a, 0, execution)) return a;
                if (a.function() == Function::Sqrt && take(lmcas::detail::structural_equal(a, b, execution)))
                    return take(a.child(0));
            }
            const auto compound_term = [&](Kind operand) {
                return product_kind(operand) || operand == Kind::Divide || operand == Kind::Negate ||
                    (sum ? sum_kind(operand) : operand == Kind::Power);
            };
            if (!compound_term(a.kind()) && !compound_term(b.kind())) {
                if (!defer && take(lmcas::detail::structural_equal(a, b, execution))) {
                    if (kind == Kind::Subtract) return take(integer(0, execution.context()));
                    auto two = take(integer(2, execution.context()));
                    return sum ? take(multiply(std::move(two), a, execution.context())) :
                        take(power(a, std::move(two), execution.context()));
                }
                defer = true;
            }
        }
    }
    auto result = changed ? take(lmcas::detail::checked_compound(kind, std::move(children), 0, 0, 0, execution)) : value;
    if (defer || !ExpressionAccess::get(result)->intrinsically_finite) return result;
    return take(detail::collect_terms(result, execution.context()));
}
} // namespace

std::optional<Expression> Reasoning::exact_quotient(const Expression &a, const Expression &b) {
    if (auto ratio = proportional(a, b); ratio && is(a, Property::Finite) &&
        is(b, Property::Finite) && is(b, Property::Nonzero))
        return take(lmcas::detail::make_number(std::move(*ratio), execution_));

    const auto x = scale_basis(a);
    if (x.function() != Function::Ln) return {};
    const auto y = scale_basis(b);
    if (y.function() != Function::Ln) return {};
    const auto base = take(y.child(0));
    if (number_is(base, 1)) return {};
    auto log = take(lmcas::detail::exact_log_image(take(x.child(0)), &base, execution_));
    if (!log) return {};
    auto left = proportional(a, x), right = proportional(b, y);
    if (!left || !right || right->is_zero()) return {};
    auto scale = take(lmcas::detail::make_number(Number::divide(*left, *right, execution_), execution_));
    return take(multiply(std::move(scale), std::move(*log), context()));
}

Expression normalize_scalar(const Expression &value, Execution &execution,
                            Normalization mode) {
    return ScalarNormalization{execution, mode, {}}.reduce(value, false);
}

} // namespace lmcas::semantics::detail
