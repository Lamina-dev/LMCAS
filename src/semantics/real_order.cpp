#include "real_order.hpp"
#include "core/expression_internal.hpp"
#include <lmcas/semantics.hpp>
#include "units/quantity_internal.hpp"
#include "numeric/rounding_internal.hpp"

namespace lmcas::detail {
namespace {
using semantics::Property;
using semantics::Verdict;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

// a + b sqrt(d), with exact rational coefficients and positive nonsquare d.
struct Surd { Number a, b, d; };

class RealOrder {
public:
    explicit RealOrder(Execution &execution) : execution_(execution) {}

    std::optional<int> compare(const Expression &left, const Expression &right) {
        take(execution_.step());
        take(measure(left, execution_));
        take(measure(right, execution_));
        auto a = endpoint(left), b = endpoint(right);
        if (a.numeric && b.numeric)
            return take(numeric_compare(a.value, b.value, context()));
        if (!a.real || !b.real) return std::nullopt;
        if (take(structural_equal(a.value, b.value, execution_))) return 0;
        const auto *an = number(a.value), *bn = number(b.value);
        const bool a_finite = query(a.value, Property::Real) == Verdict::Proven;
        const bool b_finite = query(b.value, Property::Real) == Verdict::Proven;
        if (an && !an->is_finite() && b_finite) return an->is_negative() ? -1 : 1;
        if (bn && !bn->is_finite() && a_finite) return bn->is_negative() ? 1 : -1;
        if (!a_finite || !b_finite) return std::nullopt;
        auto difference = take(binary(Kind::Subtract, a.value, b.value, execution_));
        auto simplified = take(semantics::simplify(difference, context()));
        if (simplified.conditions().empty()) difference = simplified.expression();
        if (const auto *value = take(numeric_real(difference, execution_)))
            return take(numeric_compare(*value, take(make_number(Number::integer(0, execution_), execution_)), context()));
        if (query(difference, Property::Positive) == Verdict::Proven) return 1;
        if (query(difference, Property::Nonnegative) == Verdict::Disproven) return -1;
        if (query(difference, Property::Nonzero) == Verdict::Disproven) return 0;
        const auto identity = take(semantics::equivalent(a.value, b.value, context()));
        if (identity.verdict() == Verdict::Proven && identity.conditions().empty()) return 0;
        return take(enclose_closed_real_sign(difference, execution_));
    }

    std::optional<Expression> certify(const Expression &value) {
        if (const auto *numeric = take(numeric_real(value, execution_))) return *numeric;
        auto surd = parse(value, false);
        if (!surd) return std::nullopt;
        return certificate(std::move(*surd));
    }
    std::optional<int> sign(const Expression &value) {
        auto surd = parse(value, false);
        if (!surd) return std::nullopt;
        return sign(*surd);
    }
    std::optional<Expression> normalize(const Expression &value) {
        if (number(value)) return std::nullopt;
        const bool radical = value.function() == Function::Sqrt && !value.precision();
        auto surd = parse(radical ? take(value.child(0)) : value, false);
        if (!surd) return std::nullopt;
        if (radical) {
            std::optional<Expression> split;
            surd = square_root(std::move(*surd), false, &split);
            if (!surd) return split;
        }
        if (surd->b.is_zero()) return take(make_number(std::move(surd->a), execution_));
        auto root = take(checked_compound(Kind::Call,
            {take(make_number(std::move(surd->d), execution_))}, 0, 0, 0, execution_, Function::Sqrt));
        if (take(surd->b.compare(integer(1), execution_)) != 0)
            root = take(binary(Kind::Multiply, take(make_number(std::move(surd->b), execution_)), std::move(root), execution_));
        if (surd->a.is_zero()) return root;
        return take(binary(Kind::Add, take(make_number(std::move(surd->a), execution_)), std::move(root), execution_));
    }

private:
    struct Endpoint { Expression value; bool real; bool numeric; };
    Context &context() { return execution_.context(); }
    Number integer(std::int64_t value) { return take(Number::integer(value, execution_)); }
    Number add(const Number &a, const Number &b) { return take(Number::add(a, b, execution_)); }
    Number sub(const Number &a, const Number &b) { return take(Number::subtract(a, b, execution_)); }
    Number mul(const Number &a, const Number &b) { return take(Number::multiply(a, b, execution_)); }
    Number div(const Number &a, const Number &b) { return take(Number::divide(a, b, execution_)); }
    Number neg(const Number &a) { return take(a.negate(execution_)); }
    Number copy(const Number &a) { return take(a.exact_value(execution_)); }
    Verdict query(const Expression &value, Property property) {
        return take(semantics::query(value, property, context())).verdict();
    }
    Surd rational(Number value) { return {std::move(value), integer(0), integer(0)}; }
    int sign(const Surd &value) {
        const auto a = value.a.is_zero() ? 0 : value.a.is_negative() ? -1 : 1;
        const auto b = value.b.is_zero() ? 0 : value.b.is_negative() ? -1 : 1;
        if (a == 0) return b;
        if (b == 0 || a == b) return a;
        const auto order = take(mul(value.a, value.a).compare(mul(mul(value.b, value.b), value.d), execution_));
        return order == 0 ? 0 : order > 0 ? a : b;
    }

    Surd reciprocal(const Surd &value) {
        if (value.b.is_zero()) return rational(div(integer(1), value.a));
        auto norm = sub(mul(value.a, value.a), mul(mul(value.b, value.b), value.d));
        if (norm.is_zero()) throw Failure{ErrorCode::Domain, "zero interval endpoint denominator"};
        auto a = div(value.a, norm), b = div(neg(value.b), norm);
        return {std::move(a), std::move(b), copy(value.d)};
    }
    std::optional<Surd> combine(const Surd &left, const Surd &right, Kind kind) {
        if (kind == Kind::Divide) return combine(left, reciprocal(right), Kind::Multiply);
        if (left.b.is_zero() && right.b.is_zero()) {
            if (kind == Kind::Add) return rational(add(left.a, right.a));
            if (kind == Kind::Subtract) return rational(sub(left.a, right.a));
            return rational(mul(left.a, right.a));
        }
        std::optional<Number> aligned;
        if (!left.b.is_zero() && !right.b.is_zero() && take(left.d.compare(right.d, execution_)) != 0) {
            auto scale = take(div(right.d, left.d).exact_square_root(execution_));
            if (!scale) return std::nullopt;
            aligned = mul(right.b, *scale);
        }
        const auto &right_b = aligned ? *aligned : right.b;
        const auto &d = left.b.is_zero() ? right.d : left.d;
        if (kind == Kind::Add || kind == Kind::Subtract) {
            auto a = kind == Kind::Add ? add(left.a, right.a) : sub(left.a, right.a);
            auto b = kind == Kind::Add ? add(left.b, right_b) : sub(left.b, right_b);
            if (b.is_zero()) return rational(std::move(a));
            return Surd{std::move(a), std::move(b), copy(d)};
        }
        auto a = mul(left.a, right.a);
        if (!left.b.is_zero() && !right_b.is_zero()) a = add(a, mul(mul(left.b, right_b), d));
        auto b = add(mul(left.a, right_b), mul(left.b, right.a));
        if (b.is_zero()) return rational(std::move(a));
        return Surd{std::move(a), std::move(b), copy(d)};
    }
    Surd integer_power(Surd base, const Number &exponent) {
        if (base.b.is_zero())
            return rational(take(Number::exact_integer_power(base.a, exponent, execution_)));
        auto count = exponent.is_negative() ? neg(exponent) : copy(exponent);
        if (exponent.is_negative()) base = reciprocal(base);
        auto result = rational(integer(1));
        const auto two = integer(2);
        while (!count.is_zero()) {
            take(execution_.step());
            auto parts = take(Number::integer_divmod(count, two, execution_));
            if (!parts[1].is_zero()) result = std::move(*combine(result, base, Kind::Multiply));
            count = std::move(parts[0]);
            if (!count.is_zero()) base = std::move(*combine(base, base, Kind::Multiply));
        }
        return result;
    }
    std::optional<Surd> square_root(Surd value, bool endpoint, std::optional<Expression> *split = nullptr) {
        if (!value.b.is_zero()) {
            if (sign(value) < 0) {
                if (endpoint) throw Failure{ErrorCode::Domain, "nonreal interval endpoint"};
                return std::nullopt;
            }
            const auto norm = sub(mul(value.a, value.a), mul(mul(value.b, value.b), value.d));
            if (norm.is_negative()) return std::nullopt;
            const auto norm_root = take(norm.exact_square_root(execution_));
            if (!norm_root) return std::nullopt;
            const auto two = integer(2);
            for (const bool subtract : {false, true}) {
                auto square = div(subtract ? sub(value.a, *norm_root) : add(value.a, *norm_root), two);
                if (square.is_negative() || square.is_zero()) continue;
                auto a = take(square.exact_square_root(execution_));
                if (!a) continue;
                auto b = div(value.b, mul(two, *a));
                Surd root{std::move(*a), std::move(b), copy(value.d)};
                if (sign(root) < 0) {
                    root.a = neg(root.a);
                    root.b = neg(root.b);
                }
                return root;
            }
            if (split) {
                // In a larger field, sqrt(u) +/- sqrt(v) still works:
                // u + v = a, 4uv = b^2 d. Keep u >= v on the minus branch.
                const auto root = [&](Number twice) {
                    auto part = take(make_number(div(twice, two), execution_));
                    return take(make_call(Function::Sqrt, {std::move(part)}, execution_));
                };
                *split = take(binary(value.b.is_negative() ? Kind::Subtract : Kind::Add,
                    root(add(value.a, *norm_root)), root(sub(value.a, *norm_root)), execution_));
            }
            return std::nullopt;
        }
        if (value.a.is_negative()) {
            if (endpoint) throw Failure{ErrorCode::Domain, "nonreal interval endpoint"};
            return std::nullopt;
        }
        auto root = take(value.a.exact_square_root(execution_));
        if (root) return rational(std::move(*root));
        return Surd{integer(0), integer(1), std::move(value.a)};
    }
    std::optional<Surd> binary_operation(Kind kind, Surd &a, const Surd &b, bool endpoint) {
        if (kind == Kind::Power) {
            if (!b.b.is_zero()) return std::nullopt;
            if (b.a.is_integer()) return integer_power(std::move(a), b.a);
            if (take(b.a.compare(div(integer(1), integer(2)), execution_)) == 0)
                return square_root(std::move(a), endpoint);
            return std::nullopt;
        }
        return combine(a, b, kind);
    }
    std::optional<Surd> parse(const Expression &value, bool endpoint = true) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        struct Frame {
            Expression value;
            std::optional<Surd> left;
        };
        struct Depth {
            Execution &execution;
            std::size_t count = 0;
            ~Depth() { while (count) leave(); }
            void enter() { take(execution.enter()); ++count; }
            void leave() { execution.leave(); --count; }
        } depth{execution_};
        std::vector<Frame> parents;
        auto current = value;
        for (;;) {
            take(execution_.step());
            // Approximate arithmetic must retain its own rounding boundaries.
            if (current.precision()) return std::nullopt;
            std::optional<Surd> result;
            if (const auto *n = number(current)) {
                if (!n->is_finite()) return std::nullopt;
                result = rational(copy(*n));
            } else {
                const auto kind = current.kind();
                if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
                    kind != Kind::Divide && kind != Kind::Negate && kind != Kind::Power &&
                    !(kind == Kind::Call && current.function() == Function::Sqrt)) return std::nullopt;
                auto child = take(current.child(0));
                depth.enter();
                parents.push_back({std::move(current), std::nullopt});
                current = std::move(child);
                continue;
            }
            while (!parents.empty()) {
                depth.leave();
                auto &parent = parents.back();
                const auto kind = parent.value.kind();
                if (kind != Kind::Negate && kind != Kind::Call && !parent.left) {
                    parent.left = std::move(result);
                    current = take(parent.value.child(1));
                    depth.enter();
                    break;
                }
                if (kind == Kind::Negate) {
                    result->a = neg(result->a);
                    result->b = neg(result->b);
                } else if (kind == Kind::Call) {
                    result = square_root(std::move(*result), endpoint);
                } else {
                    result = binary_operation(kind, *parent.left, *result, endpoint);
                }
                if (!result) return std::nullopt;
                parents.pop_back();
            }
            if (parents.empty()) return result;
        }
    }
    Expression certificate(Surd value) {
        if (value.b.is_zero()) return take(make_number(std::move(value.a), execution_));
        auto constant = sub(mul(value.a, value.a), mul(mul(value.b, value.b), value.d));
        auto linear = mul(integer(-2), value.a);
        std::vector<Expression> coefficients;
        take(execution_.nodes(4));
        coefficients.reserve(3);
        coefficients.push_back(take(make_number(std::move(constant), execution_)));
        coefficients.push_back(take(make_number(std::move(linear), execution_)));
        coefficients.push_back(take(make_number(Number::integer(1, execution_), execution_)));
        auto root = take(AlgebraicRoot::create(std::move(coefficients), value.b.is_negative() ? 0 : 1, execution_));
        return take(make_compound(Kind::AlgebraicRoot, {}, 0, 0, 0, execution_, std::move(root)));
    }
    Endpoint endpoint(const Expression &original) {
        auto domain = query(original, Property::ExtendedReal);
        if (domain == Verdict::Disproven) throw Failure{ErrorCode::Domain, "nonreal interval endpoint"};
        if (const auto *value = take(numeric_real(original, execution_))) return {*value, true, true};
        auto simplified = take(semantics::simplify(original, context()));
        auto value = simplified.conditions().empty() ? simplified.expression() : original;
        if (const auto *numeric = take(numeric_real(value, execution_))) return {*numeric, true, true};
        domain = query(value, Property::ExtendedReal);
        if (domain == Verdict::Disproven) throw Failure{ErrorCode::Domain, "nonreal interval endpoint"};
        auto surd = parse(value);
        if (surd) return {certificate(std::move(*surd)), true, true};
        return {std::move(value), domain == Verdict::Proven, false};
    }
    Execution &execution_;
};
} // namespace

Outcome<std::optional<int>> compare_real_values(const Expression &left,
    const Expression &right, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<int>> {
        try {
            if (left.quantity() || right.quantity()) {
                auto a = units::dimension_of(left, execution.context());
                if (!a) return a.error();
                auto b = units::dimension_of(right, execution.context());
                if (!b) return b.error();
                if (!a.value() || !b.value()) return std::optional<int>{};
                auto dimension = units::compare(*a.value(), *b.value(), execution.context());
                if (!dimension) return dimension.error();
                if (dimension.value() != 0)
                    return Failure{ErrorCode::Domain, "ordering requires equal dimensions"};
                auto x = quantity_comparison_value(left, execution.context());
                if (!x) return x.error();
                auto y = quantity_comparison_value(right, execution.context());
                if (!y) return y.error();
                return RealOrder(execution).compare(x.value(), y.value());
            }
            return RealOrder(execution).compare(left, right);
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::optional<Expression>> certify_real_value(const Expression &value, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try { return RealOrder(execution).certify(value); }
        catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::optional<int>> certify_real_sign(const Expression &value, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<int>> {
        try { return RealOrder(execution).sign(value); }
        catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::optional<Expression>> normalize_real_value(const Expression &value, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try { return RealOrder(execution).normalize(value); }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::detail
