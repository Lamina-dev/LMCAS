#include "core/expression_internal.hpp"
#include "calculus/limits/internal.hpp"
#include "rounding_internal.hpp"
#include "elliptic_internal.hpp"
#include "units/quantity_internal.hpp"
#include "semantics/internal.hpp"
#include "semantics/piecewise_internal.hpp"
#include "core/remainder_internal.hpp"
#include <lmcas/calculus.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/summation.hpp>
#include <algorithm>

namespace lmcas::detail {

Outcome<Expression> evaluate_real_power(const Number &base, const Number &exponent,
                                        std::int64_t precision, Execution &execution) {
    auto result = base.real_power(exponent, precision, execution);
    if (!result) return result.error();
    if (result.value()[1].is_zero())
        return make_number(std::move(result.value()[0]), execution);
    return make_complex(std::move(result), execution);
}

namespace {
template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

struct Directed {
    Execution &work;
    std::int64_t precision;

    Number integer(std::int64_t n) const { return take(Number::integer(n, work)); }
    Number round(const Number &x) const { return take(x.approximate(precision, work)); }
    Number add(const Number &x, const Number &y) const { return take(Number::add(x, y, work, precision)); }
    Number sub(const Number &x, const Number &y) const { return take(Number::subtract(x, y, work)); }
    Number mul(const Number &x, const Number &y) const { return take(Number::multiply(x, y, work, precision)); }
    Number div(const Number &x, const Number &y) const { return take(Number::divide(x, y, work)); }
    Number eval(Function f, const Number &x) const { return take(x.evaluate(f, precision, work)); }
    Number root(const Number &x) const { return eval(Function::Sqrt, x); }
    int compare(const Number &x, const Number &y) const { return take(x.compare(y, work)); }
};

using Pair = std::array<Number, 2>;
struct UnresolvedPath {};
struct RefinePath {};

class Elliptic {
    Directed down, up;
    Number zero, one, two, four;

    // RC(x,y) for positive arguments (DLMF 19.2). Both arguments have
    // already been rounded opposite to the requested direction.
    Number rc(const Number &x, const Number &y, Directed out, Directed in) const {
        const auto order = out.compare(x, y);
        if (!order) return out.div(one, in.root(x));
        const auto &a = order > 0 ? x : y, &b = order > 0 ? y : x;
        const auto t = out.root(out.div(out.sub(a, b), b));
        return out.div(out.eval(order > 0 ? Function::Asinh : Function::Atan, t), in.root(in.sub(a, b)));
    }

    struct Symmetric {
        Number rf;
        std::optional<Number> rj_over_three;
    };

    // RF and RJ decrease in every argument. Carry two independent directed
    // duplications; in each, roots and shifted arguments round opposite to
    // the positive contributions to the integral. RD is RJ with p = z.
    Symmetric carlson(Number x, Number y, Number z, std::optional<Number> p,
                      Directed out, Directed in) const {
        auto sum = out.integer(0), scale = out.round(one);
        for (std::int64_t step = 0;; ++step) {
            const auto less = [&](const Number *a, const Number *b) { return out.compare(*a, *b) < 0; };
            const auto extremes = std::minmax({&x, &y, &z, p ? &*p : &z}, less);
            const auto &a = *extremes.second;
            if (step > out.precision / (step + 1) &&
                up.compare(up.mul(up.integer(8), up.sub(a, *extremes.first)), a) <= 0) {
                // Expand about the largest argument: u_i = 1 - x_i/a.
                // prod (1-u_i*t)^(-b_i) = sum c_k*t^k, with weights
                // (1/2,1/2,1/2) for RF and an extra 1 for RJ.
                const auto offset = [&](const Number &v) { return out.div(out.sub(a, v), a); };
                const auto u = offset(x), v = offset(y), w = offset(z);
                const auto r = p ? offset(*p) : out.integer(0);
                auto qx = out.integer(0), qy = out.integer(0), qz = out.integer(0);
                auto cf = out.round(one), rf = out.round(one);
                auto cj = out.round(one), rj = out.div(cj, out.integer(3));
                for (std::int64_t k = 1;; ++k) {
                    // Logarithmic differentiation gives k*c_k = sum b_i*q_i,
                    // q_i <- u_i*(q_i+c_{k-1}). The extra simple factor
                    // for RJ amounts to a geometric convolution with RF.
                    qx = out.mul(u, out.add(qx, cf));
                    qy = out.mul(v, out.add(qy, cf));
                    qz = out.mul(w, out.add(qz, cf));
                    cf = out.div(out.add(out.add(qx, qy), qz), out.integer(2 * k));
                    rf = out.add(rf, out.div(cf, out.integer(2 * k + 1)));
                    if (p) {
                        cj = out.add(cf, out.mul(r, cj));
                        rj = out.add(rj, out.div(cj, out.integer(2 * k + 3)));
                    }
                    if (!down.compare(down.add(one, p ? cj : cf), one)) {
                        // c_{k+1}/c_k <= max(u_i)*(k+sum b_i)/(k+1)
                        // <= 5/16, so c_k bounds the entire omitted tail.
                        if (&out.work == &up.work) {
                            rf = out.add(rf, cf);
                            if (p) rj = out.add(rj, cj);
                        }
                        const auto root = in.root(a);
                        Symmetric result{out.div(rf, root), std::nullopt};
                        if (p) result.rj_over_three = out.add(sum, out.div(out.mul(scale, rj), in.mul(a, root)));
                        return result;
                    }
                }
            }
            const auto sx = in.root(x), sy = in.root(y), sz = in.root(z);
            const auto xy = in.mul(sx, sy), s = in.add(sx, sy);
            const auto lambda = in.add(xy, in.mul(sz, s));
            if (p) {
                const auto shifted = in.add(*p, lambda);
                const auto term = [&] {
                    if (!in.compare(*p, z)) return out.div(one, in.mul(sz, shifted));
                    const auto alpha = in.add(in.mul(*p, in.add(s, sz)), in.mul(xy, sz));
                    return rc(in.mul(alpha, alpha), in.mul(*p, in.mul(shifted, shifted)), out, in);
                }();
                sum = out.add(sum, out.mul(scale, term));
                scale = out.div(scale, four);
                p = in.div(shifted, four);
            }
            x = in.div(in.add(x, lambda), four);
            y = in.div(in.add(y, lambda), four);
            z = in.div(in.add(z, lambda), four);
        }
    }

    Pair negate(Pair value) const {
        return {take(value[1].negate(down.work)), take(value[0].negate(up.work))};
    }

    // Only the first factor may change sign.
    Pair product(const Pair &a, const Pair &positive) const {
        return {down.mul(a[0], positive[a[0].is_negative() ? 1 : 0]),
                up.mul(a[1], positive[a[1].is_negative() ? 0 : 1])};
    }

    Pair partial(Function function, const Pair &s, const Pair &c, const Number &m_lo,
                 const Number &m_hi, const Number &n_lo, const Number &n_hi) const {
        const Pair s2{down.mul(s[0], s[0]), up.mul(s[1], s[1])};
        const Pair c2{down.mul(c[0], c[0]), up.mul(c[1], c[1])};
        const auto complement = [&](const Number &lo, const Number &hi) {
            // Around a quarter period, 1-m + m*cos^2 avoids loss at m=1.
            const auto endpoint = [&](const Number &v, int i, Directed out, Directed in) {
                if (!v.is_negative() && down.compare(s2[0], c2[1]) > 0)
                    return out.add(out.sub(one, v), out.mul(v, c2[i]));
                return out.sub(one, in.mul(v, s2[v.is_negative() ? i : 1 - i]));
            };
            Pair result{endpoint(hi, 0, down, up), endpoint(lo, 1, up, down)};
            if (down.compare(result[0], zero) <= 0) {
                if (up.compare(endpoint(hi, 1, up, down), zero) <= 0) throw UnresolvedPath{};
                throw RefinePath{};
            }
            return result;
        };
        auto y = complement(m_lo, m_hi);
        const bool second = function == Function::EllipticEIncomplete;
        const bool third = function == Function::EllipticPi && (!n_lo.is_zero() || !n_hi.is_zero());
        std::optional<Pair> p;
        if (third) p = complement(n_lo, n_hi);
        const auto bound = [&](int i, Directed out, Directed in) {
            std::optional<Number> pole;
            if (second) pole = in.round(one);
            if (third) pole = std::move((*p)[i]);
            return carlson(in.round(c2[i]), std::move(y[i]), in.round(one), std::move(pole), out, in);
        };
        auto lower = bound(1, down, up), upper = bound(0, up, down);
        if (second || third) {
            const Pair factor = second ? Pair{take(m_hi.negate(down.work)), take(m_lo.negate(up.work))} :
                                         Pair{down.round(n_lo), up.round(n_hi)};
            const auto correction = product(product(factor, s2),
                Pair{std::move(*lower.rj_over_three), std::move(*upper.rj_over_three)});
            lower.rf = down.add(lower.rf, correction[0]);
            upper.rf = up.add(upper.rf, correction[1]);
        }
        if (lower.rf.is_negative()) lower.rf = down.integer(0);
        return {down.mul(s[0], lower.rf), up.mul(s[1], upper.rf)};
    }

    Pair amplitude(Function function, const Number &phi, const Number &m_lo, const Number &m_hi,
                   const Number &n_lo, const Number &n_hi) const {
        if (phi.is_zero() || (m_lo.is_zero() && m_hi.is_zero() && n_lo.is_zero() && n_hi.is_zero()))
            return {take(phi.exact_value(down.work)), take(phi.exact_value(up.work))};
        auto s = Pair{down.eval(Function::Sin, phi), up.eval(Function::Sin, phi)};
        auto c = Pair{down.eval(Function::Cos, phi), up.eval(Function::Cos, phi)};
        const bool reverse = (s[0].is_negative() != phi.is_negative()) != c[0].is_negative();
        if (s[0].is_negative()) s = negate(std::move(s));
        if (c[0].is_negative()) c = negate(std::move(c));
        const auto angle = phi.is_negative() ? take(phi.negate(down.work)) : take(phi.exact_value(down.work));
        // On (0,2) the cosine sign decides whether the path crossed pi/2.
        const bool crossed = down.compare(angle, two) >= 0 || c[0].is_zero() || reverse;
        if (crossed && (down.compare(m_hi, one) >= 0 || down.compare(n_hi, one) >= 0))
            throw UnresolvedPath{};
        auto result = partial(function, s, c, m_lo, m_hi, n_lo, n_hi);
        if (crossed) {
            const auto full = partial(function, Pair{down.integer(1), up.integer(1)},
                Pair{down.integer(0), up.integer(0)}, m_lo, m_hi, n_lo, n_hi);
            // Use the trigonometric kernels for argument reduction. Count
            // periods on the grid furthest from a rounding discontinuity.
            const auto count = [&](Directed out, Directed in) {
                auto ratio = out.div(angle, in.eval(Function::Acos, in.integer(-1)));
                Function image = Function::Floor;
                if (down.compare(c[0], s[1]) >= 0)
                    ratio = out.add(ratio, out.div(one, two));
                else if (reverse) image = Function::Ceil;
                return out.mul(two, take(ratio.integer_image(image, out.work)));
            };
            if (reverse) result = negate(std::move(result));
            result[0] = down.add(down.mul(count(down, up), full[0]), result[0]);
            result[1] = up.add(up.mul(count(up, down), full[1]), result[1]);
        }
        if (phi.is_negative()) return negate(std::move(result));
        return result;
    }

public:
    Elliptic(std::int64_t precision, Execution &lower, Execution &upper)
        : down{lower, precision}, up{upper, precision}, zero(down.integer(0)), one(down.integer(1)),
          two(down.integer(2)), four(down.integer(4)) {}

    Pair enclose(Function function, const Number &phi_lo, const Number &phi_hi,
                 const Number &m_lo, const Number &m_hi, const Number &n_lo, const Number &n_hi) const {
        auto result = amplitude(function, phi_lo, m_lo, m_hi, n_lo, n_hi);
        if (down.compare(phi_lo, phi_hi))
            result[1] = std::move(amplitude(function, phi_hi, m_lo, m_hi, n_lo, n_hi)[1]);
        return {take(result[0].exact_value(down.work)), take(result[1].exact_value(up.work))};
    }
};

Outcome<Expression> evaluate_complex_call(Function function, const NumericParts &parts,
    std::int64_t precision, Execution &execution, bool negative = false) {
    auto result = Number::evaluate_complex(function, *parts.real, *parts.imaginary, precision, execution, negative);
    if (!result) return result.error();
    if (function == Function::Abs || function == Function::RealPart ||
        function == Function::ImagPart || function == Function::Arg)
        return make_number(std::move(result.value()[0]), execution);
    return make_complex(std::move(result), execution);
}

bool discrete_function(Function function) noexcept {
    return function == Function::Sign || function == Function::Floor ||
        function == Function::Ceil || function == Function::Round;
}

bool real_only_numerical(Function function) noexcept {
    return discrete_function(function) || function == Function::LogGamma;
}

Outcome<Expression> finish_image(Expression value, std::int64_t precision, Execution &execution, bool negative) {
    if (const auto *input = number(value))
        return make_number(input->approximate(precision, execution, negative), execution);
    if (negative) {
        auto negated = unary(Kind::Negate, std::move(value), 0, execution);
        if (!negated) return negated.error();
        value = std::move(negated).value();
    }
    return round_result(std::move(value), precision, execution);
}

Outcome<std::optional<Expression>> rounded_numeric_call(
    const Expression &value, std::int64_t precision, Execution &execution) {
    const bool negative = value.kind() == Kind::Negate;
    const auto &operand = negative ? compound(*ExpressionAccess::get(value))->children[0] : value;
    if (operand.kind() != Kind::Call || !operand.function() || operand.function() == Function::Log)
        return std::optional<Expression>{};
    const auto &arguments = compound(*ExpressionAccess::get(operand))->children;
    if (operand.function() == Function::Remainder) {
        auto result = evaluate_call(Function::Remainder, arguments, precision, execution, negative);
        if (!result) return result.error();
        return std::optional<Expression>(std::move(result).value());
    }
    for (const auto &argument : arguments) {
        auto input = numeric_parts(argument, execution);
        if (!input) return input.error();
        if (!input.value().real) return std::optional<Expression>{};
    }
    auto result = evaluate_call(*operand.function(), arguments, precision, execution, negative);
    if (!result) return result.error();
    auto numeric = numeric_parts(result.value(), execution);
    if (!numeric) return numeric.error();
    return numeric.value().real ? std::optional<Expression>(std::move(result).value()) : std::optional<Expression>{};
}
} // namespace

Outcome<std::optional<std::array<Number, 2>>> enclose_elliptic(Function function,
    const Number &phi_lo, const Number &phi_hi, const Number &m_lo, const Number &m_hi,
    const Number &n_lo, const Number &n_hi, std::int64_t precision, Execution &down, Execution &up) {
    try {
        for (;;) {
            try {
                return std::optional<Pair>(Elliptic(precision, down, up).enclose(
                    function, phi_lo, phi_hi, m_lo, m_hi, n_lo, n_hi));
            } catch (const RefinePath &) {
                // The endpoints are rational. Resolve cancellation at the
                // worst corner before declaring the whole path unsupported.
                if (precision > std::numeric_limits<std::int64_t>::max() / 2 ||
                    !down.decimal_context(precision * 2))
                    return Failure{ErrorCode::ResourceLimit, "elliptic path precision exhausted"};
                precision *= 2;
            }
        }
    } catch (const UnresolvedPath &) { return std::optional<Pair>{}; }
    catch (const Failure &failure) { return failure; }
}

Outcome<Expression> evaluate_numeric(Expression value, std::int64_t precision, Execution &execution) {
    const auto *node = ExpressionAccess::get(value);
    if (!node) return Failure{ErrorCode::InvalidArgument, "moved-from expression"};
    if (node->kind == Kind::Number || node->kind == Kind::Symbol) return value;
    if (node->kind == Kind::Primitive) return value;
    if (node->kind == Kind::Piecewise) {
        Recursion recursion(execution);
        if (!recursion) return recursion.error();
        auto selected = select_piecewise(value, execution);
        if (!selected) return selected.error();
        if (!selected.value()) return value;
        return evaluate_numeric(compound(*node)->children[*selected.value()], precision, execution);
    }
    if (node->kind == Kind::NaryAdd || node->kind == Kind::NaryMultiply) {
        Recursion recursion(execution);
        if (!recursion) return recursion.error();
        const auto working = value.precision() ? value.precision() : precision;
        auto children = map_children(compound(*node)->children, [&](const Expression &child) {
            return evaluate_numeric(child, working, execution);
        });
        if (!children) return children.error();
        return evaluate_nary(node->kind, std::move(children).value(), execution);
    }
    if ((!node->shape || node->shape->kind != ShapeKind::Scalar) && node->kind != Kind::Derivative) {
        if (node->kind == Kind::Vector || node->kind == Kind::Matrix || node->kind == Kind::Tensor ||
            (node->shape && (node->shape->kind == ShapeKind::Set || node->shape->kind == ShapeKind::Proposition)))
            return value;
        auto simplified = semantics::simplify(value, execution.context());
        if (!simplified) return simplified.error();
        if (simplified.value().kind() == semantics::ResultKind::Value)
            return simplified.value().expression();
        return value;
    }
    if (const auto *root = algebraic(value)) return root->approximate(precision, execution);
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    // Participating precision belongs to this operation before an outer operation rounds its result.
    if (value.precision()) precision = value.precision();
    if (is_binding(node->kind)) {
        const auto *facts = semantics::detail::ScopedFacts::current(execution.context());
        if (facts && facts->structural()) return value;
        if (node->kind == Kind::Transform) {
            auto result = semantics::simplify(value, execution.context());
            if (!result) return result.error();
            if (result.value().kind() == semantics::ResultKind::Value &&
                !same_structure(value, result.value().expression()))
                return evaluate_numeric(result.value().expression(), precision, execution);
            return value;
        }
        auto result = node->kind == Kind::Integral ? calculus::integrate(value, execution.context()) :
            node->kind == Kind::Limit ? limit_value(value, execution.context()) :
            node->kind == Kind::Summation ? analysis::sum(value, execution.context()) :
            node->kind == Kind::Product ? analysis::product(value, execution.context()) :
            calculus::differentiate(value, execution.context());
        if (!result) return result.error();
        if (result.value().kind() == semantics::ResultKind::Value)
            return evaluate_numeric(result.value().expression(), precision, execution);
        return value;
    }
    const auto &data = *compound(*node);
    if (node->kind == Kind::Quantity) {
        auto coefficient = evaluate_numeric(data.children[0], precision, execution);
        if (!coefficient) return coefficient.error();
        if (same_structure(coefficient.value(), data.children[0])) return value;
        return checked_compound(Kind::Quantity, {std::move(coefficient).value()}, 0, 0, 0, execution, data.metadata);
    }
    if (node->kind == Kind::Call) {
        if (const auto *builtin = std::get_if<Function>(&data.metadata))
            return evaluate_call(*builtin, data.children, precision, execution);
        std::vector<Expression> arguments;
        for (std::size_t i = 0; i < data.children.size(); ++i) {
            auto checked = execution.step();
            if (!checked) return checked.error();
            auto argument = evaluate_numeric(data.children[i], precision, execution);
            if (!argument) return argument.error();
            if (arguments.empty() && !same_structure(argument.value(), data.children[i])) {
                arguments.reserve(data.children.size());
                for (std::size_t j = 0; j < i; ++j) arguments.push_back(data.children[j]);
                arguments.push_back(std::move(argument).value());
            } else if (!arguments.empty()) arguments.push_back(std::move(argument).value());
        }
        if (arguments.empty()) return value;
        return make_call(data.metadata, std::move(arguments), execution);
    }
    if (node->kind == Kind::Approximate)
        return unary(Kind::Approximate, data.children[0], data.precision, execution);
    if (node->kind == Kind::RoundResult) {
        if (execution.stepwise())
            return lmcas::round_result(data.children[0], data.precision, execution.context());
        return round_result(data.children[0], data.precision, execution);
    }
    if (node->kind == Kind::Multiply && !node->has_approximation && number(data.children[0]) &&
        data.children[1].function() == Function::Sqrt) {
        const auto &root = compound(*ExpressionAccess::get(data.children[1]))->children[0];
        auto pi = exact_pi(root, execution);
        if (!pi) return pi.error();
        if (pi.value()) return round_result(std::move(value), precision, execution);
    }
    auto left = evaluate_numeric(data.children[0], precision, execution);
    if (!left) return left.error();
    if (node->kind == Kind::Negate) {
        if (same_structure(left.value(), data.children[0]) && !number(left.value()) &&
            left.value().kind() != Kind::Complex && !left.value().quantity()) return value;
        return unary(Kind::Negate, std::move(left).value(), 0, execution);
    }
    auto right = evaluate_numeric(data.children[1], precision, execution);
    if (!right) return right.error();
    if (node->kind == Kind::Power) {
        const auto *base = number(left.value()), *exponent = number(right.value());
        if (base && exponent) {
            const auto participating = std::max(base->precision(), exponent->precision());
            return evaluate_real_power(*base, *exponent, participating ? participating : precision, execution);
        }
    }
    const bool unchanged = same_structure(left.value(), data.children[0]) &&
                           same_structure(right.value(), data.children[1]);
    if (node->kind == Kind::Complex)
        return unchanged ? Outcome<Expression>(std::move(value)) :
            checked_compound(Kind::Complex, {std::move(left).value(), std::move(right).value()}, 0, 0, 0, execution);
    if (left.value().quantity() || right.value().quantity())
        return quantity_binary(node->kind, left.value(), right.value(), execution.context());
    if (unchanged && ((left.value().kind() != Kind::Number && left.value().kind() != Kind::Complex) ||
                      (right.value().kind() != Kind::Number && right.value().kind() != Kind::Complex))) return value;
    return binary(node->kind, std::move(left).value(), std::move(right).value(), execution);
}

Outcome<Expression> evaluate_call(Function function, const Children &arguments,
                                  std::int64_t precision, Execution &execution, bool negate_result) {
    auto arity = check_function_arity(function, arguments.size());
    if (!arity) return arity.error();
    auto policy = execution.decimal_context(precision);
    if (!policy) return policy.error();
    for (const auto &argument : arguments) {
        auto checked = measure(argument, execution);
        if (!checked) return checked.error();
        const auto shape = argument.shape();
        if (shape && shape->kind != ShapeKind::Scalar)
            return Failure{ErrorCode::InvalidArgument, "registered function requires scalar arguments"};
    }
    if (function == Function::Remainder) {
        auto result = detail::remainder(arguments[0], arguments[1], execution, true);
        if (!result) return result.error();
        if (result.value().function() != Function::Remainder) {
            if (!negate_result && number(result.value()) && result.value().precision() == precision)
                return result;
            return finish_image(std::move(result).value(), precision, execution, negate_result);
        }
        if (negate_result) result = unary(Kind::Negate, std::move(result).value(), 0, execution);
        if (!result) return result.error();
        return checked_compound(Kind::Approximate, {std::move(result).value()}, 0, 0, precision, execution);
    }
    if (arguments.size() == 1) {
        if (function == Function::Sqrt && arguments[0].function() == Function::Acos) {
            auto pi = exact_pi(arguments[0], execution);
            if (!pi) return pi.error();
            if (pi.value()) {
                auto root = make_call(function, {arguments[0]}, execution);
                if (!root) return root.error();
                return finish_image(std::move(root).value(), precision, execution, negate_result);
            }
        }
        auto circular = circular_image(function, arguments[0], execution);
        if (!circular) return circular.error();
        if (circular.value().pole) return Failure{ErrorCode::Domain, "circular function has a pole"};
        if (circular.value().value)
            return finish_image(std::move(*circular.value().value), precision, execution, negate_result);
    }
    if (!discrete_function(function) || arguments[0].precision() == 0) {
        auto image = special_function_image(function, arguments, execution);
        if (!image) return image.error();
        if (image.value()) return finish_image(std::move(*image.value()), precision, execution, negate_result);
    }
    bool quantity = false, changed = false;
    auto evaluated = map_children(arguments, [&](const Expression &argument) -> Outcome<Expression> {
        auto input = evaluate_numeric(argument, precision, execution);
        if (!input) return input.error();
        quantity = quantity || input.value().quantity();
        changed = changed || !same_structure(input.value(), argument);
        return input;
    });
    if (!evaluated) return evaluated.error();
    const auto &inputs = evaluated.value();
    if (quantity) {
        auto call = make_call(function, std::move(evaluated).value(), execution);
        if (!call) return call.error();
        if (negate_result) call = unary(Kind::Negate, std::move(call).value(), 0, execution);
        if (!call) return call.error();
        return unary(Kind::Approximate, std::move(call).value(), precision, execution);
    }
    if (changed && (!discrete_function(function) || inputs[0].precision() == 0)) {
        auto image = special_function_image(function, inputs, execution);
        if (!image) return image.error();
        if (image.value()) return finish_image(std::move(*image.value()), precision, execution, negate_result);
    }
    if (function == Function::Beta || function == Function::Atan2) {
        const auto *left = number(inputs[0]), *right = number(inputs[1]);
        if (left && right && left->is_finite() && right->is_finite() &&
            (function == Function::Atan2 ||
             (!left->is_negative() && !left->is_zero() && !right->is_negative() && !right->is_zero())))
            return make_number(Number::evaluate_binary(function, *left, *right,
                precision, execution, negate_result), execution);
    } else if (function == Function::Log || (function == Function::Log10 && execution.stepwise())) {
        std::optional<Number> ten;
        if (function == Function::Log10) {
            auto base = Number::integer(10, execution);
            if (!base) return base.error();
            ten.emplace(std::move(base).value());
        }
        const auto *base = ten ? &*ten : number(inputs[1]);
        auto value = numeric_parts(inputs[0], execution);
        if (!value) return value.error();
        if (base && base->is_finite() && !base->is_negative() && !base->is_zero() &&
            value.value().real && value.value().real->is_finite()) {
            auto one = Number::integer(1, execution);
            if (!one) return one.error();
            auto order = base->compare(one.value(), execution);
            if (!order) return order.error();
            if (order.value() != 0) {
                const auto *argument = number(inputs[0]);
                if (!execution.stepwise() && argument && !argument->is_negative() && !argument->is_zero()) {
                    auto call = checked_compound(Kind::Call, {inputs[0], inputs[1]}, 0, 0, 0, execution, function);
                    if (!call) return call.error();
                    if (negate_result) call = unary(Kind::Negate, std::move(call).value(), 0, execution);
                    if (!call) return call.error();
                    auto rounded = round_closed_real(call.value(), precision, execution);
                    if (!rounded) return rounded.error();
                    if (rounded.value()) return std::move(*rounded.value());
                    return checked_compound(Kind::RoundResult, {std::move(call).value()}, 0, 0, precision, execution);
                }
                auto numerator = evaluate_call(Function::Ln, {inputs[0]}, precision, execution);
                if (!numerator) return numerator.error();
                auto denominator = make_number(base->evaluate(Function::Ln, precision, execution), execution);
                if (!denominator) return denominator.error();
                auto result = binary(Kind::Divide, std::move(numerator).value(),
                    std::move(denominator).value(), execution);
                if (!result || !negate_result) return result;
                return unary(Kind::Negate, std::move(result).value(), 0, execution);
            }
        }
    } else if (inputs.size() == 1 && function != Function::Max && function != Function::Min &&
               function != Function::Factorial) {
        const auto evaluate_real = [&](const Number &input) -> Outcome<std::optional<Expression>> {
            if (input.is_finite() && function == Function::LogGamma && (input.is_negative() || input.is_zero()))
                return std::optional<Expression>{};
            auto complex = input.requires_complex(function, execution);
            if (!complex) return complex.error();
            const bool principal = complex.value() || (input.is_finite() &&
                (function == Function::LambertWMinusOne || (input.is_negative() && function == Function::LambertW)));
            auto result = [&]() -> Outcome<Expression> {
                if (!principal)
                    return make_number(input.evaluate(function, precision, execution, negate_result), execution);
                auto parts = input.evaluate_principal(function, precision, execution, negate_result);
                if (!parts) return parts.error();
                if (!complex.value() && parts.value()[1].is_zero())
                    return make_number(std::move(parts.value()[0]), execution);
                return make_complex(std::move(parts), execution);
            }();
            if (!result) return result.error();
            return std::optional<Expression>(std::move(result).value());
        };
        if (const auto *real = number(inputs[0])) {
            auto result = evaluate_real(*real);
            if (!result) return result.error();
            if (result.value()) return std::move(*result.value());
        } else {
            auto parts = numeric_parts(inputs[0], execution);
            if (!parts) return parts.error();
            if (parts.value().real && parts.value().imaginary) {
                if (real_only_numerical(function) && parts.value().imaginary->is_zero()) {
                    auto result = evaluate_real(*parts.value().real);
                    if (!result) return result.error();
                    if (result.value()) return std::move(*result.value());
                } else if (!real_only_numerical(function)) {
                    return evaluate_complex_call(function, parts.value(), precision, execution, negate_result);
                }
            }
        }
    }
    auto call = checked_compound(Kind::Call, std::move(evaluated).value(), 0, 0, 0, execution, function);
    if (!call) return call.error();
    if (negate_result) call = unary(Kind::Negate, std::move(call).value(), 0, execution);
    if (!call) return call.error();
    if (function == Function::BesselJ || function == Function::EllipticF ||
        function == Function::EllipticEIncomplete || function == Function::EllipticPi) {
        auto rounded = round_closed_real(call.value(), precision, execution);
        if (!rounded) return rounded.error();
        if (rounded.value()) return std::move(*rounded.value());
    }
    return checked_compound(Kind::Approximate, {std::move(call).value()}, 0, 0, precision, execution);
}

Outcome<Expression> round_result(Expression value, std::int64_t precision, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    auto checked = measure(value, execution);
    if (!checked) return checked.error();
    auto policy = execution.decimal_context(precision);
    if (!policy) return policy.error();
    if (const auto *input = number(value))
        return make_number(input->approximate(precision, execution), execution);
    if (const auto *root = algebraic(value)) return root->approximate(precision, execution);
    if (value.kind() == Kind::Power) {
        const auto &operands = compound(*ExpressionAccess::get(value))->children;
        const auto *base = number(operands[0]), *exponent = number(operands[1]);
        if (base && exponent && base->is_finite() && exponent->is_finite() && !exponent->is_integer())
            return evaluate_real_power(*base, *exponent, precision, execution);
    }
    auto direct = rounded_numeric_call(value, precision, execution);
    if (!direct) return direct.error();
    if (direct.value()) return std::move(*direct.value());
    // A first pass can avoid expanding exact powers. Leave identities that
    // straddle a rounding boundary to the symbolic reducer before refining.
    const auto &node = *ExpressionAccess::get(value);
    if (!node.has_symbol && !node.has_pending_operation && !node.has_approximation &&
        node.shape && node.shape->kind == ShapeKind::Scalar && node.kind != Kind::Complex) {
        auto enclosed = round_closed_real(value, precision, execution, true);
        if (!enclosed) return enclosed.error();
        if (enclosed.value()) return std::move(*enclosed.value());
        enclosed = round_closed_complex(value, precision, execution, true);
        if (!enclosed) return enclosed.error();
        if (enclosed.value()) return std::move(*enclosed.value());
    }
    auto simplified = semantics::simplify(value, execution.context());
    if (!simplified) return simplified.error();
    if (simplified.value().kind() == semantics::ResultKind::Value &&
        !same_structure(value, simplified.value().expression())) {
        value = simplified.value().expression();
        direct = rounded_numeric_call(value, precision, execution);
        if (!direct) return direct.error();
        if (direct.value()) return std::move(*direct.value());
    }
    if (value.quantity()) {
        const auto &data = *compound(*ExpressionAccess::get(value));
        auto coefficient = round_result(data.children[0], precision, execution);
        if (!coefficient) return coefficient.error();
        return checked_compound(Kind::Quantity, {std::move(coefficient).value()}, 0, 0, 0, execution, data.metadata);
    }
    auto parts = numeric_parts(value, execution);
    if (!parts) return parts.error();
    if (parts.value().real)
        return unary(Kind::Approximate, std::move(value), precision, execution);
    const auto shape = value.shape();
    if (value.kind() == Kind::Complex) {
        auto enclosed = round_closed_complex(value, precision, execution);
        if (!enclosed) return enclosed.error();
        if (enclosed.value()) return std::move(*enclosed.value());
    }
    if (value.kind() == Kind::Complex || value.kind() == Kind::Matrix ||
        value.kind() == Kind::Vector || value.kind() == Kind::Tensor || (shape && shape->kind == ShapeKind::Set)) {
        std::vector<Expression> children;
        children.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            auto child = value.child(i);
            if (!child) return child.error();
            auto result = round_result(std::move(child).value(), precision, execution);
            if (!result) return result.error();
            children.push_back(std::move(result).value());
        }
        return checked_compound(value.kind(), std::move(children), shape->rows, shape->cols, 0,
                                execution, compound(*ExpressionAccess::get(value))->metadata);
    }
    auto rounded = round_closed_real(value, precision, execution);
    if (!rounded) return rounded.error();
    if (rounded.value()) return std::move(*rounded.value());
    rounded = round_closed_complex(value, precision, execution);
    if (!rounded) return rounded.error();
    if (rounded.value()) return std::move(*rounded.value());
    return checked_compound(Kind::RoundResult, {std::move(value)}, 0, 0, precision, execution);
}
} // namespace lmcas::detail
