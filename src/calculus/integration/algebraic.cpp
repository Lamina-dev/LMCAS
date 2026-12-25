#include "algebraic.hpp"
#include "algebra/rational_projection.hpp"
#include "algebra/root_isolation.hpp"

#include <lmcas/algebra.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>

#include <algorithm>
#include <numeric>

namespace lmcas::calculus::primitive_detail {
namespace {
using Kind = ExpressionKind;
using semantics::Property;
using algebra::CoefficientDomain;
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::Fraction;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::RationalProjection;
constexpr auto rational = CoefficientDomain::Rational;

struct Radical {
    Expression value;
    Expression base;
    numbers::RationalParts power;
};

// Keep the constant field exact. All rational powers of the same base use
// the positive determination, including when the common index is odd.
void collect(RealPrimitiveWork &work, const Expression &value, const Expression &x,
    std::vector<Radical> &roots) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.quantity() || value.precision()) throw Unsupported{};
    switch (value.kind()) {
    case Kind::Number: return;
    case Kind::Symbol:
        if (!same_structure(value, x)) throw Unsupported{};
        return;
    case Kind::Call: case Kind::Power: {
        const bool quadratic = value.function() == Function::RootOf && value.child_count() == 3;
        const bool square = quadratic || value.function() == Function::Sqrt;
        if (!square) {
            if (value.kind() != Kind::Power) throw Unsupported{};
            const auto exponent = take(value.child(1));
            const auto number = exponent.number_properties();
            if (!number || !number->finite || exponent.precision() || exponent.quantity()) throw Unsupported{};
            if (number->integer) return collect(work, take(value.child(0)), x, roots);
        }
        for (const auto &root : roots)
            if (take(detail::structural_equal(root.value, value, work.execution()))) return;
        auto base = take(value.child(0));
        if (quadratic) {
            const auto linear = take(value.child(2));
            base = take(subtract(take(multiply(linear, linear, work.context())),
                take(multiply(take(integer(4, work.context())), take(value.child(1)), work.context())), work.context()));
        }
        const auto count = roots.size();
        collect(work, base, x, roots);
        if (roots.size() != count) throw Unsupported{};
        take(work.execution().terms(roots.size() + 1));
        roots.push_back({value, base, square ? numbers::RationalParts{work.one(), take(integer(2, work.context()))} :
            take(numbers::rational_parts(take(value.child(1)), work.context()))});
        return;
    }
    case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
    case Kind::NaryAdd: case Kind::NaryMultiply: case Kind::Negate: break;
    default: throw Unsupported{};
    }
    for (std::size_t i = 0; i < value.child_count(); ++i) collect(work, take(value.child(i)), x, roots);
}

// Products of independent square roots still belong to a quadratic
// subfield. Keep every original positivity premise before combining them.
struct QuadraticProduct {
    Expression coefficient;
    Expression radicand;
};

QuadraticProduct quadratic_product(RealPrimitiveWork &work, const Expression &value,
    const std::vector<Radical> &roots) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    const auto kind = value.kind();
    auto &context = work.context();
    if (kind == Kind::Multiply || kind == Kind::NaryMultiply || kind == Kind::Divide) {
        auto result = quadratic_product(work, take(value.child(0)), roots);
        for (std::size_t i = 1; i < value.child_count(); ++i) {
            auto factor = quadratic_product(work, take(value.child(i)), roots);
            if (kind == Kind::Divide)
                factor.coefficient = take(divide(work.one(),
                    take(multiply(factor.coefficient, factor.radicand, context)), context));
            result.coefficient = take(multiply(result.coefficient, factor.coefficient, context));
            result.radicand = take(multiply(result.radicand, factor.radicand, context));
        }
        return result;
    }
    if (kind == Kind::Negate) {
        auto result = quadratic_product(work, take(value.child(0)), roots);
        result.coefficient = take(negate(result.coefficient, context));
        return result;
    }
    for (const auto &root : roots) {
        if (!take(detail::structural_equal(root.value, value, work.execution()))) continue;
        const auto exponent = take(divide(take(subtract(root.power.numerator, work.one(), context)),
            root.power.denominator, context));
        return {work.is_zero(exponent) ? work.one() : take(power(root.base, exponent, context)), root.base};
    }
    return {value, work.one()};
}

struct BasisElement {
    Coefficients divisor; // B = Y^j / divisor
    Coefficients h;       // B' = B L/H
    Coefficients l;
    std::size_t weight;   // index times the growth exponent of B at infinity
};

struct Reduction {
    Fraction exact;
    Fraction residual;
};

// A Hermite remainder on Y^2 = P is (a + bx + cx^2 + sum z/(x-p)) dx/Y.
// Build each real component separately: a square root valid on one component
// must not become an unconditional premise of the other one.
class Legendre {
public:
    Legendre(PolynomialWork &p, const Expression &x)
        : p_(p), context_(p.context()), x_(x), zero_(p.zero()), one_(p.one()),
          two_(take(integer(2, context_))), four_(take(integer(4, context_))) {}

    Expression integrate(const Coefficients &h, const Expression &leading, const Fraction &residual) {
        auto division = p_.division(p_.copy(residual.numerator), residual.denominator, false, rational);
        auto &a = division.quotient;
        a.resize(3, zero_);
        const auto &d = residual.denominator;
        const bool negative = leading.number_properties()->signbit;
        if (h.size() == 5 && (d.size() == 1 || (d.size() == 3 && division.remainder.size() == 1))) {
            if (auto result = biquadratic(h, leading, a, d, division.remainder)) return *result;
        }
        std::vector<Pole> poles;
        if (d.size() > 1) {
            const auto roots = real_roots(d);
            if (roots.size() + 1 != d.size()) throw Unsupported{};
            const auto derivative = p_.differentiated(d);
            for (const auto &r : roots)
                poles.push_back({r, div(p_.evaluated(division.remainder, r), p_.evaluated(derivative, r))});
        }
        if (h.size() == 4)
            return cubic(x_, h, leading, negative, real_roots(h), a[0], a[1], poles);

        // x = r + 1/u sends a branch point to infinity. For
        // C(u) = u^4 P(r+1/u), d(sqrt(C)/u) removes the double pole at 0.
        auto roots = real_roots(h);
        if (roots.empty()) {
            if (!poles.empty() || negative) throw Unsupported{};
            return positive_quartic(h, leading, a);
        }
        const auto r = roots.front();
        roots.erase(roots.begin());
        for (auto &v : roots) v = div(one_, sub(v, r));
        std::reverse(roots.begin(), roots.end());
        const auto u = div(one_, sub(x_, r));
        const auto c1 = add(h[3], mul(four_, r));
        const auto c2 = add(h[2], mul(r, add(mul(take(integer(3, context_)), h[3]),
            mul(take(integer(6, context_)), r))));
        const auto c3 = p_.evaluated(p_.differentiated(h), r);
        auto constant = p_.evaluated(a, r);
        for (auto &pole : poles) {
            const auto gap = sub(pole.point, r);
            constant = sub(constant, div(pole.residue, gap));
            pole = {div(one_, gap), neg(div(pole.residue, square(gap)))};
        }
        const auto residue = sub(a[1], mul(a[2], div(h[3], two_)));
        if (!p_.is_zero(residue)) poles.push_back({zero_, residue});
        const auto linear = div(mul(a[2], c3), two_);
        const Coefficients transformed{div(one_, c3), div(c1, c3), div(c2, c3), one_};
        auto result = neg(cubic(u, transformed, mul(leading, c3), !negative, std::move(roots),
            constant, linear, poles));
        if (!p_.is_zero(a[2])) {
            const auto y = root(mul(leading, p_.output(h)));
            result = add(result, div(mul(a[2], mul(u, y)), leading));
        }
        return result;
    }

private:
    struct Pole { Expression point, residue; };

    Coefficients real_roots(const Coefficients &h) {
        auto roots = take(algebra::ordered_real_roots(p_.output(h), x_, {}, context_));
        if (!roots || !roots->conditions.empty()) throw Unsupported{};
        return std::move(roots->values);
    }

    Expression add(const Expression &a, const Expression &b) {
        if (PrimitiveParts::zero(a)) return b;
        if (PrimitiveParts::zero(b)) return a;
        return take(lmcas::add(a, b, context_));
    }
    Expression neg(const Expression &a) { return take(negate(a, context_)); }
    Expression sub(const Expression &a, const Expression &b) {
        return PrimitiveParts::zero(b) ? a : take(subtract(a, b, context_));
    }
    Expression mul(const Expression &a, const Expression &b) {
        if (PrimitiveParts::zero(a) || PrimitiveParts::zero(b)) return zero_;
        if (same_structure(a, one_)) return b;
        if (same_structure(b, one_)) return a;
        return take(multiply(a, b, context_));
    }
    Expression div(const Expression &a, const Expression &b) {
        if (PrimitiveParts::zero(a) || same_structure(b, one_)) return a;
        return take(divide(a, b, context_));
    }
    Expression square(const Expression &a) { return take(power(a, two_, context_)); }
    Expression call(Function f, const Expression &a) { return take(apply(f, a, context_)); }
    Expression root(const Expression &a) {
        auto result = call(Function::Sqrt, a);
        return a.number_properties() ? p_.normal(std::move(result)) : result;
    }
    Expression first(const Expression &phi, const Expression &m) {
        return take(apply(Function::EllipticF, {phi, m}, context_));
    }
    Expression second(const Expression &phi, const Expression &m) {
        return take(apply(Function::EllipticEIncomplete, {phi, m}, context_));
    }
    Expression third(const Expression &n, const Expression &phi, const Expression &m) {
        return take(apply(Function::EllipticPi, {n, phi, m}, context_));
    }

    // Beyond an interior pole, start from the nearer outer endpoint.
    // Neither branch invokes a principal value.
    Expression third_on_chart(const Expression &n, const Expression &z, const Expression &phi, const Expression &m) {
        const auto pi = third(n, phi, m);
        if (n.number_properties() && take(numeric_compare(n, one_, context_)) < 0) return pi;
        const auto complement = sub(one_, m);
        const auto t = square(z);
        const auto other = third(div(n, sub(n, one_)), call(Function::Asin, root(sub(one_, t))),
            neg(div(m, complement)));
        const auto before = take(relations::relation(RelationOp::Less, mul(n, t), one_, context_));
        const auto after = div(mul(call(Function::Sign, z), other), mul(sub(n, one_), root(complement)));
        return take(piecewise({{pi, before}}, after, context_));
    }

    // w = scale tan^2(phi/2), Q = w^2 + (2-4m) scale w + scale^2.
    // Integrate (a+bw) dw/sqrt(w Q); y = sqrt(Q), t = sqrt(w).
    Expression moments(const Expression &phi, const Expression &m, const Expression &scale,
        const Expression &t, const Expression &w, const Expression &y, const Expression &a, const Expression &b) {
        auto result = mul(add(a, mul(b, scale)), first(phi, m));
        if (!PrimitiveParts::zero(b)) {
            const auto correction = div(mul(root(scale), mul(t, y)), add(w, scale));
            result = add(result, mul(mul(two_, b), sub(correction, mul(scale, second(phi, m)))));
        }
        return div(result, root(scale));
    }

    std::optional<Expression> biquadratic(const Coefficients &h, const Expression &leading,
        const Coefficients &a, const Coefficients &d, const Coefficients &remainder) {
        const auto center = neg(div(h[3], four_));
        if (!p_.is_zero(p_.evaluated(p_.differentiated(h), center))) return {};
        const auto c = p_.evaluated(h, center);
        const bool negative = leading.number_properties()->signbit;
        if (p_.is_zero(c) || c.number_properties()->signbit != negative) return {};
        const auto b = add(h[2], mul(center, mul(div(take(integer(3, context_)), two_), h[3])));
        const auto discriminant = sub(square(b), mul(four_, c));
        const auto t = sub(x_, center);
        const auto constant = p_.evaluated(a, center);
        const auto shift = add(a[1], mul(two_, mul(center, a[2])));
        if (!negative && (!b.number_properties()->signbit || discriminant.number_properties()->signbit)) {
            // Without real branch points use a smooth half-angle chart.
            if (d.size() != 1) return {};
            const auto scale = root(c);
            const auto phi = mul(two_, call(Function::Atan, div(t, root(scale))));
            const auto m = div(sub(two_, div(b, scale)), four_);
            const auto y = root(p_.output(h));
            auto result = moments(phi, m, scale, t, square(t), y, constant, a[2]);
            if (!p_.is_zero(shift)) {
                const auto argument = add(add(square(t), div(b, two_)), y);
                result = add(result, mul(shift, call(Function::Ln, argument)));
            }
            return div(result, mul(two_, root(leading)));
        }

        // t^4 + b t^2 + c = (rho - t^2)(sigma - t^2).
        // The reciprocal sine chart covers both rays with signed amplitude.
        if (!p_.is_zero(shift) || (d.size() == 3 && !p_.is_zero(add(d[1], mul(two_, center))))) return {};
        const auto delta = root(discriminant);
        const auto rho = div(sub(negative ? delta : neg(delta), b), two_);
        const auto sigma = div(c, rho);
        const auto m = div(rho, sigma);
        const auto chart = [&](bool ray) {
            const auto z = ray ? div(root(sigma), t) : div(t, root(rho));
            const auto phi = call(Function::Asin, z);
            const auto f = first(phi, m);
            auto value = mul(constant, f);
            if (!p_.is_zero(a[2])) {
                auto moment = sub(f, second(phi, m));
                if (ray) {
                    const auto y = root(mul(sub(one_, square(z)), sub(one_, mul(m, square(z)))));
                    moment = sub(moment, div(y, z));
                }
                value = add(value, mul(mul(a[2], sigma), moment));
            }
            if (d.size() == 3) {
                const auto q = p_.evaluated(d, center);
                if (p_.is_zero(q)) throw Unsupported{};
                const auto n = neg(ray ? div(q, sigma) : div(rho, q));
                const auto pi = third_on_chart(n, z, phi, m);
                value = add(value, mul(div(remainder.front(), q), ray ? sub(f, pi) : pi));
            }
            return ray ? neg(value) : value;
        };
        auto result = chart(false);
        if (!negative) {
            const auto oval = take(relations::relation(RelationOp::Less, square(t), rho, context_));
            result = take(piecewise({{result, oval}}, chart(true), context_));
        }
        return div(result, root(mul(leading, sigma)));
    }

    // Write the depressed quartic as A B with A=(t-a)^2+d^2,
    // B=(t+a)^2+f^2. The positive root of the resolvent is k=4a^2.
    Expression positive_quartic(const Coefficients &h, const Expression &leading, const Coefficients &a) {
        const auto center = neg(div(h[3], four_));
        if (!p_.is_zero(add(a[1], mul(two_, mul(center, a[2]))))) throw Unsupported{};
        const auto p = add(h[2], mul(center, mul(div(take(integer(3, context_)), two_), h[3])));
        const auto q = p_.evaluated(p_.differentiated(h), center);
        const auto r = p_.evaluated(h, center);
        const auto roots = real_roots({neg(square(q)), sub(square(p), mul(four_, r)), mul(two_, p), one_});
        if (roots.empty()) throw Unsupported{};
        const auto &k = roots.back();
        const auto width = root(k), half = div(width, two_);
        const auto mean = add(div(p, two_), div(k, four_));
        const auto difference = div(q, mul(two_, width));
        const auto d = root(add(mean, difference)), f = root(sub(mean, difference));
        const auto t = sub(x_, center);
        const auto left = sub(t, half), right = add(t, half);
        const auto phase = add(call(Function::Atan, div(left, d)), call(Function::Atan, div(right, f)));
        // (d B + f A)^2/(A B) = 4df + ((f-d)cos(phase) + 2a sin(phase))^2.
        const auto phi = add(phase, call(Function::Atan, div(sub(f, d), width)));
        const auto df = mul(d, f);
        const auto m = neg(div(add(k, square(sub(f, d))), mul(four_, df)));
        const auto base = div(first(phi, m), mul(two_, root(df)));
        auto result = mul(p_.evaluated(a, center), base);
        if (!p_.is_zero(a[2])) {
            // d[(t-a)sqrt(B/A)+(t+a)sqrt(A/B)] supplies the second moment.
            const auto ratio = root(div(add(square(right), square(f)), add(square(left), square(d))));
            const auto correction = div(add(mul(left, ratio), div(right, ratio)), two_);
            const auto moment = add(mul(add(div(k, four_), df), base),
                sub(correction, mul(root(df), second(phi, m))));
            result = add(result, mul(a[2], moment));
        }
        return div(result, root(leading));
    }

    Expression cubic(const Expression &x, const Coefficients &h, const Expression &leading, bool negative,
        Coefficients roots, const Expression &a, const Expression &b, const std::vector<Pole> &poles) {
        if (roots.size() != 1 && roots.size() != 3) throw Unsupported{};
        if (negative) std::reverse(roots.begin(), roots.end());
        const auto orient = [&](const Expression &v) { return negative ? neg(v) : v; };
        const auto &r = roots.front();
        const auto w = orient(sub(x, r));
        const auto constant = add(a, mul(b, r)), linear = orient(b);
        const auto scale = root(orient(leading));
        if (roots.size() == 1) {
            const auto slope = orient(add(h[2], mul(take(integer(3, context_)), r)));
            const auto norm = p_.evaluated(p_.differentiated(h), r);
            const auto radius = root(norm);
            const auto m = div(sub(two_, div(slope, radius)), four_);
            const auto t = root(w);
            const auto phi = mul(two_, call(Function::Atan, div(t, root(radius))));
            const auto y = root(add(mul(w, add(w, slope)), norm));
            auto result = moments(phi, m, radius, t, w, y, constant, linear);
            for (const auto &pole : poles) {
                const auto distance = orient(sub(r, pole.point));
                const auto outside = take(semantics::query(distance, Property::Positive, context_));
                if (!outside.conditions().empty() || outside.verdict() != semantics::Verdict::Proven)
                    throw Unsupported{};
                const auto unit = take(semantics::query(sub(square(distance), norm), Property::Nonzero, context_));
                if (!unit.conditions().empty() || unit.verdict() == semantics::Verdict::Undetermined)
                    throw Unsupported{};
                // 1/(tan^2(phi/2)+q) splits into a third-kind
                // differential and a rational differential in sin(phi)/D.
                const auto q = div(distance, radius);
                const auto n = neg(div(square(sub(q, one_)), mul(four_, q)));
                const auto sine = call(Function::Sin, phi);
                const auto v = div(sine, root(sub(one_, mul(m, square(sine)))));
                const auto k = root(sub(m, n));
                auto term = div(call(Function::Atan, mul(k, v)), mul(mul(two_, q), k));
                if (unit.verdict() == semantics::Verdict::Disproven)
                    term = add(term, div(first(phi, m), two_));
                else {
                    const auto pi = mul(div(add(q, one_), mul(two_, q)), third(n, phi, m));
                    term = add(term, div(sub(first(phi, m), pi), sub(q, one_)));
                }
                result = add(result, mul(orient(pole.residue), div(term, mul(radius, root(radius)))));
            }
            return orient(div(result, scale));
        }

        // With three real roots, w lies in (0,d) or (e,infinity).
        // sin^2(phi) is w/d on the oval and e/w on the ray.
        const auto d = orient(sub(roots[1], r)), e = orient(sub(roots[2], r));
        const auto m = div(d, e);
        const auto chart = [&](bool ray) {
            const auto t = ray ? div(e, w) : div(w, d);
            const auto phi = call(Function::Asin, root(t));
            const auto f = first(phi, m);
            auto value = mul(constant, f);
            if (!PrimitiveParts::zero(linear)) {
                auto moment = sub(f, second(phi, m));
                if (ray) moment = sub(moment, root(div(mul(sub(one_, t), sub(one_, mul(m, t))), t)));
                value = add(value, mul(mul(linear, e), moment));
            }
            for (const auto &pole : poles) {
                const auto gap = orient(sub(pole.point, r));
                const auto n = ray ? div(gap, e) : div(d, gap);
                const auto pi = third_on_chart(n, root(t), phi, m);
                const auto term = ray ? sub(pi, f) : neg(pi);
                value = add(value, mul(div(orient(pole.residue), gap), term));
            }
            return ray ? neg(value) : value;
        };
        const auto oval = take(relations::relation(RelationOp::Less, w, e, context_));
        const auto result = take(piecewise({{chart(false), oval}}, chart(true), context_));
        return orient(div(mul(two_, result), mul(scale, root(e))));
    }

    PolynomialWork &p_;
    Context &context_;
    Expression x_, zero_, one_, two_, four_;
};

class CyclicField : private RationalProjection {
public:
    CyclicField(RealPrimitiveWork &work, const Expression &x)
        : RationalProjection(x, work.context()), primitive_(work), p_(work_) {}

    std::optional<AlgebraicIntegral> reduce(const Expression &value, const std::vector<Radical> &roots,
        IntegralGoal goal) {
        const auto &base = roots.front().base;
        const auto y = take(detail::fresh_variable("algebraic", {&value, &variable_}, execution_));
        auto index = p_.one();
        auto fraction = reduced(input(base));
        for (const auto &root : roots) {
            const auto &argument = root.base;
            if (!same_structure(base, argument)) {
                const auto other = input(argument);
                if (!p_.combined(p_.convolution(other.numerator, fraction.denominator),
                    p_.convolution(other.denominator, fraction.numerator), true).empty()) throw Unsupported{};
            }
            index = take(numbers::lcm(index, root.power.denominator, p_.context()));
        }
        if (fraction.numerator.empty() || !positive_chart(fraction)) throw Unsupported{};
        n_ = p_.exponent_size(index);
        p_.storage(p_.sum(n_, 1));
        // For a rational radicand A/C, Y = C (A/C)^(1/n) is integral.
        const auto c = p_.output(fraction.denominator);
        auto polynomial = p_.convolution(fraction.numerator, powered(std::move(fraction.denominator), n_ - 1));
        if (polynomial.size() < 2 || (goal == IntegralGoal::Primitive && roots.front().value.function() != Function::RootOf &&
            (polynomial.size() == 2 || (n_ == 2 && polynomial.size() == 3)))) throw Unsupported{};
        auto common = n_;
        p_.square_free_factors(p_.copy(polynomial), [&](Coefficients factor, std::size_t m) {
            common = std::gcd(common, m);
            factors_.emplace_back(std::move(factor), m);
        });
        // The finite valuations generate Z/n, so Y^n-P is irreducible even
        // over C(x). Otherwise a character projection need not be unique.
        if (common != 1) throw Unsupported{};
        const auto radicand = p_.output(polynomial);
        const auto components = project(value, roots, index, y, c, radicand);
        primitive_.require(base, Property::Positive);
        const auto root = n_ == 2 ? take(apply(Function::Sqrt, base, p_.context())) :
            take(power(base, take(divide(p_.one(), index, p_.context())), p_.context()));
        const auto generator = product(c, root);
        auto answer = p_.zero(), remainder = p_.zero();
        bool complete = true;
        bool trace = !components.empty() && !p_.is_zero(components.front());
        for (std::size_t j = 1; j < components.size(); ++j) {
            if (p_.is_zero(components[j])) continue;
            const auto b = basis(j);
            auto coefficient = input(components[j]);
            coefficient.numerator = p_.convolution(coefficient.numerator, b.divisor);
            auto result = hermite(b, std::move(coefficient));
            const auto element = quotient(j == 1 ? generator : take(power(generator, number(j), p_.context())),
                p_.output(b.divisor));
            auto candidate = product(element, expression(result.exact));
            if (!result.residual.numerator.empty()) {
                const auto &a = result.residual.numerator;
                const auto &d = result.residual.denominator;
                const bool holomorphic = d.size() == 1 &&
                    b.weight < p_.product(n_, b.h.size() - 1 - a.size());
                const bool obstruction = d.size() == 1 && (holomorphic || zero_residue(b, a));
                if (obstruction && goal == IntegralGoal::Elementary) {
                    // A nontrivial character of an elementary integral would
                    // itself be elementary. With all residues zero the logarithmic
                    // part vanishes; the Hermite remainder cannot be exact.
                    return AlgebraicObstruction{radicand, n_, j, element, std::move(candidate),
                        quotient(product(element, p_.output(a)), p_.output(b.h)), holomorphic, {}};
                }
                auto log = !obstruction && j == n_ - j ? logarithm(b, result.residual, element, polynomial.back(),
                    components.front(), trace) : std::nullopt;
                if (!log) {
                    if (!obstruction && complete) {
                        auto integral = pullback(components, polynomial, y, generator);
                        if (!integral && trace) integral = norm_logarithm(components, polynomial, generator);
                        if (integral)
                            return PrimitiveParts{std::move(*integral), p_.zero(), true, PrimitiveForm::Preserve};
                    }
                    if (goal == IntegralGoal::Elementary) {
                        complete = false;
                        continue;
                    }
                    if (d.size() != 1) primitive_.require(p_.output(d), Property::Nonzero);
                    const auto part = elliptic(b, j, c, polynomial.back(), result.residual);
                    if (part) candidate = p_.is_zero(candidate) ? *part : take(add(candidate, *part, p_.context()));
                    else remainder = sum(remainder, quotient(product(element, p_.output(a)),
                        p_.output(p_.convolution(b.h, d))));
                } else candidate = sum(candidate, *log);
            }
            answer = sum(answer, candidate);
        }
        if (!complete) return {};
        if (trace) {
            auto part = rational_primitive(primitive_, components.front(), variable_);
            if (!part || !primitive_.is_zero(part->remainder)) return {};
            answer = sum(answer, part->primitive);
        }
        if (!PrimitiveParts::zero(remainder) && p_.is_zero(answer)) return {};
        return PrimitiveParts{std::move(answer), std::move(remainder), true, PrimitiveForm::Preserve};
    }

private:
    std::optional<Expression> elliptic(const BasisElement &b, std::size_t j, const Expression &c,
        const Expression &leading, const Fraction &residual) {
        if (j != n_ - j || (b.h.size() != 4 && b.h.size() != 5)) return {};
        try {
            auto part = Legendre(p_, variable_).integrate(b.h, leading, residual);
            // B^2 = leading H, but B = C^j root^j/divisor can be
            // negative. The sign is locally constant on the real chart.
            auto scale = leading;
            if (b.divisor.size() != 1 || (j % 2 && !same_structure(c, p_.one()))) {
                const auto sign = take(apply(Function::Sign,
                    product(j % 2 ? c : p_.one(), p_.output(b.divisor)), p_.context()));
                scale = product(scale, sign);
            }
            return same_structure(scale, p_.one()) ? part : take(multiply(scale, part, p_.context()));
        } catch (const Unsupported &) {
            return {};
        }
    }
    Expression number(std::size_t k) { return take(numbers::from_unsigned(k, p_.context())); }
    Expression sum(const Expression &a, const Expression &b) {
        if (p_.is_zero(a)) return b;
        if (p_.is_zero(b)) return a;
        return primitive_.arithmetic(Kind::Add, a, b);
    }
    Expression product(const Expression &a, const Expression &b) {
        return primitive_.arithmetic(Kind::Multiply, a, b);
    }
    Expression quotient(const Expression &a, const Expression &b) {
        return primitive_.arithmetic(Kind::Divide, a, b);
    }
    Expression expression(const Fraction &f) {
        if (f.denominator.size() == 1) return p_.output(f.numerator);
        const auto denominator = p_.output(f.denominator);
        primitive_.require(denominator, Property::Nonzero);
        return quotient(p_.output(f.numerator), denominator);
    }
    Coefficients exact(Coefficients a, const Coefficients &b) {
        auto division = p_.division(std::move(a), b, false, rational);
        if (!division.remainder.empty())
            throw Failure{ErrorCode::InternalInvariant, "nonexact algebraic reduction"};
        return std::move(division.quotient);
    }
    Fraction reduced(Fraction value) {
        if (value.denominator.empty()) throw Unsupported{};
        if (value.numerator.empty()) return {{}, one()};
        p_.cancel_common(value.numerator, value.denominator, rational);
        const auto scale = value.denominator.back();
        if (!take(numeric_equal(scale, p_.one(), p_.context()))) {
            value.numerator = p_.scale_divide(std::move(value.numerator), scale, rational);
            value.denominator = p_.scale_divide(std::move(value.denominator), scale, rational);
        }
        return value;
    }

    bool positive_chart(const Fraction &value) {
        // The denominator is monic. With two negative tails only a real
        // zero or pole of odd multiplicity can open a positive interval.
        if (!value.numerator.back().number_properties()->signbit ||
            (value.numerator.size() % 2 != value.denominator.size() % 2)) return true;
        bool positive = false;
        for (const auto *polynomial : {&value.numerator, &value.denominator}) {
            p_.square_free_factors(p_.copy(*polynomial), [&](const Coefficients &factor, std::size_t m) {
                if (!positive && m % 2 && algebra::root_detail::real_root_count(factor, p_.context()))
                    positive = true;
            });
            if (positive) break;
        }
        return positive;
    }

    Coefficients project(const Expression &value, const std::vector<Radical> &roots, const Expression &index,
        const Expression &y, const Expression &c, const Expression &radicand) {
        detail::AssumptionScope coordinate(p_.context(), y);
        RationalProjection projection(y, p_.context(), CoefficientDomain::Symbolic);
        auto &field = projection.work();
        const auto generator = take(divide(y, c, p_.context()));
        std::vector<Rule> replacements;
        replacements.reserve(roots.size());
        for (const auto &root : roots) {
            const auto exponent = take(multiply(root.power.numerator,
                take(divide(index, root.power.denominator, p_.context())), p_.context()));
            auto replacement = take(power(generator, exponent, p_.context()));
            if (root.value.function() == Function::RootOf) {
                // On the regular real chart the lower sheet has negative
                // 2Y + c1 and the upper sheet has positive 2Y + c1.
                if (take(root.value.child(0)).number_properties()->zero)
                    replacement = take(negate(replacement, p_.context()));
                replacement = take(divide(take(subtract(replacement, take(root.value.child(2)), p_.context())),
                    number(2), p_.context()));
            }
            replacements.push_back(take(rule(root.value, replacement, p_.context())));
        }
        auto fraction = projection.input(take(substitute(value, replacements, p_.context())));
        auto modulus = field.blank(n_ + 1);
        modulus.front() = take(negate(radicand, p_.context()));
        modulus.back() = p_.one();
        const auto reduce = [&](Coefficients a) {
            return field.division(std::move(a), modulus, false, CoefficientDomain::Symbolic).remainder;
        };
        auto numerator = reduce(std::move(fraction.numerator));
        auto denominator = reduce(std::move(fraction.denominator));
        if (denominator.empty()) throw Unsupported{};
        if (denominator.size() == 1)
            return field.scale_divide(std::move(numerator), denominator.front(), CoefficientDomain::Symbolic);
        const auto shift = denominator.size() - 1;
        if (std::all_of(denominator.begin(), denominator.end() - 1,
            [&](const Expression &entry) { return field.is_zero(entry); })) {
            auto result = field.blank(n_);
            for (std::size_t i = 0; i < numerator.size(); ++i) {
                if (field.is_zero(numerator[i])) continue;
                const auto divisor = i < shift ? take(multiply(denominator.back(), radicand, p_.context())) :
                    denominator.back();
                result[i < shift ? n_ - shift + i : i - shift] = take(divide(numerator[i], divisor, p_.context()));
            }
            field.trim(result);
            return result;
        }
        if (std::all_of(denominator.begin() + 1, denominator.end() - 1,
            [&](const Expression &entry) { return field.is_zero(entry); })) {
            // Invert a - b Y^k by the relative norm to Q(x). The orbit
            // length is the order of k modulo n, not necessarily n.
            const auto order = n_ / std::gcd(n_, shift);
            const auto &a = denominator.front();
            const auto b = take(negate(denominator.back(), p_.context()));
            const auto monomial = [&](const Expression &base, std::size_t degree) {
                return degree ? take(power(base, number(degree), p_.context())) : p_.one();
            };
            auto conjugate = field.blank(n_);
            for (std::size_t i = 0; i < order; ++i) {
                const auto degree = p_.product(shift, i);
                auto term = take(multiply(monomial(a, order - 1 - i), monomial(b, i), p_.context()));
                conjugate[degree % n_] = take(multiply(term, monomial(radicand, degree / n_), p_.context()));
            }
            field.trim(conjugate);
            const auto norm = take(subtract(monomial(a, order), take(multiply(monomial(b, order),
                monomial(radicand, p_.product(shift, order) / n_), p_.context())), p_.context()));
            return field.scale_divide(reduce(field.convolution(numerator, conjugate)), norm,
                CoefficientDomain::Symbolic);
        }
        // Inversion in Q(x)[Y] may have intermediate pivots which vanish
        // at regular points. Verify in Q(x), not under those pivot premises.
        const auto inverse = field.inverse_modulo(field.copy(denominator), modulus, CoefficientDomain::Symbolic);
        auto result = reduce(field.convolution(numerator, inverse));
        const auto check = field.combined(reduce(field.convolution(result, denominator)), numerator, true);
        for (const auto &entry : check) if (!input(entry).numerator.empty()) throw Unsupported{};
        return result;
    }

    BasisElement basis(std::size_t j) {
        // At a factor F of multiplicity m, remove floor(j m/n) powers of F.
        // This saturates each eigenspace at every finite place. Implicit
        // differentiation n Y^(n-1) Y' = P' leaves only the fractional parts.
        BasisElement b{one(), one(), {}, 0};
        for (const auto &[factor, m] : factors_) {
            const auto exponent = p_.product(j, m);
            if (exponent >= n_) b.divisor = p_.convolution(b.divisor, powered(p_.copy(factor), exponent / n_));
            const auto r = exponent % n_;
            if (!r) continue;
            b.weight = p_.sum(b.weight, p_.product(r, factor.size() - 1));
            const auto slope = take(divide(number(r), number(n_), p_.context()));
            b.l = p_.combined(p_.convolution(b.l, factor),
                p_.convolution(p_.convolution(b.h, p_.differentiated(factor)), {slope}));
            b.h = p_.convolution(b.h, factor);
        }
        return b;
    }

    Reduction hermite(const BasisElement &b, Fraction coefficient) {
        coefficient.numerator = p_.convolution(coefficient.numerator, b.h);
        const auto source = reduced(std::move(coefficient));
        // Write the differential as B N/(H D W). D contains one copy of
        // every unramified pole. A correction B Z/W removes a layer of W.
        auto d = p_.square_free(p_.copy(source.denominator));
        const auto common = p_.gcd(p_.copy(d), p_.copy(b.h), rational);
        d = exact(std::move(d), common);
        auto divisor = exact(p_.copy(source.denominator), d);
        const auto h = p_.convolution(b.h, d), l = p_.convolution(b.l, d);
        auto w = p_.copy(divisor), numerator = p_.copy(source.numerator);
        Coefficients candidate;
        while (w.size() > 1) {
            // E = LD - HD W'/W is a unit mod rad(W): the local exponent
            // is either a proper fraction minus an integer, or a negative integer.
            const auto q = p_.square_free(p_.copy(w));
            const auto e = p_.combined(p_.copy(l), exact(p_.convolution(h, p_.differentiated(w)), w), true);
            const auto inverse = p_.inverse_modulo(p_.copy(e), q, rational);
            const auto z = p_.division(p_.convolution(numerator, inverse), q, false, rational).remainder;
            candidate = p_.combined(std::move(candidate), p_.convolution(z, exact(p_.copy(divisor), w)));
            const auto correction = p_.combined(p_.convolution(h, p_.differentiated(z)), p_.convolution(e, z));
            numerator = exact(p_.combined(std::move(numerator), correction, true), q);
            w = exact(std::move(w), q);
        }
        // At infinity the leading multiplier k + weight/n never vanishes.
        // Every remaining exact differential would need a polynomial primitive.
        while (numerator.size() >= h.size() - 1) {
            const auto k = numerator.size() - (h.size() - 1);
            auto term = p_.blank(k + 1);
            term.back() = take(divide(numerator.back(), take(add(number(k), l.back(), p_.context())), p_.context()));
            const auto correction = p_.combined(p_.convolution(h, p_.differentiated(term)), p_.convolution(l, term));
            numerator = p_.combined(std::move(numerator), correction, true);
            candidate = p_.combined(std::move(candidate), p_.convolution(term, divisor));
        }
        // Check the full identity after clearing W^2 H D.
        const auto derivative = p_.combined(p_.convolution(p_.differentiated(candidate), divisor),
            p_.convolution(candidate, p_.differentiated(divisor)), true);
        auto check = p_.combined(p_.convolution(h, derivative), p_.convolution(l, p_.convolution(candidate, divisor)));
        const auto difference = p_.combined(p_.copy(source.numerator), p_.convolution(numerator, divisor), true);
        if (!p_.combined(std::move(check), p_.convolution(difference, divisor), true).empty())
            throw Failure{ErrorCode::InternalInvariant, "algebraic reduction identity failed"};
        // Removing a higher pole can also kill its residue. Drop that
        // factor before deciding whether a third-kind differential remains.
        return {reduced({std::move(candidate), std::move(divisor)}),
            reduced({std::move(numerator), std::move(d)})};
    }

    bool zero_residue(const BasisElement &b, const Coefficients &a) {
        // At infinity a fractional order gives no x^-1 term on any sheet.
        // Otherwise expand B/H = const x^(w-h) U(1/x), U(0)=1, only as
        // far as that coefficient. The recurrence follows from B'/B = L/H.
        if (b.weight % n_) return true;
        const auto w = b.weight / n_, h = b.h.size() - 1;
        const auto order = w + a.size() - h;
        if (!order) return false;
        auto u = p_.blank(order + 1);
        u.front() = p_.one();
        for (std::size_t j = 1; j <= order; ++j) {
            const auto k = number(w - j);
            for (std::size_t i = 1; i <= j; ++i) {
                const auto term = take(subtract(take(multiply(k, b.h[h - i], p_.context())),
                    b.l[h - 1 - i], p_.context()));
                u[j] = take(add(u[j], take(multiply(term, u[j - i], p_.context())), p_.context()));
            }
            u[j] = take(divide(u[j], number(j), p_.context()));
        }
        auto residue = p_.zero();
        for (std::size_t i = 0; i <= order; ++i)
            residue = take(add(residue, take(multiply(a[a.size() - 1 - i], u[order - i], p_.context())), p_.context()));
        return p_.is_zero(residue);
    }

    // For nonconstant P, coprime polynomials in P stay coprime in x.
    // Thus a reduced quotient belongs to Q(P) precisely when both P-adic
    // expansions have constant digits.
    std::optional<Coefficients> in_generator(Coefficients value, const Coefficients &polynomial) {
        if (value.empty()) return Coefficients{};
        if ((value.size() - 1) % (polynomial.size() - 1)) return {};
        auto result = p_.blank((value.size() - 1) / (polynomial.size() - 1) + 1);
        for (auto &digit : result) {
            auto division = p_.division(std::move(value), polynomial, false, rational);
            if (division.remainder.size() > 1) return {};
            if (!division.remainder.empty()) digit = division.remainder.front();
            value = std::move(division.quotient);
        }
        return result;
    }

    // On Y^n = P, divide the differential by dY before testing descent
    // to Q(Y). Combine all characters before integrating: a pole of one
    // projection may be regular on the original sheet.
    std::optional<Expression> pullback(const Coefficients &components, const Coefficients &polynomial,
        const Expression &y, const Expression &generator) {
        const auto derivative = p_.differentiated(polynomial);
        const auto norm = take(power(y, number(n_), p_.context()));
        auto differential = p_.zero();
        for (std::size_t j = 0; j < components.size(); ++j) {
            if (p_.is_zero(components[j])) continue;
            auto coefficient = input(components[j]);
            if (j) coefficient.numerator = p_.convolution(coefficient.numerator, polynomial);
            coefficient.denominator = p_.convolution(coefficient.denominator, derivative);
            coefficient = reduced(std::move(coefficient));
            const auto a = in_generator(std::move(coefficient.numerator), polynomial);
            if (!a) return {};
            const auto b = in_generator(std::move(coefficient.denominator), polynomial);
            if (!b) return {};
            auto term = take(divide(p_.output(*a, norm), p_.output(*b, norm), p_.context()));
            const auto k = j ? j - 1 : n_ - 1;
            if (k) term = take(multiply(term, take(power(y, number(k), p_.context())), p_.context()));
            differential = take(add(differential, term, p_.context()));
        }

        RealPrimitiveWork inner(p_.context(), &primitive_);
        const auto parts = [&]() -> std::optional<PrimitiveParts> {
            detail::AssumptionScope coordinate(p_.context(), y, BindingDomain::Real);
            RationalProjection projection(y, p_.context());
            auto fraction = projection.input(differential);
            auto &field = projection.work();
            field.cancel_common(fraction.numerator, fraction.denominator, rational);
            const auto value = take(divide(take(multiply(number(n_), field.output(fraction.numerator),
                p_.context())), field.output(fraction.denominator), p_.context()));
            auto result = rational_primitive(inner, value, y);
            if (!result || !inner.is_zero(result->remainder)) return {};
            return result;
        }();
        if (!parts) return {};
        const auto replacement = take(rule(y, generator, p_.context()));
        for (const auto &condition : inner.conditions())
            primitive_.append(take(semantics::substitute(condition, replacement, p_.context())));
        return take(substitute(parts->primitive, replacement, p_.context()));
    }

    // If f = s U'/U and the finite norm of U is square-free, then
    // n f_0 = s D'/D fixes s and D. For equal growth on the sheets
    // above infinity, x^k Y^j in U has n k + j deg P <= deg D.
    // Solve s U' - f U = 0 in that space, modulo Y^n - P.
    std::optional<Expression> norm_logarithm(const Coefficients &components,
        const Coefficients &polynomial, const Expression &generator) {
        const auto trace = reduced(input(components.front()));
        const auto &d = trace.denominator;
        if (trace.numerator.empty() || d.size() != trace.numerator.size() + 1) return {};
        const auto derivative = p_.differentiated(d);
        const auto scale = take(divide(trace.numerator.back(), derivative.back(), p_.context()));
        if (!p_.combined(p_.copy(trace.numerator), p_.convolution(derivative, {scale}), true).empty()) return {};
        const auto s = take(multiply(number(n_), scale, p_.context()));
        const auto clear = p_.convolution(d, polynomial);
        const auto dx = p_.convolution(clear, {s});
        const auto dy = p_.convolution(p_.convolution(d, p_.differentiated(polynomial)), {scale});
        std::vector<Coefficients> terms;
        terms.reserve(components.size());
        auto width = dx.size();
        for (const auto &component : components) {
            auto coefficient = input(component);
            auto division = p_.division(p_.convolution(clear, coefficient.numerator),
                coefficient.denominator, false, rational);
            if (!division.remainder.empty()) return {};
            width = (std::max)(width, p_.sum(division.quotient.size(), polynomial.size() - 1));
            terms.push_back(std::move(division.quotient));
        }
        const auto degree = d.size() - 1;
        width = p_.sum(width, degree / n_);
        const auto rows = p_.product(width, n_);
        std::vector<std::pair<std::size_t, std::size_t>> powers;
        for (std::size_t j = 0; j < n_ && j <= degree / (polynomial.size() - 1); ++j) {
            const auto bound = (degree - j * (polynomial.size() - 1)) / n_;
            p_.storage(p_.sum(powers.size(), bound + 1));
            for (std::size_t k = 0; k <= bound; ++k) powers.emplace_back(j, k);
        }
        const auto columns = powers.size();
        auto entries = p_.blank(p_.product(rows, columns));
        for (std::size_t col = 0; col < columns; ++col) {
            const auto [j, k] = powers[col];
            const auto insert = [&](std::size_t index, std::size_t shift, const Coefficients &a, bool subtract) {
                for (std::size_t l = 0; l < a.size(); ++l) {
                    auto &entry = entries[(index * width + shift + l) * columns + col];
                    entry = subtract ? take(lmcas::subtract(entry, a[l], p_.context())) :
                        take(add(entry, a[l], p_.context()));
                }
            };
            if (k) insert(j, k - 1, p_.convolution(dx, {number(k)}), false);
            if (j) insert(j, k, p_.convolution(dy, {number(j)}), false);
            for (std::size_t i = 0; i < terms.size(); ++i) {
                if (terms[i].empty()) continue;
                if (i + j < n_) insert(i + j, k, terms[i], true);
                else insert(i + j - n_, k, p_.convolution(terms[i], polynomial), true);
            }
        }
        const auto kernel = take(linear_algebra::nullspace(
            take(matrix(rows, columns, std::move(entries), p_.context())), p_.context()));
        if (!kernel || kernel->shape()->cols != 1) return {};
        auto argument = p_.zero();
        for (std::size_t i = 0; i < columns; ++i) {
            auto term = take(kernel->child(i));
            if (p_.is_zero(term)) continue;
            const auto [j, k] = powers[i];
            if (k) term = product(term, take(power(variable_, number(k), p_.context())));
            if (j) term = product(term, take(power(generator, number(j), p_.context())));
            argument = sum(argument, term);
        }
        return product(s, primitive_.logarithm(argument));
    }

    // For the quadratic character, find a logarithm with argument V + Z,
    // Z proportional to B. The conjugate quotient eliminates the rational
    // trace. Matching the derivative requires both V H'/2 - V' H = A and
    // the norm identity V^2 = c H + b D. A failed search proves nothing.
    std::optional<Expression> logarithm(const BasisElement &basis, const Fraction &residual,
        const Expression &element, const Expression &leading, const Expression &constant, bool &trace) {
        const auto &h = basis.h, &a = residual.numerator, &d = residual.denominator;
        const auto columns = (std::max(h.size(), d.size()) - 1) / 2 + 1;
        const auto rows = p_.sum(h.size() - 2, columns);
        if (a.size() > rows) return {};
        auto entries = p_.blank(p_.product(rows, columns));
        for (std::size_t k = 0; k < columns; ++k) {
            for (std::size_t i = 0; i < h.size(); ++i) {
                if ((!k && !i) || p_.is_zero(h[i])) continue;
                const auto weight = take(subtract(take(divide(number(i), number(2), p_.context())), number(k), p_.context()));
                entries[(k + i - 1) * columns + k] = take(multiply(weight, h[i], p_.context()));
            }
        }
        auto rhs = p_.copy(a);
        rhs.resize(rows, p_.zero());
        const auto solution = take(linear_algebra::solve(take(matrix(rows, columns, std::move(entries), p_.context())),
            take(vector(std::move(rhs), p_.context())), p_.context()));
        if (!solution || !std::holds_alternative<linear_algebra::UniqueSolution>(*solution)) return {};
        const auto &values = std::get<linear_algebra::UniqueSolution>(*solution).values;
        auto v = p_.blank(columns);
        for (std::size_t i = 0; i < columns; ++i) v[i] = take(values.child(i));
        p_.trim(v);
        const auto square = p_.convolution(v, v);
        const auto inverse = p_.inverse_modulo(p_.copy(d), h, rational);
        const auto b = p_.division(p_.convolution(square, inverse), h, false, rational).remainder;
        if (b.size() != 1) return {};
        const auto c = exact(p_.combined(p_.copy(square), p_.convolution(b, d), true), h);
        if (c.size() != 1) return {};
        const auto scale_squared = take(divide(c.front(), leading, p_.context()));
        const bool circular = scale_squared.number_properties()->signbit;
        const auto scale = primitive_.function(Function::Sqrt,
            circular ? primitive_.negative(scale_squared) : scale_squared);
        const auto z = product(scale, element), u = p_.output(v);
        // Use Z, not V, as the arctangent denominator: V may cross zero
        // inside a regular real chart, whereas ramification is excluded.
        const auto multiplier = quotient(b.front(), scale);
        if (circular)
            return product(multiplier, primitive_.negative(primitive_.function(Function::Atan, quotient(u, z))));
        // A matching rational trace gives log|V +/- Z| directly. Splitting
        // off log|D| would introduce zeros on the conjugate sheet.
        if (d.size() > 1 && trace && multiplier.number_properties()) {
            const auto part = input(constant);
            const auto half = take(divide(multiplier, number(2), p_.context()));
            const auto expected = p_.convolution(p_.convolution(p_.differentiated(d), {half}), part.denominator);
            for (bool positive : {true, false}) {
                if (!p_.combined(p_.convolution(part.numerator, d), expected, positive).empty()) continue;
                trace = false;
                const auto argument = positive ? sum(u, z) : primitive_.arithmetic(Kind::Subtract, u, z);
                return product(positive ? multiplier : primitive_.negative(multiplier), primitive_.logarithm(argument));
            }
        }
        auto integral = primitive_.logarithm(sum(u, z));
        if (d.size() > 1) integral = primitive_.arithmetic(Kind::Subtract, integral,
            quotient(primitive_.logarithm(p_.output(d)), number(2)));
        return product(multiplier, integral);
    }

    RealPrimitiveWork &primitive_;
    PolynomialWork &p_;
    std::size_t n_ = 0;
    std::vector<std::pair<Coefficients, std::size_t>> factors_;
};
} // namespace

std::optional<AlgebraicIntegral> algebraic_integral(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable, IntegralGoal goal) {
    try {
        std::vector<Radical> roots;
        collect(work, value, variable, roots);
        if (roots.empty()) return {};
        RealPrimitiveWork trial(work.context(), &work);
        auto result = [&] {
            detail::AssumptionScope coordinate(work.context(), variable);
            CyclicField field(trial, variable);
            if (roots.size() > 1) {
                const auto two = take(integer(2, work.context()));
                const auto square = [&](const Radical &root) {
                    return root.value.function() != Function::RootOf &&
                        take(numeric_equal(root.power.denominator, two, work.context()));
                };
                if (std::all_of(roots.begin(), roots.end(), square) &&
                    std::any_of(roots.begin() + 1, roots.end(), [&](const Radical &root) {
                        return !same_structure(root.base, roots.front().base);
                    })) {
                    const auto product = quadratic_product(trial, value, roots);
                    for (const auto &root : roots) trial.require(root.base, Property::Positive);
                    const auto y = take(apply(Function::Sqrt, product.radicand, work.context()));
                    const auto input = take(multiply(product.coefficient, y, work.context()));
                    return field.reduce(input, {{y, product.radicand, {work.one(), two}}}, goal);
                }
            }
            return field.reduce(value, roots, goal);
        }();
        if (!result) return {};
        for (const auto &condition : trial.conditions()) work.append(condition);
        if (auto *proof = std::get_if<AlgebraicObstruction>(&*result)) {
            for (const auto *term : {&proof->radicand, &proof->basis, &proof->candidate, &proof->residual})
                work.measure_output(*term);
            work.measure_conditions();
            proof->conditions = work.release_conditions();
        }
        return result;
    } catch (const Unsupported &) {
        return {};
    }
}
} // namespace lmcas::calculus::primitive_detail
