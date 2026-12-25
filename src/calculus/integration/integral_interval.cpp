#include "integral_internal.hpp"
#include "core/expression_internal.hpp"
#include "calculus/limits/internal.hpp"
#include "calculus/series/internal.hpp"
#include "algebra/rational_projection.hpp"
#include "semantics/real_order.hpp"
#include "primitive.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

#include <lmcas/algebra.hpp>
#include <lmcas/algebraization.hpp>
#include <lmcas/inequalities.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>

#include <algorithm>

namespace lmcas::calculus::integral_detail {
namespace {
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;
using primitive_detail::RealPrimitiveWork;
using primitive_detail::Unsupported;
using primitive_detail::take;

class RealIntegral {
public:
    RealIntegral(IntegrationDomain domain, Context &context)
        : work_(context), domain_(std::move(domain)) {
        const auto order = compare(domain_.lower, domain_.upper);
        if (order > 0) std::swap(domain_.lower, domain_.upper);
        singleton_ = order == 0;
    }

    std::vector<RealSegment> partition(const Expression &body) {
        detail::AssumptionScope coordinate(context(), domain_.variable, BindingDomain::Real);
        if (singleton_) throw Unsupported{};
        std::vector<Expression> cuts{domain_.lower, domain_.upper};
        boundaries(body, cuts);
        std::sort(cuts.begin(), cuts.end(), [&](const Expression &a, const Expression &b) { return compare(a, b) < 0; });
        cuts.erase(std::unique(cuts.begin(), cuts.end(), [&](const Expression &a, const Expression &b) {
            return compare(a, b) == 0;
        }), cuts.end());
        std::vector<RealSegment> segments;
        segments.reserve(cuts.size() - 1);
        for (std::size_t i = 1; i < cuts.size(); ++i) {
            work_.step();
            segments.push_back({cuts[i - 1], cuts[i]});
        }
        return segments;
    }

    semantics::Proof premise(const Condition &condition) {
        detail::AssumptionScope coordinate(context(), domain_.variable, BindingDomain::Real);
        if (condition.scope) {
            if (take(semantics::detail::condition_occurs_free(condition, domain_.variable, work_.execution())))
                return Access::proof(Verdict::Undetermined);
            return take(semantics::query(condition, context()));
        }
        const auto verdict = certify(condition.subject, condition.property, condition.truth);
        return Access::proof(verdict, outer_conditions());
    }

    std::optional<Result> integrate_segment(const Expression &source) {
        try { return segment(source); }
        catch (const Unsupported &) {}
        // A failed primitive's premises do not apply to a different chart.
        return RealIntegral(domain_, context()).change(source);
    }

    Result segment(const Expression &source) {
        detail::AssumptionScope coordinate(context(), domain_.variable, BindingDomain::Real);
        require_open(source, Property::Real);
        require_open(source, Property::Defined);
        const auto body = select(source);
        if (infinite(domain_.lower) || infinite(domain_.upper)) {
            RealIntegral trial(domain_, context());
            try {
                auto value = trial.rational_tail(body);
                return result(value.expression(), value.conditions());
            } catch (const Unsupported &) {}
        }
        // Interval certificates use source premises; chart requirements stay on the candidate.
        RealPrimitiveWork trial(context(), &work_);
        const auto primitive = [&] {
            detail::AssumptionScope premises(context(), work_.conditions());
            return trial.primitive(body, domain_.variable);
        }();
        for (const auto &condition : trial.conditions()) accept(condition);
        if (auto value = erf_span(primitive)) return result(std::move(*value));
        const auto low = endpoint(primitive, domain_.lower, LimitDirection::FromAbove);
        const auto high = endpoint(primitive, domain_.upper, LimitDirection::FromBelow);
        return result(work_.arithmetic(Kind::Subtract, high, low));
    }

    semantics::Proof integrable(const Expression &body, bool tails) {
        visit_endpoints(body, [&](RealIntegral &local, const Expression &selected, const Expression &point, int side) {
            if ((tails || !infinite(point)) && !local.local_orders(selected, point, side).empty()) throw Unsupported{};
        });
        return Access::proof(Verdict::Proven, outer_conditions());
    }

    std::vector<detail::IntegralOrder> orders(const Expression &body, std::vector<Condition> &conditions) {
        std::vector<detail::IntegralOrder> orders;
        visit_endpoints(body, [&](RealIntegral &local, const Expression &selected, const Expression &point, int side) {
            auto terms = local.local_orders(selected, point, side);
            for (auto &term : terms) {
                take(work_.execution().terms(orders.size() + 1));
                orders.push_back(std::move(term));
            }
        });
        take(solve::append_conditions(conditions, outer_conditions(), context()));
        return orders;
    }

    std::optional<Result> relations(const Expression &body) {
        const bool finite = !infinite(domain_.lower) && !infinite(domain_.upper);
        detail::AssumptionScope coordinate(context(), domain_.variable, BindingDomain::Real);
        if (!finite && body.kind() == Kind::Integral) return std::nullopt;
        if (finite && (body.kind() == Kind::Piecewise || body.kind() == Kind::Integral)) {
            try {
                RealIntegral trial(domain_, context());
                return trial.indicator(body);
            } catch (const Unsupported &) {
                if (body.kind() == Kind::Integral) return std::nullopt;
            }
        }
        auto integrand = body, scale = work_.one();
        for (;;) {
            work_.step();
            if (integrand.kind() == Kind::Negate) {
                scale = work_.negative(scale);
                integrand = take(integrand.child(0));
                continue;
            }
            if (integrand.kind() != Kind::Multiply && integrand.kind() != Kind::Divide) break;
            const auto left = take(integrand.child(0)), right = take(integrand.child(1));
            if (!work_.depends(right, domain_.variable)) {
                scale = work_.arithmetic(integrand.kind(), scale, right);
                integrand = left;
            } else if (integrand.kind() == Kind::Multiply && !work_.depends(left, domain_.variable)) {
                scale = mul(scale, left);
                integrand = right;
            } else break;
        }
        if (!take(detail::structural_equal(integrand, body, work_.execution())) &&
            global(scale, Property::Real) && global(scale, Property::Finite)) {
            // Factoring constant Jacobians exposes the logarithms used by relations.
            require_open(body, Property::Defined);
            require_open(body, Property::Real);
            if (const auto value = relations(integrand))
                return result(mul(scale, value->expression()), value->conditions());
        }
        // Normalize phases before reflection introduces translated trig coefficients.
        std::vector<Expression> generators;
        collect_generators(body, generators);
        for (const auto &generator : generators) {
            RealIntegral trial(domain_, context());
            try {
                if (const auto value = trial.affine_change(body, body, generator)) return value;
                if (const auto value = trial.quadratic_change(body, body, generator)) return value;
            } catch (const Unsupported &) {}
        }
        if (finite) {
            try {
                const auto reflected = at(body, domain_.variable, sub(add(domain_.lower, domain_.upper), domain_.variable));
                const auto sum = relation_normal(add(body, reflected));
                if (complexity(sum) < complexity(body)) {
                    integrable(body, true);
                    const auto value = evaluate(sum, domain_);
                    if (value) return result(div(value->expression(), number(2)), value->conditions());
                }
            } catch (const Unsupported &) {}
            if (const auto value = logarithmic_relation(body)) return value;
        }
        if (work_.is_zero(domain_.lower) && infinite(domain_.upper) &&
            !domain_.upper.number_properties()->signbit) {
            auto scales = reciprocal_scales(body);
            for (const auto &scale : scales) {
                try {
                    if (!positive(scale)) continue;
                    const auto inverse = div(mul(scale, scale), domain_.variable);
                    auto partner = at(body, domain_.variable, inverse);
                    partner = positive_powers(partner);
                    partner = mul(partner, div(mul(scale, scale), mul(domain_.variable, domain_.variable)));
                    const auto sum = relation_normal(add(positive_powers(body), partner));
                    if (complexity(sum) >= complexity(body)) continue;
                    // Both terms must converge on their own; the relation is
                    // never interpreted as a principal value cancellation.
                    if (!absolute_integrable(body, sum) || !absolute_integrable(partner, sum)) continue;
                    const auto value = evaluate(sum, domain_);
                    if (value) return result(div(value->expression(), number(2)), value->conditions());
                } catch (const Unsupported &) {}
            }
        }
        return std::nullopt;
    }

private:
    void exact_real(const Expression &value) {
        const auto *node = detail::ExpressionAccess::get(value);
        if (node->has_approximation || node->has_quantity || !(value.shape() == Shape{}) ||
            !global(value, Property::Defined) || !global(value, Property::Real)) throw Unsupported{};
    }
    std::vector<Expression> polynomial_axis(const Expression &value, const Expression &variable) {
        auto q = take(algebra::coefficients(value, variable, algebra::CoefficientDomain::Symbolic, context()));
        if (!q || !q->conditions.empty() || q->coefficients.size() < 2 || q->coefficients.size() > 3)
            throw Unsupported{};
        for (const auto &coefficient : q->coefficients) exact_real(coefficient);
        return std::move(q->coefficients);
    }
    std::vector<Expression> sublevel(const Expression &guard, const Expression &variable) {
        const auto op = guard.relation_op();
        if (!op || *op == RelationOp::Equal || *op == RelationOp::NotEqual) throw Unsupported{};
        auto a = take(guard.child(0)), b = take(guard.child(1));
        exact_real(a);
        exact_real(b);
        if (*op == RelationOp::Greater || *op == RelationOp::GreaterEqual) std::swap(a, b);
        // For nonconstant polynomials, strictness changes only a null set.
        return polynomial_axis(take(subtract(a, b, context())), variable);
    }
    Expression square(const Expression &a) { return mul(a, a); }
    Expression interval_mass(const Expression &guard, Expression inside, Expression outside) {
        const auto q = sublevel(guard, domain_.variable);
        const auto sign = compare(q.back(), work_.zero());
        if (!sign) throw Unsupported{};
        if (sign < 0) std::swap(inside, outside);
        const auto width = sub(domain_.upper, domain_.lower);
        const auto empty = mul(outside, width), full = mul(inside, width);
        const auto weight = sub(inside, outside);
        const auto mass = [&](const Expression &length) { return add(empty, mul(weight, length)); };
        const auto le = [&](const Expression &a, const Expression &b) {
            return take(relations::relation(RelationOp::LessEqual, a, b, context()));
        };
        if (q.size() == 2) {
            const auto cut = div(work_.negative(q[0]), q[1]);
            return take(piecewise({{empty, le(cut, domain_.lower)}, {full, le(domain_.upper, cut)}},
                mass(sub(cut, domain_.lower)), context()));
        }

        // Intersect [center - sqrt(t), center + sqrt(t)] with the interval.
        // Switch from two moving endpoints to one as the nearer end saturates.
        const auto center = div(work_.negative(q[1]), mul(number(2), q[2]));
        const auto t = sub(square(center), div(q[0], q[2]));
        if (global(t, Property::Nonnegative, false)) return empty;
        auto near = sub(center, domain_.lower), far = sub(domain_.upper, center);
        const auto order = compare(near, far);
        if (order > 0) std::swap(near, far);
        const bool interior = compare(near, work_.zero()) > 0;
        const auto radius = root(t);
        std::vector<PiecewiseBranch> branches{
            {empty, le(t, interior ? work_.zero() : square(near))}, {full, le(square(far), t)}};
        if (interior && order != 0)
            branches.push_back({mass(mul(number(2), radius)), le(t, square(near))});
        return take(piecewise(std::move(branches), mass(order == 0 ?
            mul(number(2), radius) : add(near, radius)), context()));
    }

    struct Disk { Expression x, y, radius2; };
    Expression disk_overlap(const Disk &a, const Disk &b, const Expression &lower, const Expression &upper) {
        const auto &r = a.radius2, &s = b.radius2;
        if (compare(r, work_.zero()) <= 0 || compare(s, work_.zero()) <= 0) return work_.zero();
        const auto distance2 = add(square(sub(a.x, b.x)), square(sub(a.y, b.y)));
        const auto delta = sub(distance2, add(r, s));
        const auto discriminant = sub(mul(number(4), mul(r, s)), square(delta));
        const bool crossing = compare(discriminant, work_.zero()) > 0;
        if (!crossing && compare(delta, work_.zero()) >= 0) return work_.zero();

        // Each side of the box must leave at least one disk entirely inside.
        const auto covers = [&](const Expression &gap, const Expression &radius2) {
            return compare(gap, work_.zero()) >= 0 && compare(square(gap), radius2) >= 0;
        };
        if ((!covers(sub(a.x, domain_.lower), r) && !covers(sub(b.x, domain_.lower), s)) ||
            (!covers(sub(domain_.upper, a.x), r) && !covers(sub(domain_.upper, b.x), s)) ||
            (!covers(sub(a.y, lower), r) && !covers(sub(b.y, lower), s)) ||
            (!covers(sub(upper, a.y), r) && !covers(sub(upper, b.y), s))) throw Unsupported{};
        if (!crossing) return mul(call(Function::Acos, number(-1)), compare(r, s) <= 0 ? r : s);

        const auto sector = [&](const Expression &u, const Expression &v) {
            const auto cosine = div(add(distance2, sub(u, v)), mul(number(2), root(mul(distance2, u))));
            return mul(u, call(Function::Acos, cosine));
        };
        const auto first = sector(r, s);
        const auto sectors = add(first, same_structure(r, s) ? first : sector(s, r));
        return sub(sectors, div(root(discriminant), number(2)));
    }
    Expression rectangle_area(const Expression &guard, const Expression &y,
                              const Expression &lower, const Expression &upper) {
        const bool intersection = guard.kind() == Kind::LogicalAnd;
        const auto project = [&](const Expression &predicate) {
            auto q = sublevel(predicate, y);
            if (work_.depends(q[1], domain_.variable) || (q.size() == 3 && work_.depends(q[2], domain_.variable)))
                throw Unsupported{};
            auto p = polynomial_axis(q[0], domain_.variable);
            return std::make_pair(std::move(p), std::move(q));
        };
        const auto first = project(intersection ? take(guard.child(0)) : guard);
        const auto &p = first.first, &q = first.second;
        if (!intersection && p.size() == 2 && q.size() == 2) {
            if (!global(p[1], Property::Nonzero) || !global(q[1], Property::Nonzero)) throw Unsupported{};
            // Mixed primitive of the half-plane indicator: (-ax-by-c)_+^2/(2ab).
            const auto corner = [&](const Expression &x, const Expression &v) {
                const auto z = add(p[0], add(mul(p[1], x), mul(q[1], v)));
                return compare(z, work_.zero()) < 0 ? square(z) : work_.zero();
            };
            const auto high = sub(corner(domain_.upper, upper), corner(domain_.lower, upper));
            const auto low = sub(corner(domain_.upper, lower), corner(domain_.lower, lower));
            return div(sub(high, low), mul(number(2), mul(p[1], q[1])));
        }
        const auto disk = [&](const auto &axes) -> Disk {
            const auto &x_axis = axes.first, &y_axis = axes.second;
            if (x_axis.size() != 3 || y_axis.size() != 3 ||
                !positive(x_axis[2]) || compare(x_axis[2], y_axis[2]) != 0) throw Unsupported{};
            const auto denominator = mul(number(-2), x_axis[2]);
            const auto cx = div(x_axis[1], denominator), cy = div(y_axis[1], denominator);
            return {cx, cy, sub(add(square(cx), square(cy)), div(x_axis[0], x_axis[2]))};
        };
        const auto a = disk(first);
        return disk_overlap(a, intersection ? disk(project(take(guard.child(1)))) : a, lower, upper);
    }
    Result indicator(const Expression &body) {
        const bool nested = body.kind() == Kind::Integral;
        const auto choice = nested ? take(body.child(0)) : body;
        if (choice.kind() != Kind::Piecewise || choice.child_count() != 3 || singleton_) throw Unsupported{};
        const auto inside = take(choice.child(0)), outside = take(choice.child(2)), guard = take(choice.child(1));
        exact_real(domain_.lower);
        exact_real(domain_.upper);
        for (const auto *value : {&inside, &outside}) {
            if (work_.depends(*value, domain_.variable) ||
                (nested && work_.depends(*value, *detail::binding_variable(body)))) throw Unsupported{};
            exact_real(*value);
        }
        if (!nested) return result(work_.normal(interval_mass(guard, inside, outside)));

        const auto &y = *detail::binding_variable(body);
        auto lower = take(body.child(1)), upper = take(body.child(2));
        if (same_structure(domain_.variable, y) || work_.depends(lower, domain_.variable) ||
            work_.depends(upper, domain_.variable)) throw Unsupported{};
        for (const auto *bound : {&domain_.lower, &domain_.upper, &lower, &upper})
            if (work_.depends(*bound, y)) throw Unsupported{};
        exact_real(lower);
        exact_real(upper);
        const auto order = compare(lower, upper);
        if (!order) throw Unsupported{};
        if (order > 0) std::swap(lower, upper);
        detail::AssumptionScope coordinate(context(), y);
        const auto area = rectangle_area(guard, y, lower, upper);
        const auto box = mul(sub(domain_.upper, domain_.lower), sub(upper, lower));
        auto value = add(mul(outside, box), mul(sub(inside, outside), area));
        if (order > 0) value = work_.negative(value);
        for (const auto &condition : work_.conditions())
            if (take(semantics::detail::condition_occurs_free(condition, y, work_.execution()))) throw Unsupported{};
        return result(std::move(value));
    }

    std::optional<Result> change(const Expression &source) {
        detail::AssumptionScope coordinate(context(), domain_.variable, BindingDomain::Real);
        const auto body = select(source);
        std::vector<Expression> generators;
        collect_generators(body, generators);
        for (const auto &generator : generators) {
            work_.step();
            std::optional<Result> value;
            try {
                RealIntegral trial(domain_, context());
                value = trial.affine_change(source, body, generator);
            } catch (const Unsupported &) {}
            if (!value) {
                try {
                    RealIntegral trial(domain_, context());
                    value = trial.change_generator(source, body, generator);
                } catch (const Unsupported &) {}
            }
            if (value) {
                // Selection can introduce premises on the original coordinate.
                for (const auto &condition : work_.release_conditions()) accept(condition);
                return result(value->expression(), value->conditions());
            }
        }
        return std::nullopt;
    }

    std::optional<Result> change_generator(const Expression &source, const Expression &body,
        const Expression &generator) {
        const auto function = generator.function();
        if (function == Function::Sqrt) return quadratic_change(source, body, generator);
        if (function != Function::Exp && function != Function::Sin && function != Function::Cos &&
            function != Function::Tan && function != Function::Cot) return std::nullopt;
        const auto phase = take(generator.child(0));
        const auto affine = affine_coefficients(phase);
        if (!affine || !global((*affine)[1], Property::Real) ||
            !global((*affine)[1], Property::Nonzero)) return std::nullopt;
        if (function == Function::Exp) {
            const auto t = fresh(body);
            auto transformed = exponential_coordinate(body, (*affine)[1], (*affine)[0], t);
            transformed = div(transformed, mul((*affine)[1], t));
            const auto lo = endpoint(generator, domain_.lower, LimitDirection::FromAbove);
            const auto hi = endpoint(generator, domain_.upper, LimitDirection::FromBelow);
            return transformed_integral(source, transformed, {t, lo, hi});
        }
        for (const bool half_angle : {false, true}) {
            try {
                RealIntegral trial(domain_, context());
                if (auto value = trial.circular_change(source, body, phase,
                        (*affine)[0], (*affine)[1], half_angle))
                    return result(value->expression(), value->conditions());
            } catch (const Unsupported &) {}
        }
        return std::nullopt;
    }

    Result rational_tail(const Expression &body) {
        RealPrimitiveWork trial(context(), &work_);
        const auto primitive = primitive_detail::rational_tail_primitive(trial, body, domain_.variable);
        for (const auto &condition : trial.conditions()) accept(condition);
        const auto value = [&](const Expression &point, LimitDirection side) {
            if (infinite(point)) return tail_constant(primitive, point, side);
            return endpoint(primitive, point, side);
        };
        const auto low = value(domain_.lower, LimitDirection::FromAbove);
        const auto high = value(domain_.upper, LimitDirection::FromBelow);
        return result(sub(high, low));
    }
    Expression tail_constant(const Expression &a, const Expression &point, LimitDirection side) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        work_.step();
        if (!work_.depends(a, domain_.variable)) return a;
        if (!a.child_count()) throw Unsupported{};
        const auto left = take(a.child(0));
        if (a.kind() == Kind::Negate) return work_.negative(tail_constant(left, point, side));
        if (a.kind() == Kind::Add || a.kind() == Kind::Subtract ||
            a.kind() == Kind::Multiply || a.kind() == Kind::Divide) {
            const auto right = take(a.child(1));
            if (a.kind() == Kind::Add || a.kind() == Kind::Subtract ||
                !work_.depends(right, domain_.variable) ||
                (a.kind() == Kind::Multiply && !work_.depends(left, domain_.variable)))
                return work_.arithmetic(a.kind(), tail_constant(left, point, side), tail_constant(right, point, side));
        }
        const auto leading = [&](const Expression &polynomial) {
            auto c = take(algebra::coefficients(polynomial, domain_.variable,
                algebra::CoefficientDomain::Symbolic, context()));
            if (!c || c->coefficients.empty()) throw Unsupported{};
            for (const auto &condition : c->conditions) accept(condition);
            auto coefficient = c->coefficients.back();
            if (!global(coefficient, Property::Nonzero)) throw Unsupported{};
            const auto degree = c->coefficients.size() - 1;
            if (point.number_properties()->signbit && degree % 2) coefficient = work_.negative(coefficient);
            return std::make_pair(degree, coefficient);
        };
        if (a.function() == Function::Ln) {
            // A proper tail of order at most -2 has zero total log|x|
            // coefficient. Keep log|lc(P)| from each log|P| before summing.
            const auto p = left.function() == Function::Abs ? take(left.child(0)) : left;
            return call(Function::Ln, call(Function::Abs, leading(p).second));
        }
        if (a.function() == Function::Atan2) {
            const auto y = leading(left), x = leading(take(a.child(1)));
            if (y.first >= x.first)
                return phase_shift(y.second, y.first == x.first ? x.second : number(0));
            if (positive(x.second)) return number(0);
            if (!positive(work_.negative(x.second))) throw Unsupported{};
            const auto pi = call(Function::Acos, number(-1));
            if (positive(y.second)) return pi;
            if (positive(work_.negative(y.second))) return work_.negative(pi);
            throw Unsupported{};
        }
        auto limit = endpoint(a, point, side);
        if (infinite(limit)) throw Unsupported{};
        return limit;
    }
    std::optional<Result> affine_change(const Expression &source, const Expression &body,
        const Expression &generator) {
        if (generator.child_count() != 1) return std::nullopt;
        const auto argument = take(generator.child(0));
        const auto affine = affine_coefficients(argument);
        if (!affine || !global((*affine)[0], Property::Real) || !global((*affine)[1], Property::Real) ||
            !global((*affine)[1], Property::Nonzero) ||
            (work_.is_zero((*affine)[0]) && work_.equal((*affine)[1], number(1)))) return std::nullopt;
        const auto t = fresh(body);
        const auto inverse = div(sub(t, (*affine)[0]), (*affine)[1]);
        auto transformed = at(at(body, argument, t), domain_.variable, inverse);
        transformed = div(transformed, (*affine)[1]);
        const auto lo = endpoint(argument, domain_.lower, LimitDirection::FromAbove);
        const auto hi = endpoint(argument, domain_.upper, LimitDirection::FromBelow);
        return transformed_integral(source, transformed, {t, lo, hi});
    }
    std::optional<Result> quadratic_change(const Expression &source, const Expression &body,
        const Expression &generator) {
        if (generator.function() != Function::Sqrt) return std::nullopt;
        const auto q = take(generator.child(0));
        const auto coefficients = take(algebra::coefficients(q, domain_.variable,
            algebra::CoefficientDomain::Symbolic, context()));
        if (!coefficients || coefficients->coefficients.size() != 3) return std::nullopt;
        const auto &c = coefficients->coefficients;
        if (!positive(work_.negative(c[2]))) return std::nullopt;
        const auto center = div(work_.negative(c[1]), mul(number(2), c[2]));
        const auto height = at(q, domain_.variable, center);
        if (!positive(height)) return std::nullopt;
        require_open(q, Property::Nonnegative);
        const auto radius = root(div(height, work_.negative(c[2])));
        const auto t = fresh(body);
        const auto inverse = add(center, mul(radius, call(Function::Sin, t)));
        const auto forward = call(Function::Asin, div(sub(domain_.variable, center), radius));
        const auto lo = at(forward, domain_.variable, domain_.lower);
        const auto hi = at(forward, domain_.variable, domain_.upper);
        auto transformed = at(body, generator, mul(root(height), call(Function::Cos, t)));
        transformed = at(transformed, domain_.variable, inverse);
        transformed = mul(transformed, mul(radius, call(Function::Cos, t)));
        return transformed_integral(source, transformed, {t, lo, hi});
    }
    std::optional<Result> circular_change(const Expression &source, const Expression &body,
        const Expression &phase, const Expression &offset, const Expression &slope, bool half_angle) {
        const auto t = fresh(body);
        auto transformed = circular_coordinate(body, phase, t, half_angle);
        // Even powers let a full tangent chart eliminate the original angle.
        if (!half_angle && work_.depends(transformed, domain_.variable)) return std::nullopt;
        const auto scale = number(half_angle ? 2 : 1);
        const auto angle = div(phase, scale);
        const auto forward = call(Function::Tan, angle);
        // Each tangent chart is smooth and monotone between consecutive poles.
        std::vector<Expression> poles;
        trig_zeros(Function::Cos, angle, poles);
        if (!poles.empty()) {
            std::sort(poles.begin(), poles.end(), [&](const Expression &a, const Expression &b) {
                return compare(a, b) < 0;
            });
            auto start = domain_.lower, sum = number(0);
            poles.push_back(domain_.upper);
            for (const auto &end : poles) {
                RealIntegral chart({domain_.variable, start, end}, context());
                const auto value = chart.circular_change(source, body, phase, offset, slope, half_angle);
                if (!value) throw Unsupported{};
                for (const auto &condition : value->conditions()) accept(condition);
                sum = add(sum, value->expression());
                start = end;
            }
            return result(sum);
        }
        if (work_.depends(transformed, domain_.variable)) {
            const auto pi = call(Function::Acos, number(-1));
            const auto center = div(add(at(phase, domain_.variable, domain_.lower),
                at(phase, domain_.variable, domain_.upper)), number(2));
            const auto sheet = floor_ratio(add(center, pi), mul(number(2), pi));
            const auto *index = detail::number(sheet);
            if (!index || !index->is_integer()) return std::nullopt;
            const auto inverse_angle = add(mul(number(2), call(Function::Atan, t)),
                mul(mul(number(2), pi), sheet));
            const auto inverse = div(sub(inverse_angle, offset), slope);
            transformed = at(transformed, domain_.variable, inverse);
        }
        transformed = mul(transformed, div(scale, mul(slope, add(number(1), mul(t, t)))));
        const auto lo = endpoint(forward, domain_.lower, LimitDirection::FromAbove);
        const auto hi = endpoint(forward, domain_.upper, LimitDirection::FromBelow);
        return transformed_integral(source, transformed, {t, lo, hi});
    }
    Context &context() { return work_.context(); }
    Expression number(std::int64_t value) { return take(integer(value, context())); }
    Expression add(const Expression &a, const Expression &b) { return work_.arithmetic(Kind::Add, a, b); }
    Expression sub(const Expression &a, const Expression &b) { return work_.arithmetic(Kind::Subtract, a, b); }
    Expression mul(const Expression &a, const Expression &b) { return work_.arithmetic(Kind::Multiply, a, b); }
    Expression div(const Expression &a, const Expression &b) { return work_.arithmetic(Kind::Divide, a, b); }
    Expression floor_ratio(const Expression &a, const Expression &b) {
        if (const auto a_multiple = detail::half_pi_multiple(a, work_.execution());
            a_multiple && a_multiple->is_finite() && !a_multiple->is_approximate()) {
            const auto b_multiple = detail::half_pi_multiple(b, work_.execution());
            if (b_multiple && b_multiple->is_finite() &&
                !b_multiple->is_approximate() && !b_multiple->is_zero()) {
                return call(Function::Floor, take(detail::make_number(
                    detail::Number::divide(*a_multiple, *b_multiple, work_.execution()), work_.execution())));
            }
        }
        const auto ratio = take(algebra::cancel(div(a, b), context()));
        for (const auto &condition : ratio.conditions()) work_.append(condition);
        const auto value = work_.expanded(ratio.expression());
        const auto rounded = call(Function::Floor, value);
        if (detail::number(rounded)) return rounded;
        if (!global(value, Property::Real) || !global(value, Property::Finite)) throw Unsupported{};
        // Certified comparisons determine integer parts of closed inverse-trig phases.
        auto low = number(0), high = number(1);
        if (compare(value, low) < 0) {
            high = low;
            low = number(-1);
            while (compare(value, low) < 0) {
                work_.step();
                low = mul(number(2), low);
            }
        } else {
            while (compare(value, high) >= 0) {
                work_.step();
                low = high;
                high = mul(number(2), high);
            }
        }
        while (!work_.is_zero(sub(sub(high, low), number(1)))) {
            work_.step();
            const auto middle = call(Function::Floor, div(add(low, high), number(2)));
            if (compare(value, middle) < 0) high = middle;
            else low = middle;
        }
        return low;
    }
    Expression call(Function f, const Expression &a) { return work_.function(f, a); }
    Expression phase_shift(const Expression &y, const Expression &x) {
        const bool equal = work_.is_zero(work_.expanded(sub(y, x)));
        const bool opposite = work_.is_zero(work_.expanded(add(y, x)));
        if (equal || opposite) {
            const auto quarter = div(call(Function::Acos, number(-1)), number(4));
            if (global(x, Property::Positive)) return equal ? quarter : work_.negative(quarter);
            if (global(work_.negative(x), Property::Positive))
                return mul(number(equal ? -3 : 3), quarter);
        }
        return work_.normal(take(apply(Function::Atan2, {y, x}, context())));
    }
    Expression root(const Expression &a) { return call(Function::Sqrt, a); }
    Expression at(const Expression &a, const Expression &x, const Expression &b) { return work_.substitute(a, x, b); }
    Expression fresh(const Expression &body) {
        return take(detail::fresh_variable("__integral", {&body, &domain_.lower, &domain_.upper}, work_.execution()));
    }
    bool infinite(const Expression &a) const {
        const auto p = a.number_properties();
        return p && !p->finite;
    }
    int compare(const Expression &a, const Expression &b) {
        if (take(detail::structural_equal(a, b, work_.execution()))) return 0;
        const auto *left = detail::number(a), *right = detail::number(b);
        if (left && right) return take(left->compare(*right, work_.execution()));
        // Closed endpoint values are independent of the primitive's chart premises.
        if (take(free_variables(a, context())).empty() && take(free_variables(b, context())).empty()) {
            const auto difference = take(detail::binary(Kind::Subtract, a, b, work_.execution()));
            const auto normalized = take(algebra::expand(difference, context()));
            if (normalized.conditions().empty())
                if (const auto order = take(detail::compare_real_values(
                        normalized.expression(), number(0), work_.execution())))
                    return *order;
        }
        // Expanding affine endpoint differences exposes exact equality before enclosure.
        const auto difference = take(algebra::cancel(sub(a, b), context()));
        for (const auto &condition : difference.conditions()) accept(condition);
        const auto normalized = work_.expanded(difference.expression());
        const auto order = take(detail::compare_real_values(normalized, number(0), work_.execution()));
        if (!order) throw Unsupported{};
        return *order;
    }
    bool positive(const Expression &a) {
        const auto proof = take(semantics::query(a, Property::Positive, context()));
        if (proof.verdict() != Verdict::Proven) return false;
        for (const auto &condition : proof.conditions()) accept(condition);
        return true;
    }
    bool global(const Expression &a, Property p, bool truth = true) {
        const auto proof = take(semantics::query(a, p, context()));
        const auto expected = truth ? Verdict::Proven : Verdict::Disproven;
        if (proof.verdict() != expected) return false;
        for (const auto &condition : proof.conditions()) {
            if (take(semantics::detail::condition_occurs_free(condition, domain_.variable, work_.execution()))) return false;
            work_.append(condition);
        }
        return true;
    }
    void accept(const Condition &condition) {
        if (!take(semantics::detail::condition_occurs_free(condition, domain_.variable, work_.execution()))) {
            work_.append(condition);
            return;
        }
        if (condition.scope || certify(condition.subject, condition.property, condition.truth) != Verdict::Proven)
            throw Unsupported{};
    }
    void require_open(const Expression &a, Property p) {
        if (certify(a, p, true) != Verdict::Proven) throw Unsupported{};
    }
    std::vector<Condition> outer_conditions() {
        std::vector<Condition> conditions;
        for (const auto &condition : work_.conditions())
            if (!take(semantics::detail::condition_occurs_free(condition, domain_.variable, work_.execution())))
                conditions.push_back(condition);
        return conditions;
    }
    Result result(Expression value, const std::vector<Condition> &extra = {}) {
        for (const auto &condition : extra) accept(condition);
        auto conditions = outer_conditions();
        work_.measure_output(value);
        return Access::result(conditions.empty() ? ResultKind::Value : ResultKind::Conditional,
            std::move(value), std::move(conditions));
    }
    std::optional<Expression> erf_span(const Expression &primitive) {
        const auto term = primitive.kind() == Kind::Multiply ? take(primitive.child(1)) : primitive;
        if (term.function() != Function::Erf || detail::ExpressionAccess::get(primitive)->has_approximation ||
            detail::ExpressionAccess::get(domain_.lower)->has_approximation ||
            detail::ExpressionAccess::get(domain_.upper)->has_approximation ||
            infinite(domain_.lower) || infinite(domain_.upper)) return std::nullopt;
        const auto scale = primitive.kind() == Kind::Multiply ? take(primitive.child(0)) : work_.one();
        if (work_.depends(scale, domain_.variable) || !global(scale, Property::Finite)) return std::nullopt;
        const auto argument = take(term.child(0));
        const auto low = endpoint(argument, domain_.lower, LimitDirection::FromAbove);
        const auto high = endpoint(argument, domain_.upper, LimitDirection::FromBelow);
        if (!global(low, Property::Real) || !global(high, Property::Real)) return std::nullopt;
        const auto coefficient = radical_scale(scale);
        const auto upper = call(Function::Erf, radical_scale(high));
        if (take(detail::structural_equal(low, work_.negative(high), work_.execution())))
            return mul(mul(number(2), coefficient), upper);
        return mul(coefficient, sub(upper, call(Function::Erf, radical_scale(low))));
    }
    Expression radical_scale(const Expression &value) {
        if ((value.kind() != Kind::Multiply && value.kind() != Kind::Divide && value.kind() != Kind::Negate) ||
            detail::ExpressionAccess::get(value)->has_approximation) return value;
        const bool negative = global(value, Property::Negative);
        if (!negative && !global(value, Property::Positive)) return value;
        // Cancel squares in the rational ring, retaining the proven sign of the product.
        const auto two = number(2);
        const auto square = [&](const auto &self, const Expression &a) -> Expression {
            detail::Recursion recursion(work_.execution());
            if (!recursion) throw recursion.error();
            work_.step();
            if (a.kind() == Kind::Negate) return self(self, take(a.child(0)));
            if (a.kind() == Kind::Multiply || a.kind() == Kind::Divide)
                return work_.arithmetic(a.kind(), self(self, take(a.child(0))), self(self, take(a.child(1))));
            if (a.function() == Function::Sqrt) return take(a.child(0));
            return work_.arithmetic(Kind::Power, a, two);
        };
        const auto reduced = take(algebra::cancel(square(square, value), context()));
        if (!reduced.conditions().empty()) return value;
        auto magnitude = root(work_.normal(reduced.expression()));
        if (detail::ExpressionAccess::get(magnitude)->occurrences >= detail::ExpressionAccess::get(value)->occurrences)
            return value;
        return negative ? work_.negative(magnitude) : magnitude;
    }
    Expression endpoint(const Expression &body, const Expression &point, LimitDirection side) {
        const auto request = take(lmcas::limit(body, {domain_.variable, point, BindingDomain::Real, side}, context()));
        const auto answer = take(calculus::limit(request, context()));
        const auto *value = std::get_if<Result>(&answer);
        if (!value || value->kind() == ResultKind::Unevaluated) throw Unsupported{};
        for (const auto &condition : value->conditions()) accept(condition);
        return value->expression();
    }
    std::optional<std::vector<Expression>> affine_coefficients(const Expression &a) {
        const auto coefficients = take(algebra::coefficients(a, domain_.variable,
            algebra::CoefficientDomain::Symbolic, context()));
        if (!coefficients || coefficients->coefficients.size() > 2) return std::nullopt;
        auto values = coefficients->coefficients;
        values.resize(2, number(0));
        for (const auto &condition : coefficients->conditions) accept(condition);
        return values;
    }
    std::size_t complexity(const Expression &a) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        work_.step();
        if (!work_.depends(a, domain_.variable)) return 0;
        std::size_t count = 1;
        for (std::size_t i = 0; i < a.child_count(); ++i) count += complexity(take(a.child(i)));
        return count;
    }
    void append_cut(const Expression &point, std::vector<Expression> &cuts) {
        if (compare(domain_.lower, point) < 0 && compare(point, domain_.upper) < 0) {
            take(work_.execution().terms(cuts.size() + 1));
            cuts.push_back(point);
        }
    }
    void trig_zeros(Function function, const Expression &argument, std::vector<Expression> &cuts, bool full_period = false) {
        if (infinite(domain_.lower) || infinite(domain_.upper)) throw Unsupported{};
        const auto affine = affine_coefficients(argument);
        if (!affine) throw Unsupported{};
        const auto &a = (*affine)[1];
        if (work_.is_zero(a)) return;
        const auto pi = call(Function::Acos, number(-1));
        const auto offset = function == Function::Cos ? div(pi, number(2)) : number(0);
        const auto period = full_period ? mul(number(2), pi) : pi;
        auto lo = at(argument, domain_.variable, domain_.lower);
        auto hi = at(argument, domain_.variable, domain_.upper);
        if (compare(lo, hi) > 0) std::swap(lo, hi);
        auto index = floor_ratio(sub(lo, offset), period);
        if (!detail::number(index) || !detail::number(index)->is_integer()) throw Unsupported{};
        for (;;) {
            work_.step();
            const auto phase = add(offset, mul(index, period));
            if (compare(phase, hi) >= 0) break;
            if (compare(phase, lo) > 0) append_cut(div(sub(phase, (*affine)[0]), a), cuts);
            index = add(index, number(1));
        }
    }
    Expression log_preimage(Expression argument) {
        auto level = work_.zero();
        while (argument.function() == Function::Ln || argument.function() == Function::Log10) {
            work_.step();
            level = argument.function() == Function::Ln ? call(Function::Exp, level) :
                work_.arithmetic(Kind::Power, number(10), level);
            argument = take(argument.child(0));
        }
        return sub(argument, level);
    }
    void zeros(const Expression &a, std::vector<Expression> &cuts) {
        work_.step();
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (!work_.depends(a, domain_.variable) || global(a, Property::Nonzero)) return;
        if (a.kind() == Kind::Multiply || a.kind() == Kind::Divide) {
            zeros(take(a.child(0)), cuts);
            zeros(take(a.child(1)), cuts);
            return;
        }
        if (a.kind() == Kind::Negate || a.kind() == Kind::Power || a.function() == Function::Sqrt ||
            a.function() == Function::Abs) {
            zeros(take(a.child(0)), cuts);
            return;
        }
        if (a.function() == Function::Sin || a.function() == Function::Cos) {
            trig_zeros(*a.function(), take(a.child(0)), cuts);
            return;
        }
        if (a.function() == Function::Ln || a.function() == Function::Log10) {
            zeros(log_preimage(a), cuts);
            return;
        }
        if (a.function() == Function::Exp || a.function() == Function::Cosh) return;
        if (a.function() == Function::Tan || a.function() == Function::Cot) {
            trig_zeros(Function::Sin, take(a.child(0)), cuts);
            trig_zeros(Function::Cos, take(a.child(0)), cuts);
            return;
        }
        if (positive_structure(a, true)) return;
        std::vector<Expression> generators;
        collect_generators(a, generators);
        for (const auto &generator : generators) {
            if (generator.function() == Function::Sqrt) {
                const auto t = fresh(a);
                const auto replaced = take(substitute(a, take(rule(generator, t, context())), context()));
                try {
                    algebra::polynomial_detail::RationalProjection projection(
                        t, context(), algebra::CoefficientDomain::Symbolic);
                    auto fraction = projection.input(replaced);
                    const auto q = take(generator.child(0));
                    const auto reduced = projection.work().division(std::move(fraction.numerator),
                        {work_.negative(q), work_.zero(), work_.one()}, false,
                        algebra::CoefficientDomain::Symbolic);
                    const auto &c = reduced.remainder;
                    const auto constant = c.empty() ? work_.zero() : c[0];
                    const auto linear = c.size() > 1 ? c[1] : work_.zero();
                    // Reducing modulo t^2=q exposes A+B*sqrt(q) before taking its norm.
                    const auto norm = work_.expanded(sub(mul(constant, constant), mul(mul(linear, linear), q)));
                    if (work_.is_zero(norm)) continue;
                    zeros(norm, cuts);
                    for (const auto &condition : projection.work().premises()) accept(condition);
                    return;
                } catch (const Unsupported &) { continue; }
            }
            if (generator.function() != Function::Sin && generator.function() != Function::Cos) continue;
            const auto phase = take(generator.child(0));
            const auto sine = call(Function::Sin, phase), cosine = call(Function::Cos, phase);
            const auto rest = at(at(a, sine, number(0)), cosine, number(0));
            const auto a_coefficient = sub(at(at(a, sine, number(1)), cosine, number(0)), rest);
            const auto b_coefficient = sub(at(at(a, sine, number(0)), cosine, number(1)), rest);
            if (work_.depends(rest, domain_.variable) || work_.depends(a_coefficient, domain_.variable) ||
                work_.depends(b_coefficient, domain_.variable) || !global(rest, Property::Real) ||
                !global(a_coefficient, Property::Real) || !global(b_coefficient, Property::Real) ||
                !work_.is_zero(work_.expanded(sub(a,
                    add(rest, add(mul(a_coefficient, sine), mul(b_coefficient, cosine))))))) continue;
            const auto square = add(mul(a_coefficient, a_coefficient), mul(b_coefficient, b_coefficient));
            if (!global(square, Property::Positive)) continue;
            const auto discriminant = sub(square, mul(rest, rest));
            if (global(discriminant, Property::Nonnegative, false)) return;
            if (!global(discriminant, Property::Nonnegative)) continue;
            if (work_.is_zero(rest)) {
                const auto shift = phase_shift(b_coefficient, a_coefficient);
                trig_zeros(Function::Sin, add(phase, shift), cuts);
            } else {
                const auto angle = call(Function::Acos, div(work_.negative(rest), root(square)));
                const auto shifted = sub(phase, phase_shift(a_coefficient, b_coefficient));
                trig_zeros(Function::Sin, sub(shifted, angle), cuts, true);
                trig_zeros(Function::Sin, add(shifted, angle), cuts, true);
            }
            return;
        }
        if (const auto square = radical_square(a)) {
            zeros(*square, cuts);
            return;
        }
        const auto coefficients = take(algebra::coefficients(a, domain_.variable,
            algebra::CoefficientDomain::Symbolic, context()));
        if (coefficients) {
            for (const auto &condition : coefficients->conditions) accept(condition);
            const auto &c = coefficients->coefficients;
            if (c.size() < 2) return;
            if (c.size() == 2 && global(c[1], Property::Nonzero)) {
                append_cut(div(work_.negative(c[0]), c[1]), cuts);
                return;
            }
            if (c.size() == 3 && global(c[2], Property::Nonzero)) {
                const auto discriminant = sub(mul(c[1], c[1]), mul(number(4), mul(c[0], c[2])));
                if (global(discriminant, Property::Nonnegative, false)) return;
                if (global(discriminant, Property::Nonnegative)) {
                    const auto radical = root(discriminant), denominator = mul(number(2), c[2]);
                    append_cut(div(sub(work_.negative(c[1]), radical), denominator), cuts);
                    append_cut(div(add(work_.negative(c[1]), radical), denominator), cuts);
                    return;
                }
            }
        }
        try {
            algebra::polynomial_detail::RationalProjection projection(domain_.variable, context());
            auto fraction = projection.input(a);
            for (const auto &condition : projection.work().premises()) accept(condition);
            if (fraction.numerator.size() > 1) {
                const auto roots = take(detail::AlgebraicRoot::create_batch(
                    projection.work().square_free(std::move(fraction.numerator)), true, work_.execution()));
                for (const auto &point : roots) append_cut(point, cuts);
            }
            return;
        } catch (const Unsupported &) {}
        // A known nonzero sign on this entire open chart also proves the
        // absence of cuts, unlike a single point or a neighborhood test.
        if (polynomial_positive(a) || polynomial_positive(work_.negative(a))) return;
        throw Unsupported{};
    }
    void boundaries(const Expression &a, std::vector<Expression> &cuts) {
        work_.step();
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (!work_.depends(a, domain_.variable) || a.binding_scope()) return;
        if (a.kind() == Kind::LogicalAnd || a.kind() == Kind::LogicalOr || a.kind() == Kind::LogicalImplies) {
            const auto left = take(a.child(0));
            boundaries(left, cuts);
            const bool reach = a.kind() != Kind::LogicalOr;
            if (certify(left, Property::Truth, !reach) == Verdict::Proven) return;
            if (certify(left, Property::Truth, reach) == Verdict::Proven) {
                boundaries(take(a.child(1)), cuts);
                return;
            }
            const std::vector<Condition> path{{left, Property::Truth, reach}};
            try {
                detail::AssumptionScope branch(context(), path);
                semantics::detail::ScopedFacts facts(context());
                boundaries(take(a.child(1)), cuts);
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::ConflictingRules) throw;
            }
            return;
        }
        if (a.kind() == Kind::Divide) zeros(take(a.child(1)), cuts);
        if (a.kind() == Kind::Power) {
            const auto exponent = take(a.child(1));
            const auto *n = detail::number(exponent);
            if (!n || !n->is_integer() || n->is_negative() || n->is_zero()) zeros(take(a.child(0)), cuts);
        }
        if (a.kind() == Kind::Relation) zeros(sub(take(a.child(0)), take(a.child(1))), cuts);
        if (a.function() == Function::Ln || a.function() == Function::Log10 ||
            a.function() == Function::Sqrt || a.function() == Function::Abs) {
            auto argument = take(a.child(0));
            if (a.function() == Function::Sqrt) {
                const auto rewritten = radical_square(argument);
                if (rewritten) argument = *rewritten;
            }
            zeros(argument, cuts);
        }
        if (a.function() == Function::Tan || a.function() == Function::Sec)
            trig_zeros(Function::Cos, take(a.child(0)), cuts);
        if (a.function() == Function::Cot || a.function() == Function::Csc)
            trig_zeros(Function::Sin, take(a.child(0)), cuts);
        for (std::size_t i = 0; i < a.child_count(); ++i) boundaries(take(a.child(i)), cuts);
    }
    bool circular_positive(const Expression &a, bool strict) {
        std::vector<Expression> generators;
        collect_generators(a, generators);
        const auto property = strict ? Property::Positive : Property::Nonnegative;
        for (const auto &generator : generators) {
            if (generator.function() != Function::Sin && generator.function() != Function::Cos) continue;
            const auto zero_value = at(a, generator, number(0));
            const auto one_value = at(a, generator, number(1));
            if (work_.depends(zero_value, domain_.variable) || work_.depends(one_value, domain_.variable) ||
                !global(zero_value, Property::Finite) || !global(one_value, Property::Finite) ||
                !global(zero_value, property) || !global(one_value, property) ||
                certify(take(generator.child(0)), Property::Real, true) != Verdict::Proven) continue;
            // A+B*u^2 interpolates between A and A+B for real sine/cosine.
            const auto reconstructed = add(zero_value,
                mul(sub(one_value, zero_value), mul(generator, generator)));
            if ((take(detail::structural_equal(a, reconstructed, work_.execution())) ||
                 work_.is_zero(work_.expanded(sub(a, reconstructed)))) &&
                certify(a, Property::Real, true) == Verdict::Proven) return true;
        }
        return false;
    }
    bool positive_structure(const Expression &a, bool strict) {
        const auto holds = [&](const Expression &value, bool positive) {
            return certify(value, positive ? Property::Positive : Property::Nonnegative, true) == Verdict::Proven;
        };
        if ((a.kind() == Kind::Add || a.kind() == Kind::Subtract) && circular_positive(a, strict))
            return true;
        if (a.kind() == Kind::Add) {
            const auto left = take(a.child(0)), right = take(a.child(1));
            return (holds(left, strict) && holds(right, false)) ||
                (holds(left, false) && holds(right, strict));
        }
        if (a.kind() == Kind::Multiply || a.kind() == Kind::Divide)
            return holds(take(a.child(0)), strict) && holds(take(a.child(1)), true);
        if (a.kind() == Kind::Power) {
            const auto base = take(a.child(0)), exponent = take(a.child(1));
            const auto *n = detail::number(exponent);
            if (n && n->is_finite() && n->is_integer()) {
                const auto halves = take(detail::Number::integer_divmod(*n,
                    take(detail::Number::integer(2, work_.execution())), work_.execution()));
                if (halves[1].is_zero()) {
                    // Real even powers are nonnegative on their defined domain.
                    return certify(base, Property::Real, true) == Verdict::Proven &&
                        ((!strict && !n->is_negative() && !n->is_zero()) ||
                         certify(base, Property::Nonzero, true) == Verdict::Proven);
                }
            }
            return holds(base, true) && global(exponent, Property::Real);
        }
        if (a.function() == Function::Ln || a.function() == Function::Log10)
            return holds(log_preimage(a), strict);
        if (a.function() == Function::Exp) return certify(take(a.child(0)), Property::Real, true) == Verdict::Proven;
        if (a.function() == Function::Sqrt) return holds(take(a.child(0)), strict);
        if (a.function() == Function::Abs)
            return certify(take(a.child(0)), Property::Real, true) == Verdict::Proven &&
                (!strict || certify(take(a.child(0)), Property::Nonzero, true) == Verdict::Proven);
        return false;
    }
    bool polynomial_positive(const Expression &a) {
        const auto coefficients = take(algebra::coefficients(a, domain_.variable,
            algebra::CoefficientDomain::Symbolic, context()));
        if (!coefficients) return false;
        if (infinite(domain_.lower) || infinite(domain_.upper)) {
            if (!work_.is_zero(domain_.lower)) return false;
            bool strict = false;
            for (const auto &c : coefficients->coefficients) {
                if (!global(c, Property::Nonnegative)) return false;
                strict |= global(c, Property::Positive);
            }
            return strict;
        }
        const auto span = sub(domain_.upper, domain_.lower);
        if (!positive(span)) return false;
        const auto transformed = at(a, domain_.variable, add(domain_.lower, mul(span, domain_.variable)));
        const auto shifted = take(algebra::coefficients(transformed, domain_.variable,
            algebra::CoefficientDomain::Symbolic, context()));
        if (!shifted || shifted->coefficients.empty()) return false;
        const auto &values = shifted->coefficients;
        const auto degree = values.size() - 1;
        bool strict = false;
        for (std::size_t k = 0; k <= degree; ++k) {
            auto coefficient = values[0], ratio = number(1);
            for (std::size_t i = 1; i <= k; ++i) {
                work_.step();
                const auto numerator = take(numbers::from_unsigned(k - i + 1, context()));
                const auto denominator = take(numbers::from_unsigned(degree - i + 1, context()));
                ratio = mul(ratio, div(numerator, denominator));
                coefficient = add(coefficient, mul(values[i], ratio));
            }
            if (!global(coefficient, Property::Nonnegative)) return false;
            strict |= global(coefficient, Property::Positive);
        }
        return strict;
    }
    Verdict certify(const Expression &a, Property p, bool truth) {
        work_.step();
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (global(a, p, truth)) return Verdict::Proven;
        if (!work_.depends(a, domain_.variable)) return Verdict::Undetermined;
        if (p == Property::Truth) {
            if (const auto operation = a.relation_op()) {
                const auto left = take(a.child(0)), right = take(a.child(1));
                if (certify(left, Property::Finite, true) != Verdict::Proven ||
                    certify(right, Property::Finite, true) != Verdict::Proven) return Verdict::Undetermined;
                switch (*operation) {
                case RelationOp::Equal:
                    return certify(sub(left, right), truth ? Property::Zero : Property::Nonzero, true);
                case RelationOp::NotEqual:
                    return certify(sub(left, right), truth ? Property::Nonzero : Property::Zero, true);
                case RelationOp::Greater: return certify(sub(left, right), Property::Positive, truth);
                case RelationOp::GreaterEqual: return certify(sub(left, right), Property::Nonnegative, truth);
                case RelationOp::Less: return certify(sub(right, left), Property::Positive, truth);
                case RelationOp::LessEqual: return certify(sub(right, left), Property::Nonnegative, truth);
                }
            }
            if (a.kind() == Kind::LogicalNot)
                return certify(take(a.child(0)), Property::Truth, !truth);
            if (a.kind() == Kind::LogicalAnd || a.kind() == Kind::LogicalOr) {
                const auto holds = [&](std::size_t index) {
                    return certify(take(a.child(index)), Property::Truth, truth) == Verdict::Proven;
                };
                const bool both = (a.kind() == Kind::LogicalAnd) == truth;
                const bool valid = both ? holds(0) && holds(1) : holds(0) || holds(1);
                return valid ? Verdict::Proven : Verdict::Undetermined;
            }
            return Verdict::Undetermined;
        }
        if (p == Property::Nonzero && a.kind() == Kind::Complex) {
            const auto real = take(a.child(0)), imaginary = take(a.child(1));
            if (certify(real, Property::Real, true) == Verdict::Proven &&
                certify(imaginary, Property::Real, true) == Verdict::Proven)
                return certify(add(mul(real, real), mul(imaginary, imaginary)), p, truth);
        }
        if (truth && (p == Property::Positive || p == Property::Nonnegative || p == Property::Nonzero) &&
            positive_structure(a, p != Property::Nonnegative)) return Verdict::Proven;
        const auto rational = [&](solve::InequalityRelation relation) -> bool {
            const auto region = take(solve::rational_inequality(a, domain_.variable, relation, context()));
            if (!region) return false;
            const auto interval = take(sets::interval(domain_.lower, domain_.upper, false, false, context()));
            const auto proof = take(sets::subset(interval, region->intervals, context()));
            if (proof.verdict() != Verdict::Proven) return false;
            for (const auto &condition : region->conditions) accept(condition);
            for (const auto &condition : proof.conditions()) accept(condition);
            return true;
        };
        if (p == Property::Positive && rational(truth ? solve::InequalityRelation::Greater : solve::InequalityRelation::LessEqual))
            return Verdict::Proven;
        if (p == Property::Nonnegative && rational(truth ? solve::InequalityRelation::GreaterEqual : solve::InequalityRelation::Less))
            return Verdict::Proven;
        if (truth && (p == Property::Positive || p == Property::Nonnegative || p == Property::Nonzero) &&
            polynomial_positive(a)) return Verdict::Proven;
        if (truth && p == Property::Nonnegative) {
            if (const auto square = radical_square(a))
                if (certify(*square, Property::Real, true) == Verdict::Proven) return Verdict::Proven;
        }
        if (p == Property::Nonzero || p == Property::Positive || p == Property::Nonnegative) {
            try {
                std::vector<Expression> cuts;
                zeros(a, cuts);
                if (!cuts.empty()) return Verdict::Undetermined;
                if (certify(a, Property::Real, true) != Verdict::Proven ||
                    certify(a, Property::Defined, true) != Verdict::Proven) return Verdict::Undetermined;
                const auto relation = p == Property::Nonzero ? (truth ? RelationOp::NotEqual : RelationOp::Equal) :
                    p == Property::Positive ? (truth ? RelationOp::Greater : RelationOp::LessEqual) :
                    (truth ? RelationOp::GreaterEqual : RelationOp::Less);
                const auto predicate = take(relations::relation(relation, a, number(0), context()));
                return take(detail::predicate_near(predicate,
                    {domain_.variable, domain_.lower, BindingDomain::Real, LimitDirection::FromAbove}, context()));
            } catch (const Unsupported &) { return Verdict::Undetermined; }
        }
        if (!truth || (p != Property::Real && p != Property::Defined && p != Property::Finite)) return Verdict::Undetermined;
        const auto holds = [&](const Expression &value, Property property) { return certify(value, property, true) == Verdict::Proven; };
        const auto child = [&](std::size_t index) { return take(a.child(index)); };
        bool valid = false;
        switch (a.kind()) {
        case Kind::Symbol: valid = work_.equal(a, domain_.variable); break;
        case Kind::Complex:
            valid = p == Property::Real ? holds(child(0), Property::Real) && holds(child(1), Property::Zero) :
                holds(child(0), Property::Finite) && holds(child(1), Property::Finite);
            break;
        case Kind::Negate: valid = holds(child(0), p); break;
        case Kind::Add: case Kind::Subtract: case Kind::Multiply: valid = holds(child(0), p) && holds(child(1), p); break;
        case Kind::NaryAdd: case Kind::NaryMultiply:
            valid = true;
            for (std::size_t i = 0; valid && i < a.child_count(); ++i) valid = holds(child(i), p);
            break;
        case Kind::Divide: valid = holds(child(0), p) && holds(child(1), p) && holds(child(1), Property::Nonzero); break;
        case Kind::Power: {
            const auto exponent = child(1), base = child(0);
            const auto *n = detail::number(exponent);
            valid = holds(base, p) && holds(exponent, Property::Real) &&
                ((n && n->is_integer()) ? ((!n->is_negative() && !n->is_zero()) || holds(base, Property::Nonzero)) :
                 holds(base, Property::Positive));
            break;
        }
        case Kind::Piecewise: {
            const auto selected = select(a);
            if (!take(detail::structural_equal(selected, a, work_.execution()))) valid = holds(selected, p);
            break;
        }
        case Kind::Call: {
            if (!a.function()) break;
            const auto f = *a.function();
            if (f == Function::Atan2 && a.child_count() == 2) {
                valid = holds(child(0), Property::Real) && holds(child(1), Property::Real) &&
                    holds(add(mul(child(0), child(0)), mul(child(1), child(1))), Property::Nonzero);
                break;
            }
            if (f == Function::Arg && a.child_count() == 1) {
                valid = holds(child(0), Property::Finite) && holds(child(0), Property::Nonzero);
                break;
            }
            if (a.child_count() != 1 || !holds(child(0), Property::Real)) break;
            if (f == Function::Sqrt) valid = holds(child(0), Property::Nonnegative);
            else if (f == Function::Ln || f == Function::Log10) valid = holds(child(0), Property::Positive);
            else if (f == Function::Tan || f == Function::Sec) valid = holds(call(Function::Cos, child(0)), Property::Nonzero);
            else if (f == Function::Cot || f == Function::Csc) valid = holds(call(Function::Sin, child(0)), Property::Nonzero);
            else if (f == Function::Sin || f == Function::Cos || f == Function::Exp || f == Function::Abs ||
                f == Function::Atan || f == Function::Asinh || f == Function::Sinh || f == Function::Cosh || f == Function::Tanh)
                valid = holds(child(0), Property::Finite);
            break;
        }
        default: break;
        }
        return valid ? Verdict::Proven : Verdict::Undetermined;
    }
    Expression rebuild(const Expression &a, std::vector<Expression> children) {
        return take(detail::rebuild_structure(a, std::move(children), work_.execution()));
    }
    Expression select(const Expression &a) {
        work_.step();
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (a.binding_scope() || !work_.depends(a, domain_.variable)) return a;
        if (a.precision()) throw Unsupported{};
        if (a.kind() == Kind::Piecewise) {
            // A germ fixes the active branch on a chart whose guards have no interior boundary.
            std::vector<Expression> cuts;
            for (std::size_t i = 1; i < a.child_count(); i += 2) boundaries(take(a.child(i)), cuts);
            if (!cuts.empty()) throw Unsupported{};
            const auto index = take(detail::select_piecewise_near(a,
                {domain_.variable, domain_.lower, BindingDomain::Real, LimitDirection::FromAbove}, context()));
            if (!index) throw Unsupported{};
            return select(take(a.child(*index)));
        }
        if (a.function() == Function::Abs) {
            auto argument = select(take(a.child(0)));
            if (certify(argument, Property::Nonnegative, true) == Verdict::Proven) return argument;
            if (certify(argument, Property::Nonnegative, false) == Verdict::Proven) return work_.negative(argument);
            throw Unsupported{};
        }
        if (a.function() == Function::Sqrt) {
            const auto square = radical_square(take(a.child(0)));
            if (square) return select(call(Function::Abs, *square));
        }
        std::vector<Expression> children;
        for (std::size_t i = 0; i < a.child_count(); ++i) children.push_back(select(take(a.child(i))));
        return children.empty() ? a : work_.normal(rebuild(a, std::move(children)));
    }
    Expression trig_product(const Expression &left, const Expression &right) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        work_.step();
        if (left.kind() == Kind::Add || left.kind() == Kind::Subtract)
            return work_.arithmetic(left.kind(), trig_product(take(left.child(0)), right),
                trig_product(take(left.child(1)), right));
        if (right.kind() == Kind::Add || right.kind() == Kind::Subtract)
            return work_.arithmetic(right.kind(), trig_product(left, take(right.child(0))),
                trig_product(left, take(right.child(1))));
        if (left.kind() == Kind::Multiply && !work_.depends(take(left.child(0)), domain_.variable))
            return mul(take(left.child(0)), trig_product(take(left.child(1)), right));
        if (right.kind() == Kind::Multiply && !work_.depends(take(right.child(0)), domain_.variable))
            return mul(take(right.child(0)), trig_product(left, take(right.child(1))));
        const auto identity = take(detail::circular_product(left, right, work_.execution()));
        return identity ? work_.expanded(*identity) : work_.expanded(mul(left, right));
    }
    Expression trig_expand(const Expression &a) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        work_.step();
        if (a.kind() == Kind::Multiply)
            return trig_product(trig_expand(take(a.child(0))), trig_expand(take(a.child(1))));
        if (a.kind() == Kind::Power) {
            const auto exponent = take(a.child(1));
            const auto *n = detail::number(exponent);
            if (n && n->is_integer() && !n->is_negative()) {
                auto remaining = exponent, value = number(1), base = trig_expand(take(a.child(0)));
                while (!work_.is_zero(remaining)) {
                    work_.step();
                    value = trig_product(value, base);
                    remaining = sub(remaining, number(1));
                }
                return value;
            }
        }
        if (a.binding_scope() || a.child_count() == 0) return a;
        std::vector<Expression> children;
        for (std::size_t i = 0; i < a.child_count(); ++i) children.push_back(trig_expand(take(a.child(i))));
        return work_.expanded(rebuild(a, std::move(children)));
    }
    std::optional<Expression> radical_square(const Expression &a) {
        if (a.kind() == Kind::Power && work_.equal(take(a.child(1)), number(2))) return take(a.child(0));
        if (a.function() == Function::Sin || a.function() == Function::Cos) {
            const auto affine = affine_coefficients(take(a.child(0)));
            if (affine && global((*affine)[1], Property::Real) &&
                global((*affine)[1], Property::Nonzero)) return std::nullopt;
        }
        std::vector<Expression> generators;
        collect_generators(a, generators);
        for (const auto &generator : generators) {
            if (generator.function() != Function::Sin && generator.function() != Function::Cos) continue;
            if (generator.function() == Function::Cos && !a.precision() && !generator.precision()) {
                const auto phase = take(generator.child(0));
                if (global(phase, Property::Real)) {
                    const auto t = fresh(a);
                    const auto coefficients = take(algebra::coefficients(at(a, generator, t), t,
                        algebra::CoefficientDomain::Symbolic, context()));
                    if (coefficients && coefficients->coefficients.size() == 2) {
                        const auto &c = coefficients->coefficients;
                        if (!work_.depends(c[0], domain_.variable) && !work_.depends(c[1], domain_.variable) &&
                            global(c[0], Property::Finite) && global(c[0], Property::Nonnegative)) {
                            const bool sine = work_.is_zero(add(c[0], c[1]));
                            const bool cosine = !sine && work_.is_zero(sub(c[0], c[1]));
                            if (sine || cosine) {
                                for (const auto &condition : coefficients->conditions) accept(condition);
                                // The common amplitude scales the real half-angle square.
                                return mul(root(mul(number(2), c[0])),
                                    call(sine ? Function::Sin : Function::Cos, div(phase, number(2))));
                            }
                        }
                    }
                }
            }
            for (const auto &angle : {take(generator.child(0)), div(take(generator.child(0)), number(2))}) {
                const auto sine = call(Function::Sin, angle), cosine = call(Function::Cos, angle);
                for (const auto &candidate : {mul(sine, cosine), sub(sine, cosine), add(sine, cosine),
                    mul(root(number(2)), sine), mul(root(number(2)), cosine)}) {
                    if (work_.is_zero(trig_expand(sub(a, mul(candidate, candidate))))) return candidate;
                }
            }
        }
        return std::nullopt;
    }
    void collect_generators(const Expression &a, std::vector<Expression> &generators) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        work_.step();
        if (!work_.depends(a, domain_.variable) || a.binding_scope()) return;
        if (a.function()) generators.push_back(a);
        for (std::size_t i = 0; i < a.child_count(); ++i) collect_generators(take(a.child(i)), generators);
    }
    template<class F>
    void visit_endpoints(const Expression &body, F visit) {
        detail::AssumptionScope coordinate(context(), domain_.variable, BindingDomain::Real);
        for (const auto &segment : partition(body)) {
            RealIntegral local({domain_.variable, segment.lower, segment.upper}, context());
            local.require_open(body, Property::Real);
            local.require_open(body, Property::Defined);
            const auto selected = local.select(body);
            const auto premises = local.outer_conditions();
            {
                detail::AssumptionScope scope(context(), premises);
                visit(local, selected, segment.lower, 1);
                visit(local, selected, segment.upper, -1);
            }
            for (const auto &condition : premises) accept(condition);
        }
    }
    std::vector<detail::IntegralOrder> local_orders(const Expression &body, const Expression &point, int side) {
        const auto t = fresh(body);
        detail::AssumptionScope scope(context(), t, BindingDomain::Real);
        const bool tail = infinite(point);
        const auto coordinate = tail ? div(number(point.number_properties()->signbit ? -1 : 1), t) :
            side > 0 ? add(point, t) : sub(point, t);
        auto density = take(substitute(body, take(rule(domain_.variable, coordinate, context())), context()));
        if (tail) density = take(divide(density, take(power(t, number(2), context())), context()));
        try {
            return analysis::series_detail::integral_orders(density, t, context());
        } catch (const Unsupported &) {
            // The real Taylor expansion also covers inverse functions for
            // which a scale series is unavailable. It gives a majorant only.
            const auto growth = take(detail::power_log_growth(density,
                {t, number(0), BindingDomain::Real, LimitDirection::FromAbove}, context()));
            if (!growth || !growth->integrable) throw;
            return {};
        }
    }
    bool absolute_integrable(const Expression &body, const Expression &majorant) {
        try { integrable(body, true); return true; } catch (const Unsupported &) {}
        try {
            integrable(majorant, true);
            require_open(body, Property::Real);
            require_open(body, Property::Defined);
            require_open(body, Property::Nonnegative);
            require_open(relation_normal(sub(majorant, body)), Property::Nonnegative);
            return true;
        } catch (const Unsupported &) { return false; }
    }
    std::optional<Result> evaluate(const Expression &body, const IntegrationDomain &domain) {
        const auto value = take(calculus::integrate(take(integral(body, domain, context())), context()));
        if (value.kind() == ResultKind::Unevaluated) return std::nullopt;
        return value;
    }
    Expression transformed_normal(const Expression &body, const Expression &variable) {
        const auto reduced = take(algebra::cancel(body, context()));
        for (const auto &condition : reduced.conditions()) work_.append(condition);
        auto ring = take(algebra::algebraize({reduced.expression()}, {variable},
            algebra::AlgebraizationPolicy::DependentCalls, context()));
        if (!ring || ring->restoration.empty()) return work_.expanded(reduced.expression());
        for (const auto &condition : ring->conditions) work_.append(condition);
        auto value = ring->expressions.front();
        const auto append = [&](const std::vector<Condition> &conditions) {
            for (const auto &condition : conditions)
                work_.append(take(semantics::substitute(condition, ring->restoration, context())));
        };
        // Cancel rational coefficients before expanding products with function
        // atoms; expansion alone hides coefficient factors across separate terms.
        for (const auto &replacement : ring->restoration) {
            work_.step();
            if (!work_.depends(value, replacement.left())) continue;
            const auto coefficients = take(algebra::coefficients(value, replacement.left(),
                algebra::CoefficientDomain::Symbolic, context()));
            if (!coefficients) continue;
            append(coefficients->conditions);
            auto polynomial = number(0);
            for (auto it = coefficients->coefficients.rbegin(); it != coefficients->coefficients.rend(); ++it) {
                work_.step();
                const auto coefficient = take(algebra::cancel(*it, context()));
                append(coefficient.conditions());
                polynomial = add(mul(polynomial, replacement.left()), coefficient.expression());
            }
            value = std::move(polynomial);
        }
        return work_.expanded(take(substitute(value, ring->restoration, context())));
    }
    std::optional<Result> transformed_integral(const Expression &source, const Expression &body, const IntegrationDomain &domain) {
        if (work_.depends(body, domain_.variable)) return std::nullopt;
        // Source holes and branches remain obligations even when a Jacobian
        // cancels them in the new coordinate.
        require_open(source, Property::Defined);
        require_open(source, Property::Real);
        const auto value = [&] {
            detail::AssumptionScope coordinate(context(), domain.variable, BindingDomain::Real);
            return evaluate(transformed_normal(body, domain.variable), domain);
        }();
        if (!value) return std::nullopt;
        auto conditions = work_.release_conditions();
        conditions.insert(conditions.end(), value->conditions().begin(), value->conditions().end());
        for (const auto &condition : conditions) {
            if (!take(semantics::detail::condition_occurs_free(condition, domain.variable, work_.execution()))) {
                accept(condition);
                continue;
            }
            const auto proof = take(condition_on_open_interval(condition, domain, context()));
            if (proof.verdict() != Verdict::Proven) throw Unsupported{};
            for (const auto &outer : proof.conditions()) {
                if (take(semantics::detail::condition_occurs_free(outer, domain.variable, work_.execution())))
                    throw Unsupported{};
                accept(outer);
            }
        }
        if (work_.depends(value->expression(), domain.variable)) throw Unsupported{};
        return result(value->expression());
    }
    Expression exponential_coordinate(const Expression &a, const Expression &slope, const Expression &offset, const Expression &t) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (!work_.depends(a, domain_.variable)) return a;
        if (a.function() == Function::Exp) {
            const auto affine = affine_coefficients(take(a.child(0)));
            if (!affine) throw Unsupported{};
            const auto ratio = div((*affine)[1], slope);
            return mul(call(Function::Exp, sub((*affine)[0], mul(ratio, offset))),
                work_.arithmetic(Kind::Power, t, ratio));
        }
        if (work_.equal(a, domain_.variable) || a.binding_scope()) throw Unsupported{};
        std::vector<Expression> children;
        for (std::size_t i = 0; i < a.child_count(); ++i) children.push_back(exponential_coordinate(take(a.child(i)), slope, offset, t));
        return rebuild(a, std::move(children));
    }
    Expression circular_coordinate(const Expression &a, const Expression &phase, const Expression &t, bool half_angle) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (!work_.depends(a, domain_.variable)) return a;
        if (!half_angle && a.kind() == Kind::Power) {
            const auto base = take(a.child(0)), exponent = take(a.child(1));
            const auto *n = detail::number(exponent);
            if ((base.function() == Function::Sin || base.function() == Function::Cos) &&
                work_.equal(take(base.child(0)), phase) && n && n->is_integer()) {
                const auto power_value = div(exponent, number(2));
                const auto *half = detail::number(power_value);
                if (half && half->is_integer()) {
                    const auto square = mul(t, t), denominator = add(number(1), square);
                    const auto value = div(base.function() == Function::Sin ? square : number(1), denominator);
                    return work_.arithmetic(Kind::Power, value, power_value);
                }
            }
        }
        if (a.function() && a.child_count() == 1 && work_.equal(take(a.child(0)), phase)) {
            if (!half_angle) {
                if (a.function() == Function::Tan) return t;
                if (a.function() == Function::Cot) return div(number(1), t);
                return a;
            }
            const auto square = mul(t, t), denominator = add(number(1), square);
            const auto sine = div(mul(number(2), t), denominator), cosine = div(sub(number(1), square), denominator);
            if (a.function() == Function::Sin) return sine;
            if (a.function() == Function::Cos) return cosine;
            if (a.function() == Function::Tan) return div(sine, cosine);
            if (a.function() == Function::Cot) return div(cosine, sine);
            if (a.function() == Function::Sec) return div(number(1), cosine);
            if (a.function() == Function::Csc) return div(number(1), sine);
        }
        if (work_.equal(a, domain_.variable) || a.binding_scope()) return a;
        std::vector<Expression> children;
        for (std::size_t i = 0; i < a.child_count(); ++i)
            children.push_back(circular_coordinate(take(a.child(i)), phase, t, half_angle));
        return work_.normal(rebuild(a, std::move(children)));
    }
    Expression positive_power(const Expression &base, const Expression &exponent) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (!global(exponent, Property::Real)) return work_.arithmetic(Kind::Power, base, exponent);
        if (base.kind() == Kind::Divide || base.kind() == Kind::Multiply) {
            // Canonical rational bases keep reciprocal powers in the same algebraic ring.
            const auto reduced = take(algebra::cancel(base, context()));
            for (const auto &condition : reduced.conditions()) accept(condition);
            if (!take(detail::structural_equal(base, reduced.expression(), work_.execution())))
                return positive_power(reduced.expression(), exponent);
            const auto a = take(base.child(0)), b = take(base.child(1));
            if (certify(a, Property::Positive, true) == Verdict::Proven &&
                certify(b, Property::Positive, true) == Verdict::Proven)
                return work_.arithmetic(base.kind(), positive_power(a, exponent), positive_power(b, exponent));
        }
        if (base.kind() == Kind::Power) {
            const auto inner = take(base.child(0)), power_value = take(base.child(1));
            if (global(power_value, Property::Real) && certify(inner, Property::Positive, true) == Verdict::Proven)
                return positive_power(inner, mul(power_value, exponent));
        }
        return work_.arithmetic(Kind::Power, base, exponent);
    }
    Expression positive_powers(const Expression &a) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (a.kind() == Kind::Piecewise)
            return work_.depends(a, domain_.variable) ? positive_powers(select(a)) : a;
        if (a.kind() == Kind::Power)
            return positive_power(positive_powers(take(a.child(0))), positive_powers(take(a.child(1))));
        if (a.binding_scope() || a.child_count() == 0) return a;
        std::vector<Expression> children;
        for (std::size_t i = 0; i < a.child_count(); ++i) children.push_back(positive_powers(take(a.child(i))));
        return work_.normal(rebuild(a, std::move(children)));
    }
    Expression circular_affine(const Expression &a) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (a.kind() == Kind::Piecewise)
            return work_.depends(a, domain_.variable) ? circular_affine(select(a)) : a;
        if (a.binding_scope() || a.child_count() == 0) return a;
        if (a.function() == Function::Tan || a.function() == Function::Cot ||
            a.function() == Function::Sec || a.function() == Function::Csc) {
            const auto argument = take(a.child(0));
            const auto sine = circular_affine(call(Function::Sin, argument));
            const auto cosine = circular_affine(call(Function::Cos, argument));
            if (a.function() == Function::Tan) return div(sine, cosine);
            if (a.function() == Function::Cot) return div(cosine, sine);
            if (a.function() == Function::Sec) return div(number(1), cosine);
            return div(number(1), sine);
        }
        if (a.function() == Function::Sin || a.function() == Function::Cos) {
            const auto coefficients = affine_coefficients(take(a.child(0)));
            if (coefficients && !work_.is_zero((*coefficients)[0])) {
                const auto variable_part = mul((*coefficients)[1], domain_.variable);
                const auto offset_sine = call(Function::Sin, (*coefficients)[0]);
                const auto offset_cosine = call(Function::Cos, (*coefficients)[0]);
                const auto sine = call(Function::Sin, variable_part), cosine = call(Function::Cos, variable_part);
                return a.function() == Function::Sin ? add(mul(sine, offset_cosine), mul(cosine, offset_sine)) :
                    sub(mul(cosine, offset_cosine), mul(sine, offset_sine));
            }
        }
        std::vector<Expression> children;
        for (std::size_t i = 0; i < a.child_count(); ++i) children.push_back(circular_affine(take(a.child(i))));
        return work_.normal(rebuild(a, std::move(children)));
    }
    Expression logarithm_sum(const Expression &a) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        if (a.kind() == Kind::Add || a.kind() == Kind::Subtract) {
            const auto left = logarithm_sum(take(a.child(0))), right = logarithm_sum(take(a.child(1)));
            if (left.function() == Function::Ln && right.function() == Function::Ln) {
                const auto x = take(left.child(0)), y = take(right.child(0));
                require_open(x, Property::Positive);
                require_open(y, Property::Positive);
                return call(Function::Ln, a.kind() == Kind::Add ? mul(x, y) : div(x, y));
            }
            return work_.arithmetic(a.kind(), left, right);
        }
        return a;
    }
    Expression relation_normal(Expression a) {
        detail::Recursion recursion(work_.execution());
        if (!recursion) throw recursion.error();
        a = logarithm_sum(a);
        a = circular_affine(a);
        if (a.function() == Function::Ln) {
            const auto argument = relation_normal(take(a.child(0)));
            require_open(argument, Property::Positive);
            return call(Function::Ln, argument);
        }
        const auto trig = take(algebra::simplify_trigonometric(a, context()));
        for (const auto &condition : trig.conditions()) accept(condition);
        const auto cancelled = take(algebra::cancel(trig.expression(), context()));
        for (const auto &condition : cancelled.conditions()) accept(condition);
        const auto normalized = take(semantics::detail::polynomial_normal_form(cancelled.expression(), context()));
        for (const auto &condition : normalized.conditions()) accept(condition);
        return work_.normal(normalized.expression());
    }
    std::vector<Expression> reciprocal_scales(const Expression &body) {
        std::vector<Expression> scales{number(1)};
        std::vector<Expression> nodes{body};
        while (!nodes.empty()) {
            auto a = std::move(nodes.back());
            nodes.pop_back();
            const auto coefficients = take(algebra::coefficients(a, domain_.variable,
                algebra::CoefficientDomain::Symbolic, context()));
            if (coefficients && coefficients->coefficients.size() == 3) {
                const auto &c = coefficients->coefficients;
                if (work_.is_zero(c[1]) && positive(c[0]) && positive(c[2])) scales.push_back(root(div(c[0], c[2])));
            }
            for (std::size_t i = 0; i < a.child_count(); ++i) nodes.push_back(take(a.child(i)));
        }
        return scales;
    }
    std::optional<Result> logarithmic_relation(const Expression &body) {
        if (body.function() != Function::Ln) return std::nullopt;
        const auto argument = take(body.child(0));
        if (argument.function() != Function::Sin && argument.function() != Function::Cos) return std::nullopt;
        const auto phase = take(argument.child(0));
        const auto affine = affine_coefficients(phase);
        if (!affine || !global((*affine)[1], Property::Nonzero)) return std::nullopt;
        const auto pi = call(Function::Acos, number(-1)), quarter = div(pi, number(2));
        auto low = at(phase, domain_.variable, domain_.lower);
        auto high = at(phase, domain_.variable, domain_.upper);
        auto slope = (*affine)[1];
        if (compare(low, high) > 0) { std::swap(low, high); slope = work_.negative(slope); }
        if (argument.function() == Function::Cos) {
            low = add(low, quarter);
            high = add(high, quarter);
        }
        const auto period = mul(number(2), pi);
        const auto turns = floor_ratio(low, period);
        if (!detail::number(turns) || !detail::number(turns)->is_integer()) return std::nullopt;
        low = sub(low, mul(turns, period));
        high = sub(high, mul(turns, period));
        const bool first = work_.is_zero(low) && work_.equal(high, quarter);
        const bool second = work_.equal(low, quarter) && work_.equal(high, pi);
        const bool full = work_.is_zero(low) && work_.equal(high, pi);
        if (!first && !second && !full) return std::nullopt;
        integrable(body, true);
        const auto t = fresh(body);
        const auto sine = take(apply(Function::Ln, take(apply(Function::Sin, t, context())), context()));
        const auto cosine = take(apply(Function::Ln, take(apply(Function::Cos, t, context())), context()));
        RealIntegral sine_work({t, number(0), quarter}, context());
        RealIntegral cosine_work({t, number(0), quarter}, context());
        sine_work.integrable(sine, true);
        cosine_work.integrable(cosine, true);
        // Reflection gives Is=Ic. Double angle followed by scaling and the
        // split at pi/2 gives Is+Ic=Is-(pi/2)*ln(2).
        const auto matrix_value = take(matrix(2, 2, {number(1), number(-1), number(0), number(1)}, context()));
        const auto rhs = take(vector({number(0), work_.negative(mul(quarter, call(Function::Ln, number(2))))}, context()));
        const auto solved = take(linear_algebra::solve(matrix_value, rhs, context()));
        if (!solved) return std::nullopt;
        const auto *unique = std::get_if<linear_algebra::UniqueSolution>(&*solved);
        if (!unique) return std::nullopt;
        const auto answer = div(mul(number(full ? 2 : 1), take(unique->values.child(0))), slope);
        return result(answer);
    }

    RealPrimitiveWork work_;
    IntegrationDomain domain_;
    bool singleton_;
};

// Prevent a reflection or coordinate chart from recreating the same unresolved
// integral. Frames are mathematical requests, not an iteration or degree cap.
struct IntegralFrame {
    const Expression &body;
    const IntegrationDomain &domain;
    const Access::Environment &environment;
    const IntegralFrame *parent;
    static thread_local const IntegralFrame *active;

    IntegralFrame(const Expression &body, const IntegrationDomain &domain, Context &context)
        : body(body), domain(domain), environment(Access::environment(context)), parent(active) { active = this; }
    ~IntegralFrame() { active = parent; }

    bool repeated(detail::Execution &execution) const {
        for (auto frame = parent; frame; frame = frame->parent) {
            take(execution.step());
            if (&environment != &frame->environment ||
                !take(detail::structural_equal(domain.lower, frame->domain.lower, execution)) ||
                !take(detail::structural_equal(domain.upper, frame->domain.upper, execution))) continue;
            if (take(detail::structural_equal(domain.variable, frame->domain.variable, execution))) {
                if (take(detail::structural_equal(body, frame->body, execution))) return true;
            } else {
                if (take(detail::occurs_free(frame->body, domain.variable, execution))) continue;
                auto &context = execution.context();
                const auto rename = take(rule(frame->domain.variable, domain.variable, context));
                if (take(detail::structural_equal(body, take(substitute(frame->body, rename, context)), execution)))
                    return true;
            }
        }
        return false;
    }
};
thread_local const IntegralFrame *IntegralFrame::active = nullptr;

void rebind(Expression &body, IntegrationDomain &domain, detail::Execution &execution) {
    if (!take(detail::occurs_free(domain.lower, domain.variable, execution)) &&
        !take(detail::occurs_free(domain.upper, domain.variable, execution))) return;
    auto &context = execution.context();
    const auto local = take(detail::fresh_variable(domain.variable.symbol_name(),
        {&body, &domain.lower, &domain.upper}, execution));
    body = take(substitute(body, take(rule(domain.variable, local, context)), context));
    domain.variable = local;
}

template<class F>
Outcome<std::optional<Result>> attempt(Expression body, IntegrationDomain domain, Context &context, F run) {
    return detail::guarded([&]() -> Outcome<std::optional<Result>> {
        try {
            detail::Execution execution(context);
            take(execution.check());
            rebind(body, domain, execution);
            IntegralFrame frame(body, domain, context);
            if (frame.repeated(execution)) return std::optional<Result>{};
            return run(RealIntegral(domain, context), body);
        } catch (const Unsupported &) { return std::optional<Result>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace

Outcome<std::optional<std::vector<RealSegment>>> partition_real_integrand(
    Expression body, IntegrationDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<std::vector<RealSegment>>> {
        try {
            detail::Execution execution(context);
            rebind(body, domain, execution);
            return std::optional<std::vector<RealSegment>>{RealIntegral(std::move(domain), context).partition(body)};
        }
        catch (const Unsupported &) { return std::optional<std::vector<RealSegment>>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
Outcome<semantics::Proof> condition_on_open_interval(Condition condition, IntegrationDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<semantics::Proof> {
        try {
            detail::Execution execution(context);
            if (!condition.scope) rebind(condition.subject, domain, execution);
            return RealIntegral(std::move(domain), context).premise(condition);
        } catch (const Unsupported &) { return Access::proof(Verdict::Undetermined); }
        catch (const Failure &failure) { return failure; }
    });
}
std::vector<detail::IntegralOrder> endpoint_orders(Expression body, IntegrationDomain domain,
    std::vector<Condition> &conditions, Context &context) {
    detail::Execution execution(context);
    rebind(body, domain, execution);
    return RealIntegral(std::move(domain), context).orders(body, conditions);
}
Outcome<semantics::Proof> locally_integrable(Expression body, IntegrationDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<semantics::Proof> {
        try {
            detail::Execution execution(context);
            rebind(body, domain, execution);
            return RealIntegral(std::move(domain), context).integrable(body, false);
        }
        catch (const Unsupported &) { return Access::proof(Verdict::Undetermined); }
        catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::optional<Result>> integrate_real_segment(Expression body, IntegrationDomain domain, Context &context) {
    return attempt(std::move(body), std::move(domain), context, [](RealIntegral work, const Expression &value) {
        return work.integrate_segment(value);
    });
}
Outcome<std::optional<Result>> integrate_by_relations(Expression body, IntegrationDomain domain, Context &context) {
    return attempt(std::move(body), std::move(domain), context, [](RealIntegral work, const Expression &value) {
        return work.relations(value);
    });
}
} // namespace lmcas::calculus::integral_detail
