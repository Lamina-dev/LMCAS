#include <lmcas/affine_geometry.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/relations.hpp>

#include "algebra/sparse_polynomial.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
#include "semantics/real_order.hpp"

namespace lmcas::geometry {
namespace {
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;
using Entries = std::vector<Expression>;

struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

class AffineWork {
public:
    explicit AffineWork(Context &context) : execution_(context) {}
    Context &context() { return execution_.context(); }
    const std::vector<semantics::Condition> &conditions() const { return conditions_; }
    void step() { take(execution_.step()); }

    void premise(const Expression &value, Property property, bool truth = true) {
        premise({value, property, truth});
    }
    void premise(const semantics::Condition &condition) {
        take(semantics::detail::measure_condition(condition, execution_));
        detail::AssumptionScope scope(context(), conditions_);
        auto proof = take(semantics::query(condition, context()));
        if (proof.verdict() == Verdict::Undetermined && !condition.scope &&
            condition.property == Property::Nonzero) {
            const auto expanded = take(algebra::expand(condition.subject, context()));
            if (expanded.kind() == semantics::ResultKind::Value)
                proof = take(semantics::query(
                    {expanded.expression(), condition.property, condition.truth}, context()));
        }
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) {
            if (proof.verdict() == Verdict::Proven) return;
            throw Failure{ErrorCode::Domain, "affine geometry premise is false"};
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(condition);
    }
    void premises(const std::vector<semantics::Condition> &conditions) {
        take(execution_.terms(conditions.size()));
        for (const auto &condition : conditions) {
            step();
            premise(condition);
        }
    }
    void shape(const Expression &value, bool three = true) {
        take(detail::measure(value, execution_));
        const auto shape = value.shape();
        if (shape && (shape->kind != ShapeKind::Vector || (three && shape->rows != 3)))
            throw Failure{ErrorCode::InvalidArgument, "affine geometry requires vector-shaped operands of the specified dimension"};
        if (!shape) throw Unresolved{};
    }
    Expression scalar(Expression value) {
        take(detail::measure(value, execution_));
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "affine geometry requires scalar components"};
        premise(value, Property::Defined);
        premise(value, Property::Finite);
        auto exact = take(detail::exact_stored_entry(std::move(value), precision_, execution_));
        if (!exact) throw Unresolved{};
        return std::move(*exact);
    }
    Entries entries(Expression value) {
        if (value.kind() != Kind::Vector) {
            auto result = take(semantics::simplify(value, context()));
            premises(result.conditions());
            if (result.expression().kind() != Kind::Vector) throw Unresolved{};
            value = result.expression();
        }
        take(execution_.terms(value.child_count()));
        Entries result;
        result.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            step();
            result.push_back(scalar(take(value.child(i))));
        }
        return result;
    }
    Expression simplified(Expression value) {
        auto result = take(semantics::simplify(value, context()));
        premises(result.conditions());
        return result.expression();
    }
    Expression arithmetic(Kind kind, Expression a, Expression b) {
        auto result = take(detail::binary(kind, std::move(a), std::move(b), execution_));
        return detail::number(result) ? result : simplified(std::move(result));
    }
    Expression function(Function function, Expression value) {
        return simplified(take(apply(function, std::move(value), context())));
    }
    int compare(const Expression &a, const Expression &b) {
        auto order = take(detail::compare_real_values(a, b, execution_));
        if (!order) throw Unresolved{};
        return *order;
    }
    Expression dot(const Entries &a, const Entries &b) {
        return take(detail::exact_product_sum(a.data(), 1, b.data(), 1, a.size(), execution_));
    }
    Entries difference(const Entries &a, const Entries &b) {
        take(execution_.terms(a.size()));
        Entries result;
        result.reserve(a.size());
        for (std::size_t i = 0; i < a.size(); ++i) {
            step();
            result.push_back(arithmetic(Kind::Subtract, a[i], b[i]));
        }
        return result;
    }
    void translate(Entries &point, const Entries &direction, const Expression &parameter) {
        for (std::size_t i = 0; i < point.size(); ++i) {
            step();
            point[i] = arithmetic(Kind::Add, point[i], arithmetic(Kind::Multiply, parameter, direction[i]));
        }
    }
    Entries cross(const Entries &a, const Entries &b) {
        detail::AssumptionScope scope(context(), conditions_);
        return take(detail::exact_cross(a, b, execution_));
    }
    void rescale_direction(Entries &entries) {
        std::optional<Expression> scale;
        for (const auto &entry : entries) {
            const auto *number = detail::number(entry);
            if (!number) return;
            if (number->is_zero()) continue;
            auto magnitude = number->is_negative() ? take(negate(entry, context())) : entry;
            if (!scale || take(detail::number(magnitude)->compare(*detail::number(*scale), execution_)) > 0)
                scale = std::move(magnitude);
        }
        if (!scale) return;
        const auto one = take(detail::Number::integer(1, execution_));
        if (take(detail::number(*scale)->compare(one, execution_)) == 0) return;
        for (auto &entry : entries)
            if (!detail::number(entry)->is_zero()) entry = arithmetic(Kind::Divide, std::move(entry), *scale);
    }
    void require_direction(const Entries &entries) {
        for (const auto &entry : entries) premise(entry, Property::Real);
        for (const auto &entry : entries)
            if (take(semantics::query(entry, Property::Nonzero, context())).verdict() == Verdict::Proven)
                return;
        premise(dot(entries, entries), Property::Nonzero);
    }
    Expression direction(const Entries &entries) {
        for (const auto &entry : entries) premise(entry, Property::Real);
        const auto square = dot(entries, entries);
        premise(square, Property::Nonzero);
        return square;
    }
    void line(const Line &line) {
        shape(line.point);
        shape(line.direction);
        premises(line.conditions);
    }
    void plane(const Plane &plane) {
        shape(plane.normal);
        take(detail::measure(plane.constant, execution_));
        premises(plane.conditions);
    }
    Expression angle(Entries a, Entries b, bool acute) {
        rescale_direction(a);
        rescale_direction(b);
        const auto aa = direction(a), bb = direction(b);
        auto numerator = dot(a, b);
        if (acute) numerator = function(Function::Abs, std::move(numerator));
        const auto denominator = function(Function::Sqrt, arithmetic(Kind::Multiply, aa, bb));
        return function(Function::Acos, arithmetic(Kind::Divide, std::move(numerator), denominator));
    }
    Expression rounded(Expression value) {
        premise(value, Property::Defined);
        if (precision_ != 0) value = take(detail::round_result(std::move(value), precision_, execution_));
        return value;
    }
    void measure(const Expression &value, std::size_t &nodes) {
        take(detail::measure(value, execution_));
        const auto count = detail::ExpressionAccess::get(value)->occurrences;
        if (count > execution_.limits().max_output_nodes - nodes)
            throw Failure{ErrorCode::ResourceLimit, "affine geometry result occurrence budget exhausted"};
        nodes += count;
    }
    std::vector<semantics::Condition> take_conditions(std::size_t nodes) {
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, nodes));
        return std::move(conditions_);
    }
    semantics::Result finish(Expression value) {
        value = rounded(std::move(value));
        std::size_t nodes = 0;
        measure(value, nodes);
        const auto kind = conditions_.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), take_conditions(nodes));
    }
    template<class T>
    T finish(Entries entries, Expression second) {
        auto first = rounded(take(vector(std::move(entries), context())));
        second = rounded(std::move(second));
        std::size_t nodes = 0;
        measure(first, nodes);
        measure(second, nodes);
        return {std::move(first), std::move(second), take_conditions(nodes)};
    }
private:
    detail::Execution execution_;
    std::int64_t precision_ = 0;
    std::vector<semantics::Condition> conditions_;
};

struct Quadratic {
    Expression xx, xy, yy; // symmetric matrix, so the mixed term is 2*xy*x*y
    Entries linear;
    Expression constant;
};

Quadratic quadratic(Expression equation, algebra::sparse_detail::SparseWork &ring) {
    auto &context = ring.context();
    if (!equation) throw Failure{ErrorCode::InvalidArgument, "missing plane equation"};
    if (equation.relation_op() == RelationOp::Equal)
        equation = take(subtract(take(equation.child(0)), take(equation.child(1)), context));
    const auto zero = take(integer(0, context)), two = take(integer(2, context));
    Quadratic q{zero, zero, zero, {zero, zero}, zero};
    try {
        for (const auto &term : ring.input(equation)) {
            const auto degree = ring.degree(term.powers);
            const auto order = ring.compare(degree, two);
            if (order > 0) throw Unresolved{};
            if (ring.zero(degree)) q.constant = term.coefficient;
            else if (order < 0) q.linear[ring.zero(term.powers, 0) ? 1 : 0] = term.coefficient;
            else if (ring.zero(term.powers, 0)) q.yy = term.coefficient;
            else if (ring.zero(term.powers, 1)) q.xx = term.coefficient;
            else q.xy = take(divide(term.coefficient, two, context));
        }
    } catch (const algebra::sparse_detail::Unsupported &) { throw Unresolved{}; }
    return q;
}

template<class T, class F>
Outcome<std::optional<T>> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<T>> {
        try {
            AffineWork work(context);
            detail::AssumptionScope scope(context, work.conditions());
            return std::optional<T>{call(work)};
        } catch (const Unresolved &) {
            return std::optional<T>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace

Outcome<std::optional<Line>> line_from_points(Expression first, Expression second, Context &context) {
    return run<Line>(context, [&](AffineWork &work) {
        work.shape(first);
        work.shape(second);
        auto a = work.entries(first);
        const auto b = work.entries(second);
        auto direction = work.difference(b, a);
        work.require_direction(direction);
        return work.finish<Line>(std::move(a), take(vector(std::move(direction), context)));
    });
}

Outcome<std::optional<Plane>> plane_from_points(
    Expression first, Expression second, Expression third, Context &context) {
    return run<Plane>(context, [&](AffineWork &work) {
        work.shape(first);
        work.shape(second);
        work.shape(third);
        const auto a = work.entries(first), b = work.entries(second), c = work.entries(third);
        auto normal = work.cross(work.difference(b, a), work.difference(c, a));
        work.require_direction(normal);
        auto constant = work.dot(normal, a);
        return work.finish<Plane>(std::move(normal), std::move(constant));
    });
}

Outcome<std::optional<semantics::Result>> line_plane_intersection(
    const Line &line, const Plane &plane, Context &context) {
    return run<semantics::Result>(context, [&](AffineWork &work) {
        work.line(line);
        work.plane(plane);
        auto point = work.entries(line.point);
        const auto direction = work.entries(line.direction), normal = work.entries(plane.normal);
        const auto constant = work.scalar(plane.constant);
        work.require_direction(direction);
        work.require_direction(normal);
        const auto denominator = work.dot(normal, direction);
        work.premise(denominator, Property::Nonzero);
        const auto parameter = work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Subtract, constant, work.dot(normal, point)), denominator);
        work.translate(point, direction, parameter);
        return work.finish(take(vector(std::move(point), context)));
    });
}

Outcome<std::optional<semantics::Result>> point_plane_distance(
    Expression point, const Plane &plane, Context &context) {
    return run<semantics::Result>(context, [&](AffineWork &work) {
        work.shape(point);
        work.plane(plane);
        const auto p = work.entries(point), n = work.entries(plane.normal);
        const auto constant = work.scalar(plane.constant);
        const auto square = work.direction(n);
        const auto numerator = work.function(Function::Abs,
            work.arithmetic(Kind::Subtract, work.dot(n, p), constant));
        return work.finish(work.arithmetic(Kind::Divide, numerator, work.function(Function::Sqrt, square)));
    });
}

Outcome<std::optional<semantics::Result>> skew_lines_distance(
    const Line &first, const Line &second, Context &context) {
    return run<semantics::Result>(context, [&](AffineWork &work) {
        work.line(first);
        work.line(second);
        const auto p = work.entries(first.point), q = work.entries(second.point);
        auto a = work.entries(first.direction), b = work.entries(second.direction);
        work.rescale_direction(a);
        work.rescale_direction(b);
        work.require_direction(a);
        work.require_direction(b);
        const auto normal = work.cross(a, b);
        const auto square = work.direction(normal);
        const auto numerator = work.function(Function::Abs, work.dot(work.difference(q, p), normal));
        return work.finish(work.arithmetic(Kind::Divide, numerator, work.function(Function::Sqrt, square)));
    });
}

Outcome<std::optional<semantics::Result>> dihedral_angle(
    const Plane &first, const Plane &second, Context &context) {
    return run<semantics::Result>(context, [&](AffineWork &work) {
        work.plane(first);
        work.plane(second);
        auto a = work.entries(first.normal), b = work.entries(second.normal);
        work.scalar(first.constant);
        work.scalar(second.constant);
        return work.finish(work.angle(std::move(a), std::move(b), true));
    });
}

Outcome<std::optional<semantics::Result>> angle(Expression first, Expression second, Context &context) {
    return run<semantics::Result>(context, [&](AffineWork &work) {
        work.shape(first, false);
        work.shape(second, false);
        if (first.shape()->rows != second.shape()->rows)
            throw Failure{ErrorCode::InvalidArgument, "vector angle dimensions differ"};
        auto a = work.entries(first), b = work.entries(second);
        return work.finish(work.angle(std::move(a), std::move(b), false));
    });
}

Outcome<std::optional<SegmentProjection>> closest_on_segment(
    Expression point, Expression first, Expression second, Context &context) {
    return run<SegmentProjection>(context, [&](AffineWork &work) {
        work.shape(point, false);
        work.shape(first, false);
        work.shape(second, false);
        if (point.shape()->rows != first.shape()->rows || point.shape()->rows != second.shape()->rows)
            throw Failure{ErrorCode::InvalidArgument, "point and segment dimensions differ"};
        const auto p = work.entries(point);
        auto a = work.entries(first), b = work.entries(second);
        for (const auto &entry : p) work.premise(entry, Property::Real);
        for (const auto &entry : a) work.premise(entry, Property::Real);
        for (const auto &entry : b) work.premise(entry, Property::Real);
        const auto direction = work.difference(b, a);
        auto offset = work.difference(p, a);
        const auto along = work.dot(offset, direction);
        auto zero = take(integer(0, context));
        if (along.quantity()) zero = work.arithmetic(Kind::Multiply, zero, along);
        if (work.compare(along, zero) > 0) {
            const auto square = work.dot(direction, direction);
            if (work.compare(along, square) >= 0) a = std::move(b);
            else work.translate(a, direction, work.arithmetic(Kind::Divide, along, square));
            offset = work.difference(p, a);
        }
        return work.finish<SegmentProjection>(std::move(a), work.function(Function::Sqrt, work.dot(offset, offset)));
    });
}

Outcome<std::optional<CircleLineIntersection>> circle_line_intersection(
    Expression circle, Expression line, Expression x, Expression y, Context &context) {
    return run<CircleLineIntersection>(context, [&](AffineWork &work) {
        const Entries variables{x, y};
        algebra::sparse_detail::SparseWork ring(variables, algebra::MonomialOrder::Lex, context);
        detail::AssumptionScope first(context, x), second(context, y);
        auto q = quadratic(std::move(circle), ring);
        const auto l = quadratic(std::move(line), ring);
        if (ring.zero(q.xx) || !ring.zero(q.xy) || ring.compare(q.xx, q.yy))
            throw Failure{ErrorCode::Domain, "quadratic is not a circle"};
        const auto &normal = l.linear;
        const auto square = work.dot(normal, normal);
        if (!ring.zero(l.xx) || !ring.zero(l.xy) || !ring.zero(l.yy) || ring.zero(square))
            throw Failure{ErrorCode::Domain, "expected a nondegenerate line"};

        auto &center = q.linear;
        const auto scale = take(multiply(take(integer(-2, context)), q.xx, context));
        for (auto &entry : center) entry = take(divide(entry, scale, context));
        const auto radius2 = take(subtract(work.dot(center, center), take(divide(q.constant, q.xx, context)), context));
        const auto zero = take(integer(0, context));
        if (ring.compare(radius2, zero) <= 0)
            throw Failure{ErrorCode::Domain, "circle must have positive radius"};

        // Project the center onto the line. The squared half-chord is delta / |normal|².
        const auto offset = take(add(work.dot(normal, center), l.constant, context));
        const auto delta = take(subtract(take(multiply(radius2, square, context)),
            take(multiply(offset, offset, context)), context));
        const auto sign = ring.compare(delta, zero);
        Entries points;
        if (sign >= 0) {
            work.translate(center, normal, take(divide(take(negate(offset, context)), square, context)));
            if (sign > 0) {
                const Entries direction{take(negate(normal[1], context)), normal[0]};
                const auto parameter = work.arithmetic(Kind::Divide, work.function(Function::Sqrt, delta), square);
                auto other = center;
                work.translate(other, direction, take(negate(parameter, context)));
                work.translate(center, direction, parameter);
                points.push_back(take(vector(std::move(other), context)));
            }
            points.push_back(take(vector(std::move(center), context)));
        }
        std::size_t nodes = 0;
        for (const auto &point : points) work.measure(point, nodes);
        return CircleLineIntersection{std::move(points), work.take_conditions(nodes)};
    });
}

Outcome<std::optional<Parabola>> parabola(
    Expression equation, Expression x, Expression y, Context &context) {
    return run<Parabola>(context, [&](AffineWork &work) {
        const Entries variables{x, y};
        algebra::sparse_detail::SparseWork ring(variables, algebra::MonomialOrder::Lex, context);
        detail::AssumptionScope first(context, x), second(context, y);
        auto [xx, xy, yy, linear, constant] = quadratic(std::move(equation), ring);
        const auto two = take(integer(2, context)), four = take(integer(4, context));

        // For rank one, Q / trace(Q) projects onto the transverse direction.
        const auto trace = take(add(xx, yy, context));
        if (ring.zero(trace) || ring.compare(take(multiply(xx, yy, context)), take(multiply(xy, xy, context))))
            throw Failure{ErrorCode::Domain, "quadratic is not a parabola"};
        for (auto &entry : linear) entry = take(divide(entry, trace, context));
        constant = take(divide(constant, trace, context));
        Entries transverse{take(divide(work.dot({xx, xy}, linear), trace, context)),
                           take(divide(work.dot({xy, yy}, linear), trace, context))};
        auto axis = work.difference(linear, transverse);
        const auto square = work.dot(axis, axis);
        if (ring.zero(square)) throw Failure{ErrorCode::Domain, "degenerate parabola"};

        // Completing the square gives |P r + transverse/2|² = height - axis.r.
        const auto height = take(subtract(take(divide(work.dot(transverse, transverse), four, context)), constant, context));
        const auto quarter = take(divide(square, four, context));
        const auto direct = take(add(height, quarter, context));
        const auto shift = take(divide(take(subtract(height, quarter, context)), square, context));
        const auto scale = ring.zero(axis[0]) ? axis[1] : axis[0];
        for (std::size_t i = 0; i < axis.size(); ++i) {
            linear[i] = take(subtract(take(multiply(axis[i], shift, context)),
                take(divide(transverse[i], two, context)), context));
            axis[i] = take(divide(axis[i], scale, context));
        }
        auto focus = take(vector(std::move(linear), context));
        auto directrix = take(relations::relation(RelationOp::Equal, work.simplified(work.dot(axis, variables)),
            take(divide(direct, scale, context)), context));
        std::size_t nodes = 0;
        work.measure(focus, nodes);
        work.measure(directrix, nodes);
        return Parabola{std::move(focus), std::move(directrix), work.take_conditions(nodes)};
    });
}

} // namespace lmcas::geometry
