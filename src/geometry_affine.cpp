#include <lmcas/affine_geometry.hpp>
#include <lmcas/algebra.hpp>

#include "expression_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"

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
    void measure_conditions(std::size_t &nodes) {
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, nodes));
    }
    semantics::Result finish(Expression value) {
        value = rounded(std::move(value));
        std::size_t nodes = 0;
        measure(value, nodes);
        measure_conditions(nodes);
        const auto kind = conditions_.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions_));
    }
    Line finish_line(Entries point, Entries direction) {
        auto p = rounded(take(vector(std::move(point), context())));
        auto d = rounded(take(vector(std::move(direction), context())));
        std::size_t nodes = 0;
        measure(p, nodes);
        measure(d, nodes);
        measure_conditions(nodes);
        return {std::move(p), std::move(d), std::move(conditions_)};
    }
    Plane finish_plane(Entries normal, Expression constant) {
        auto n = rounded(take(vector(std::move(normal), context())));
        auto d = rounded(std::move(constant));
        std::size_t nodes = 0;
        measure(n, nodes);
        measure(d, nodes);
        measure_conditions(nodes);
        return {std::move(n), std::move(d), std::move(conditions_)};
    }
private:
    detail::Execution execution_;
    std::int64_t precision_ = 0;
    std::vector<semantics::Condition> conditions_;
};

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
        return work.finish_line(std::move(a), std::move(direction));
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
        return work.finish_plane(std::move(normal), std::move(constant));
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
        for (std::size_t i = 0; i < point.size(); ++i) {
            work.step();
            point[i] = work.arithmetic(Kind::Add, point[i], work.arithmetic(Kind::Multiply, parameter, direction[i]));
        }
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

} // namespace lmcas::geometry
