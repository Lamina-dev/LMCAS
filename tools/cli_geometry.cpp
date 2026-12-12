#include "cli_geometry.hpp"
#include "cli_common.hpp"
#include <lmcas/affine_geometry.hpp>
#include <lmcas/differential_geometry.hpp>
#include <lmcas/surface_geometry.hpp>

namespace lmcas_cli {
namespace {
using lmcas::Context;
using lmcas::Expression;
using lmcas::Failure;
using lmcas::Outcome;
using lmcas::geometry::Line;
using lmcas::geometry::Plane;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

Line line(const Expression &value, Context &context) {
    const auto shape = value.shape();
    if (value.kind() != lmcas::ExpressionKind::Matrix || !shape || shape->rows != 2 || shape->cols != 3)
        throw Failure{lmcas::ErrorCode::InvalidArgument, "line operand must be a 2 by 3 matrix of point and direction"};
    std::vector<Expression> point, direction;
    point.reserve(3);
    direction.reserve(3);
    for (std::size_t i = 0; i < 3; ++i) {
        point.push_back(take(value.child(i)));
        direction.push_back(take(value.child(i + 3)));
    }
    return {take(lmcas::vector(std::move(point), context)), take(lmcas::vector(std::move(direction), context)), {}};
}

Plane plane(const Expression &value, Context &context) {
    auto entries = vector_entries(value);
    if (entries.size() != 4)
        throw Failure{lmcas::ErrorCode::InvalidArgument, "plane operand must contain its three normal components and constant"};
    auto constant = std::move(entries.back());
    entries.pop_back();
    return {take(lmcas::vector(std::move(entries), context)), std::move(constant), {}};
}

std::string render(const Plane &value, Context &context, std::int64_t precision) {
    return conditional("plane(" + display_value(value.normal, context, precision) + ',' +
        display_value(value.constant, context, precision) + ')', value.conditions, context);
}

} // namespace

Outcome<std::string> geometry_command(std::string_view mode, const Expression &input,
    const std::vector<Expression> &variables, const std::optional<Expression> &right,
    const std::optional<Expression> &third, std::optional<std::size_t> order,
    std::int64_t precision, Context &context) try {
    using namespace lmcas::geometry;
    std::optional<lmcas::semantics::Result> result;
    if (mode == "line_from_points") {
        const auto value = take(line_from_points(input, *right, context));
        if (value) return conditional("line(" + display_value(value->point, context, precision) + ',' +
            display_value(value->direction, context, precision) + ')', value->conditions, context);
    } else if (mode == "plane_from_points") {
        const auto value = take(plane_from_points(input, *right, *third, context));
        if (value) return render(*value, context, precision);
    } else if (mode == "line_plane_intersection") result = take(line_plane_intersection(line(input, context), plane(*right, context), context));
    else if (mode == "point_plane_distance") result = take(point_plane_distance(input, plane(*right, context), context));
    else if (mode == "skew_lines_distance") result = take(skew_lines_distance(line(input, context), line(*right, context), context));
    else if (mode == "dihedral_angle") result = take(dihedral_angle(plane(input, context), plane(*right, context), context));
    else if (mode == "angle") result = take(angle(input, *right, context));
    else if (mode == "lie_derivative") result = take(lie_derivative(input, vector_entries(*right), variables, *order, context));
    else if (mode == "exterior_derivative") result = take(exterior_derivative(vector_entries(input), *order, variables, context));
    else if (mode == "surface_normal") result = take(surface_normal({input, variables}, *right, context));
    else if (mode == "tangent_plane") {
        const auto value = take(tangent_plane({input, variables}, *right, context));
        if (value) return render(*value, context, precision);
    } else return Failure{lmcas::ErrorCode::InvalidArgument, "unknown geometry command"};
    if (result) return display_result(*result, context, precision);
    std::string output(mode);
    output += '(' + display_value(input, context);
    if (right) output += ',' + display_value(*right, context);
    if (third) output += ',' + display_value(*third, context);
    for (const auto &variable : variables) output += ',' + display_value(variable, context);
    if (order) output += ',' + std::to_string(*order);
    output += ')';
    if (precision) output = "round_result(" + output + ',' + std::to_string(precision) + ')';
    return "unevaluated(" + output + ')';
} catch (const Failure &failure) { return failure; }

} // namespace lmcas_cli
