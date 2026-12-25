#pragma once

#include <lmcas/geometry.hpp>

namespace lmcas::geometry {

struct Line {
    Expression point;
    Expression direction;
    std::vector<semantics::Condition> conditions;
};

/* normal.dot(x) = constant. */
struct Plane {
    Expression normal;
    Expression constant;
    std::vector<semantics::Condition> conditions;
};

/* Affine objects have three components and finite real, nonzero directions or
 * normals. Points and constants may be finite complex scalars: intersection is
 * then algebraic and distances use the modulus of the numerator. Angle accepts
 * equal-dimensional finite real vectors and returns the angle in [0, pi].
 * Dihedral angle is unoriented, in [0, pi/2].
 *
 * Inputs denote stored values, as in geometry.hpp: exact intermediates and one
 * final rounding at the maximum participating precision. Constructors round
 * their resulting fields once. Conditions include input domains and geometric
 * nondegeneracy; operations revalidate even directly assembled objects.
 * Zero directions/normals, identical/collinear construction points, parallel
 * skew directions, and nonunique line-plane intersections fail with Domain.
 * Unknown premises produce conditional results; an empty optional means that
 * a component representation or its stored approximate value is unresolved. */
LMCAS_KERNEL_API Outcome<std::optional<Line>> line_from_points(
    Expression first, Expression second, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Plane>> plane_from_points(
    Expression first, Expression second, Expression third, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> line_plane_intersection(
    const Line &line, const Plane &plane, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> point_plane_distance(
    Expression point, const Plane &plane, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> skew_lines_distance(
    const Line &first, const Line &second, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> dihedral_angle(
    const Plane &first, const Plane &second, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> angle(
    Expression first, Expression second, Context &context);

struct SegmentProjection {
    Expression point;
    Expression distance;
    std::vector<semantics::Condition> conditions;
};
/* Equal-dimensional real vectors. Coincident endpoints give a singleton.
 * An undecided projection order leaves the answer unresolved. */
LMCAS_KERNEL_API Outcome<std::optional<SegmentProjection>> closest_on_segment(
    Expression point, Expression first, Expression second, Context &context);

struct CircleLineIntersection {
    std::vector<Expression> points;
    std::vector<semantics::Condition> conditions;

    const char *classification() const noexcept {
        return points.empty() ? "disjoint" : points.size() == 1 ? "tangent" : "secant";
    }
    unsigned multiplicity() const noexcept {
        return points.empty() ? 0 : points.size() == 1 ? 2 : 1;
    }
};
/* Distinct real points of a nondegenerate circle and a line, given as
 * rational polynomial equalities or zero residuals in x,y. Both points
 * of a secant are simple; a tangent has one double point. */
LMCAS_KERNEL_API Outcome<std::optional<CircleLineIntersection>> circle_line_intersection(
    Expression circle, Expression line, Expression x, Expression y, Context &context);

struct Parabola {
    Expression focus;
    Expression directrix;
    std::vector<semantics::Condition> conditions;
};
/* A bivariate rational quadratic, given as an equality or a zero residual.
 * The directrix is a linear equality in the original coordinates. Degenerate
 * conics and non-parabolas fail with Domain. */
LMCAS_KERNEL_API Outcome<std::optional<Parabola>> parabola(
    Expression equation, Expression x, Expression y, Context &context);

} // namespace lmcas::geometry
