#pragma once

#include <lmcas/solve.hpp>

namespace lmcas::solve {

/** Coordinates bind the predicate, not the optional coefficient parameters.
 * A family's parameters bind only its vector and its local conditions. */
struct SystemFamily {
    Expression value;
    std::vector<Expression> parameters;
    Conditions conditions;
};

struct SystemRegion {
    std::vector<Expression> variables;
    Expression domain;
    Expression predicate;
    std::vector<Expression> parameters;
    std::vector<SystemFamily> families;
};

/** Local guards and branch parameters not encoded by the underlying set expression. */
struct SolutionData {
    std::vector<SolutionPoint> points;
    std::optional<RealPreimage> preimage;
    Conditions restrictions;
    std::vector<RealSolutionFamily> families;
    std::vector<IntervalCase> branches;
    std::optional<SystemRegion> system;
};

struct SolutionSet {
    Expression value;
    std::shared_ptr<const SolutionData> data;
};

enum class SetOperation { Union, Intersection, Difference, SymmetricDifference };

/** Merge coincident points by disjoining local guards. Different certified
 * orders at the same point leave its order unknown. */
LMCAS_KERNEL_API Outcome<std::optional<SolutionSet>> point_set(std::vector<SolutionPoint> points, Context &context);
/** A predicate without an explicit family is a residual, never an empty set. */
LMCAS_KERNEL_API Outcome<SolutionSet> system_region(SystemRegion region, Conditions restrictions, Context &context);

/** Structural identity includes local guards, parameter bindings and orders. */
LMCAS_KERNEL_API bool same_solution_data(const SolutionData *left, const SolutionData *right);
/** A structural lookup borrows the record from data. */
LMCAS_KERNEL_API const SolutionPoint *solution_point(const SolutionData *data, const Expression &value);
/** Merge alternative guards for a repeated literal. False means the guard is unrepresentable. */
LMCAS_KERNEL_API Outcome<bool> unite_guards(Conditions &left, const Conditions &right, Context &context);
/** A missing predicate or result denotes an undecided operation, never the empty set. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> membership(const SolutionSet &set,
    const Expression &element, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Verdict> subset(const SolutionSet &left, const SolutionSet &right, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Verdict> equivalent(const SolutionSet &left, const SolutionSet &right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> set_equality(const SolutionSet &left,
    const SolutionSet &right, bool negate, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<SolutionSet>> set_operation(SetOperation operation,
    const SolutionSet &left, const SolutionSet &right, Context &context);
/** A proven nonmember has order zero. Unknown order or membership gives no answer. */
LMCAS_KERNEL_API Outcome<std::optional<SolutionPoint>> root_order(const SolutionSet &set,
    const Expression &element, Context &context);

} // namespace lmcas::solve
