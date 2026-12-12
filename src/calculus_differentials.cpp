#include <lmcas/calculus.hpp>
#include <lmcas/linear_algebra.hpp>

#include "expression_internal.hpp"
#include "differentiation_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"

namespace lmcas::calculus {
namespace {
using detail::Execution;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    return detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Failure &failure) { return failure; }
    });
}

void variable(const Expression &value, Execution &execution) {
    take(detail::measure(value, execution));
    if (value.kind() != ExpressionKind::Symbol)
        throw Failure{ErrorCode::InvalidArgument, "differentiation variable must be a symbol"};
}

class Differentials {
public:
    explicit Differentials(Context &context) : execution(context) {}

    void append(const Condition &condition) {
        for (const auto &existing : conditions) {
            take(execution.step());
            if (take(semantics::detail::condition_equal(existing, condition, execution))) return;
        }
        take(execution.terms(conditions.size() + 1));
        conditions.push_back(condition);
    }
    void append(const std::vector<Condition> &premises) {
        for (const auto &condition : premises) append(condition);
    }
    void require(const Expression &value, Property property, bool truth = true) {
        const auto proof = take(semantics::query(value, property, execution.context()));
        append(proof.conditions());
        if (proof.verdict() == (truth ? Verdict::Disproven : Verdict::Proven))
            throw Failure{ErrorCode::Domain, "differentiation premise is false"};
        if (proof.verdict() == Verdict::Undetermined) append({value, property, truth});
    }
    void coordinates(const std::vector<Expression> &variables) {
        take(execution.check());
        if (variables.empty())
            throw Failure{ErrorCode::InvalidArgument, "variable list cannot be empty"};
        take(execution.terms(variables.size()));
        take(execution.nodes(variables.size()));
        for (const auto &entry : variables) variable(entry, execution);
    }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution));
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "differential requires a scalar expression"};
    }
    void field(const Expression &value) {
        take(detail::measure(value, execution));
        if (value.kind() != ExpressionKind::Vector || value.child_count() == 0)
            throw Failure{ErrorCode::InvalidArgument, "differential requires a nonempty vector"};
    }
    void dimension(const Expression &value, const std::vector<Expression> &variables) {
        field(value);
        if (value.child_count() != variables.size())
            throw Failure{ErrorCode::InvalidArgument, "vector and variables must have the same dimension"};
    }
    std::size_t entries(std::size_t rows, std::size_t cols) {
        const auto limit = execution.limits().max_output_nodes;
        if (limit == 0 || rows > (limit - 1) / cols)
            throw Failure{ErrorCode::ResourceLimit, "differential result occurrence budget exhausted"};
        const auto count = rows * cols;
        take(execution.terms(count));
        take(execution.nodes(count + 1));
        return count;
    }
    void component(std::vector<Expression> &values, Expression value, std::size_t &nodes) {
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution.limits().max_output_nodes - nodes)
            throw Failure{ErrorCode::ResourceLimit, "differential result occurrence budget exhausted"};
        nodes += size;
        values.push_back(std::move(value));
    }
    Expression partial(const Expression &value, const Expression &coordinate, bool &unresolved) {
        const auto result = [&]() {
            auto &context = execution.context();
            detail::AssumptionScope scope(context, conditions);
            return take(detail::differentiate_with_conditions(value, coordinate, context));
        }();
        append(result.conditions());
        unresolved |= result.kind() == ResultKind::Unevaluated;
        return result.expression();
    }
    Expression simplified(Expression value, bool unresolved = false) {
        if (unresolved) return value;
        auto result = [&]() {
            detail::AssumptionScope scope(execution.context(), conditions);
            return take(semantics::simplify(value, execution.context()));
        }();
        append(result.conditions());
        return result.expression();
    }
    Result finish(Expression value, bool unresolved = false) {
        take(detail::measure(value, execution));
        auto count = detail::ExpressionAccess::get(value)->occurrences;
        for (const auto &condition : conditions) {
            take(execution.step());
            take(semantics::detail::measure_condition(condition, execution, count));
        }
        const auto kind = unresolved ? ResultKind::Unevaluated :
            conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
        return Access::result(kind, std::move(value), std::move(conditions));
    }

    Execution execution;
    std::vector<Condition> conditions;
};
} // namespace

Outcome<std::optional<Result>> implicit_differentiate(
    Expression equation, Expression independent, Expression dependent, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Differentials work(context);
        take(detail::measure(equation, work.execution));
        variable(independent, work.execution);
        variable(dependent, work.execution);
        if (take(detail::structural_equal(independent, dependent, work.execution)))
            return Failure{ErrorCode::InvalidArgument, "implicit differentiation requires distinct variables"};
        if (!equation.shape()) return std::optional<Result>{};
        if (equation.shape()->kind != ShapeKind::Scalar)
            return Failure{ErrorCode::InvalidArgument, "implicit differentiation requires a scalar equation"};
        work.require(equation, Property::Defined);
        work.require(equation, Property::Nonzero, false);

        // Partial derivatives vary coordinates independently; the equation
        // premise applies to the resulting curve.
        const auto dx = take(detail::differentiate_with_conditions(equation, independent, context));
        const auto dy = take(detail::differentiate_with_conditions(equation, dependent, context));
        work.append(dx.conditions());
        work.append(dy.conditions());
        if (dy.kind() == ResultKind::Unevaluated) return std::optional<Result>{};
        work.require(dy.expression(), Property::Nonzero);
        if (dx.kind() == ResultKind::Unevaluated) return std::optional<Result>{};
        auto quotient = take(divide(take(negate(dx.expression(), context)), dy.expression(), context));
        auto simplified = [&]() {
            detail::AssumptionScope scope(context, work.conditions);
            return take(semantics::simplify(quotient, context));
        }();
        work.append(simplified.conditions());
        return std::optional<Result>{work.finish(simplified.expression())};
    });
}

Outcome<std::optional<Result>> implicit_differentiate(
    Expression equations, Expression independent, const std::vector<Expression> &dependents, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Differentials work(context);
        variable(independent, work.execution);
        work.coordinates(dependents);
        work.dimension(equations, dependents);
        const auto size = dependents.size();
        for (std::size_t i = 0; i < size; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                const auto &other = j == i ? independent : dependents[j];
                if (take(detail::structural_equal(dependents[i], other, work.execution)))
                    return Failure{ErrorCode::InvalidArgument, "implicit differentiation requires distinct variables"};
            }
        }

        // The curve equations constrain the solution, not the partial derivatives.
        std::vector<Expression> rhs;
        rhs.reserve(size);
        for (std::size_t i = 0; i < size; ++i) {
            const auto equation = take(equations.child(i));
            work.scalar(equation);
            if (!equation.shape()) return std::optional<Result>{};
            work.require(equation, Property::Defined);
            work.require(equation, Property::Nonzero, false);
            const auto dx = take(detail::differentiate_with_conditions(equation, independent, context));
            if (dx.kind() == ResultKind::Unevaluated) return std::optional<Result>{};
            work.append(dx.conditions());
            rhs.push_back(take(negate(dx.expression(), context)));
        }
        const auto dy = take(jacobian(equations, dependents, context));
        if (dy.kind() == ResultKind::Unevaluated) return std::optional<Result>{};
        work.append(dy.conditions());
        const auto determinant = [&] {
            detail::AssumptionScope scope(context, work.conditions);
            return take(linear_algebra::determinant(dy.expression(), context));
        }();
        if (!determinant) return std::optional<Result>{};
        work.require(*determinant, Property::Nonzero);
        const auto solution = [&] {
            detail::AssumptionScope scope(context, work.conditions);
            return take(linear_algebra::solve_left(dy.expression(),
                take(matrix(size, 1, std::move(rhs), context)), context));
        }();
        if (!solution) return std::optional<Result>{};
        std::vector<Expression> slopes;
        slopes.reserve(size);
        for (std::size_t i = 0; i < size; ++i) slopes.push_back(take(solution->child(i)));
        return std::optional<Result>{work.finish(take(vector(std::move(slopes), context)))};
    });
}

Outcome<Result> total_differential(
    Expression value, const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Differentials work(context);
        take(detail::measure(value, work.execution));
        take(work.execution.terms(variables.size()));
        take(work.execution.nodes(variables.size()));
        for (const auto &entry : variables) variable(entry, work.execution);
        std::vector<Expression> partials;
        partials.reserve(variables.size());
        bool unresolved = false;
        for (const auto &entry : variables) {
            partials.push_back(work.partial(value, entry, unresolved));
        }
        return work.finish(take(vector(std::move(partials), context)), unresolved);
    });
}

Outcome<Result> jacobian(
    Expression field, const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Differentials work(context);
        work.field(field);
        work.coordinates(variables);
        std::vector<Expression> partials;
        partials.reserve(work.entries(field.child_count(), variables.size()));
        std::size_t nodes = 1;
        bool unresolved = false;
        for (std::size_t i = 0; i < field.child_count(); ++i) {
            const auto value = take(field.child(i));
            for (const auto &coordinate : variables)
                work.component(partials, work.partial(value, coordinate, unresolved), nodes);
        }
        return work.finish(take(matrix(field.child_count(), variables.size(),
            std::move(partials), context)), unresolved);
    });
}

Outcome<Result> hessian(
    Expression value, const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Differentials work(context);
        work.scalar(value);
        work.coordinates(variables);
        std::vector<Expression> partials;
        partials.reserve(work.entries(variables.size(), variables.size()));
        std::size_t nodes = 1;
        bool unresolved = false;
        for (const auto &first : variables) {
            const auto partial = work.partial(value, first, unresolved);
            for (const auto &second : variables)
                work.component(partials, work.partial(partial, second, unresolved), nodes);
        }
        return work.finish(take(matrix(variables.size(), variables.size(),
            std::move(partials), context)), unresolved);
    });
}

Outcome<Result> divergence(
    Expression field, const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Differentials work(context);
        work.dimension(field, variables);
        work.coordinates(variables);
        bool unresolved = false;
        auto sum = work.partial(take(field.child(0)), variables[0], unresolved);
        for (std::size_t i = 1; i < variables.size(); ++i) {
            const auto partial = work.partial(take(field.child(i)), variables[i], unresolved);
            sum = work.simplified(take(add(std::move(sum), partial, context)), unresolved);
        }
        return work.finish(std::move(sum), unresolved);
    });
}

Outcome<Result> curl(
    Expression field, const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Differentials work(context);
        work.dimension(field, variables);
        work.coordinates(variables);
        if (variables.size() != 2 && variables.size() != 3)
            return Failure{ErrorCode::InvalidArgument, "curl requires a 2D or 3D vector field"};
        const auto count = variables.size() == 2 ? std::size_t{1} : std::size_t{3};
        std::vector<Expression> partials;
        partials.reserve(work.entries(1, count));
        std::size_t nodes = 1;
        bool unresolved = false;
        for (std::size_t i = 0; i < count; ++i) {
            const auto j = count == 1 ? 0 : (i + 1) % 3;
            const auto k = count == 1 ? 1 : (i + 2) % 3;
            const auto positive = work.partial(take(field.child(k)), variables[j], unresolved);
            const auto negative = work.partial(take(field.child(j)), variables[k], unresolved);
            work.component(partials, work.simplified(take(subtract(positive, negative, context)),
                unresolved), nodes);
        }
        return work.finish(take(vector(std::move(partials), context)), unresolved);
    });
}

Outcome<Result> laplacian(
    Expression value, const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Differentials work(context);
        work.scalar(value);
        work.coordinates(variables);
        bool unresolved = false;
        auto partial = work.partial(value, variables[0], unresolved);
        auto sum = work.partial(partial, variables[0], unresolved);
        for (std::size_t i = 1; i < variables.size(); ++i) {
            partial = work.partial(value, variables[i], unresolved);
            const auto second = work.partial(partial, variables[i], unresolved);
            sum = work.simplified(take(add(std::move(sum), second, context)), unresolved);
        }
        return work.finish(std::move(sum), unresolved);
    });
}

Outcome<Result> directional_derivative(
    Expression value, const std::vector<Expression> &variables, Expression direction,
    std::size_t order, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Differentials work(context);
        work.scalar(value);
        work.dimension(direction, variables);
        work.coordinates(variables);
        if (order == 0)
            return Failure{ErrorCode::InvalidArgument, "directional derivative order must be positive"};
        for (std::size_t i = 0; i < direction.child_count(); ++i)
            work.require(take(direction.child(i)), Property::Real);
        const auto two = take(integer(2, context));
        auto squared = take(power(take(direction.child(0)), two, context));
        for (std::size_t i = 1; i < direction.child_count(); ++i) {
            const auto term = take(power(take(direction.child(i)), two, context));
            squared = take(add(std::move(squared), term, context));
        }
        squared = work.simplified(std::move(squared));
        work.require(squared, Property::Nonzero);
        const auto magnitude = work.simplified(take(apply(Function::Sqrt, squared, context)));
        std::vector<Expression> unit;
        unit.reserve(direction.child_count());
        std::size_t nodes = 0;
        for (std::size_t i = 0; i < direction.child_count(); ++i)
            work.component(unit, work.simplified(take(divide(take(direction.child(i)),
                magnitude, context))), nodes);
        bool unresolved = false;
        for (std::size_t iteration = 0; iteration < order; ++iteration) {
            take(work.execution.step());
            auto partial = work.partial(value, variables[0], unresolved);
            auto sum = work.simplified(take(multiply(partial, unit[0], context)), unresolved);
            for (std::size_t i = 1; i < variables.size(); ++i) {
                partial = work.partial(value, variables[i], unresolved);
                const auto term = take(multiply(partial, unit[i], context));
                sum = work.simplified(take(add(std::move(sum), term, context)), unresolved);
            }
            value = std::move(sum);
        }
        return work.finish(std::move(value), unresolved);
    });
}
} // namespace lmcas::calculus
