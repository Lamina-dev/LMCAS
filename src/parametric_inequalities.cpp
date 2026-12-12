#include <lmcas/inequalities.hpp>
#include <lmcas/sets.hpp>

#include "polynomial_internal.hpp"

namespace lmcas::solve {
namespace {
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;
using Cases = std::vector<IntervalCase>;

bool satisfies(int sign, InequalityRelation relation, bool nonzero) {
    if (nonzero) return sign != 0;
    switch (relation) {
    case InequalityRelation::Greater: return sign > 0;
    case InequalityRelation::GreaterEqual: return sign >= 0;
    case InequalityRelation::Less: return sign < 0;
    case InequalityRelation::LessEqual: return sign <= 0;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid inequality relation"};
}

class ParameterWork {
public:
    ParameterWork(Expression variable, Context &context)
        : work_(variable, algebra::CoefficientDomain::Symbolic, context),
          execution_(context), variable_(std::move(variable)) {}

    void input(const Expression &expression, const std::vector<Expression> &parameters,
               std::vector<Condition> &premises) {
        work_.storage(parameters.size());
        for (const auto &parameter : parameters) {
            take(detail::measure(parameter, execution_));
            if (parameter.kind() != Kind::Symbol || same(parameter, variable_))
                throw Failure{ErrorCode::InvalidArgument, "invalid inequality parameter"};
        }
        take(detail::measure(expression, execution_));
        syntax(expression, parameters, premises);
    }

    Cases solve(const Expression &expression, InequalityRelation relation, bool nonzero = false) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        // Preserve parameter domains before rational coefficient normalization
        // can cancel them, even when no parameter remains in the solution.
        std::vector<Condition> premises;
        std::vector<Condition> holes;
        domains(expression, premises, holes);
        detail::AssumptionScope premise_scope(context(), premises);
        auto rational_input = nonzero ? take(power(expression, take(integer(2, context())), context())) : expression;
        auto rational = take(rational_inequality(std::move(rational_input), variable_,
            nonzero ? InequalityRelation::Greater : relation, context()));
        if (rational) {
            for (const auto &condition : rational->conditions) retain(condition, premises);
            return {{std::move(rational->intervals), std::move(premises)}};
        }

        auto polynomial = [&] {
            // These hypotheses are used only to derive coefficients. Their domains
            // are intersected with the answer below, including on the zero branch.
            detail::AssumptionScope hole_scope(context(), holes);
            auto simplified = take(semantics::formal_simplify(expression, context()));
            for (const auto &condition : simplified.conditions()) retain(condition, premises);
            auto result = take(algebra::coefficients(simplified.expression(), variable_,
                algebra::CoefficientDomain::Symbolic, context()));
            if (!result) throw Unsupported{};
            for (const auto &condition : result->conditions) retain(condition, premises);
            return std::move(result->coefficients);
        }();
        auto result = polynomial_cases(std::move(polynomial), relation, nonzero);
        for (const auto &hole : holes) {
            auto domain = solve(hole.subject, relation, true);
            Cases intersections;
            for (const auto &branch : result) {
                for (const auto &restriction : domain) {
                    work_.step();
                    work_.storage(work_.sum(branch.conditions.size(), restriction.conditions.size()));
                    auto conditions = branch.conditions;
                    bool active = true;
                    for (const auto &condition : restriction.conditions) {
                        if (!append(conditions, condition)) { active = false; break; }
                    }
                    if (!active) continue;
                    detail::AssumptionScope scope(context(), conditions);
                    auto set = take(sets::intersect(branch.intervals, restriction.intervals, context()));
                    if (!set) throw Unsupported{};
                    work_.storage(work_.sum(intersections.size(), 1));
                    intersections.push_back({std::move(*set), std::move(conditions)});
                }
            }
            result = std::move(intersections);
        }
        for (auto &branch : result) {
            work_.storage(work_.sum(branch.conditions.size(), premises.size()));
            branch.conditions.insert(branch.conditions.begin(), premises.begin(), premises.end());
        }
        return result;
    }

    void publish(Cases &cases, const std::vector<Condition> &premises) {
        work_.storage(cases.size());
        for (auto &branch : cases) {
            work_.storage(work_.sum(branch.conditions.size(), premises.size()));
            branch.conditions.insert(branch.conditions.begin(), premises.begin(), premises.end());
            work_.measure_output(branch.intervals);
            for (const auto &condition : branch.conditions) work_.measure_output(condition);
        }
    }

private:
    Context &context() { return execution_.context(); }
    bool same(const Expression &left, const Expression &right) {
        return take(detail::structural_equal(left, right, execution_));
    }
    bool dependent(const Expression &value) {
        return take(detail::occurs_free(value, variable_, execution_));
    }
    bool append(std::vector<Condition> &conditions, const Condition &condition) {
        detail::AssumptionScope scope(context(), conditions);
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined)
            return proof.verdict() == Verdict::Proven;
        work_.storage(work_.sum(conditions.size(), 1));
        conditions.push_back(condition);
        return true;
    }
    void retain(const Condition &condition, std::vector<Condition> &premises) {
        if (take(semantics::detail::condition_occurs_free(condition, variable_, execution_))) throw Unsupported{};
        if (!append(premises, condition))
            throw Failure{ErrorCode::Domain, "inequality premise is false"};
    }
    void syntax(const Expression &value, const std::vector<Expression> &parameters,
                std::vector<Condition> &premises) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (value.precision() != 0) throw Unsupported{};
        switch (value.kind()) {
        case Kind::Number:
            if (!value.number_properties()->finite) throw Unsupported{};
            return;
        case Kind::Symbol:
            if (same(value, variable_)) return;
            for (const auto &parameter : parameters) {
                if (same(value, parameter)) {
                    retain({value, Property::Real}, premises);
                    return;
                }
            }
            throw Unsupported{};
        case Kind::Power: {
            const auto exponent = take(value.child(1)).number_properties();
            if (!exponent || !exponent->integer) throw Unsupported{};
            break;
        }
        case Kind::Add:
        case Kind::NaryAdd:
        case Kind::NaryMultiply:
        case Kind::Subtract:
        case Kind::Multiply:
        case Kind::Divide:
        case Kind::Negate: break;
        default: throw Unsupported{};
        }
        for (std::size_t i = 0; i < value.child_count(); ++i)
            syntax(take(value.child(i)), parameters, premises);
    }
    void domains(const Expression &value, std::vector<Condition> &premises,
                 std::vector<Condition> &holes) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        for (std::size_t i = 0; i < value.child_count(); ++i)
            domains(take(value.child(i)), premises, holes);
        std::optional<Expression> divisor;
        if (value.kind() == Kind::Divide) divisor = take(value.child(1));
        if (value.kind() == Kind::Power) {
            const auto exponent = *take(value.child(1)).number_properties();
            if (exponent.zero || exponent.signbit) divisor = take(value.child(0));
        }
        if (!divisor) return;
        detail::AssumptionScope scope(context(), premises);
        auto &conditions = dependent(*divisor) ? holes : premises;
        if (!append(conditions, {*divisor, Property::Nonzero}))
            throw Failure{ErrorCode::Domain, "zero inequality divisor"};
    }
    Expression normalized(Expression set) {
        auto result = take(sets::normalize(std::move(set), context()));
        if (!result) throw Unsupported{};
        return std::move(*result);
    }
    Expression half_line(const Expression &root, bool above, bool closed) {
        auto bound = take(infinity(above ? InfinitySign::Positive : InfinitySign::Negative, context()));
        auto interval = above ? take(sets::interval(root, std::move(bound), closed, false, context())) :
            take(sets::interval(std::move(bound), root, false, closed, context()));
        return normalized(take(sets::interval_union({std::move(interval)}, context())));
    }
    IntervalCase rational_solution(Expression expression, InequalityRelation relation, bool nonzero) {
        if (nonzero) expression = take(power(std::move(expression), take(integer(2, context())), context()));
        auto result = take(rational_inequality(std::move(expression), variable_,
            nonzero ? InequalityRelation::Greater : relation, context()));
        if (!result) throw Unsupported{};
        return std::move(*result);
    }
    Cases polynomial_cases(std::vector<Expression> coefficients, InequalityRelation relation, bool nonzero) {
        bool rational = true;
        for (const auto &coefficient : coefficients) {
            work_.step();
            if (!coefficient.number_properties()) rational = false;
        }
        if (rational) {
            auto polynomial = take(algebra::polynomial(std::move(coefficients), variable_,
                algebra::CoefficientDomain::Rational, context()));
            return {rational_solution(std::move(polynomial.expression), relation, nonzero)};
        }
        if (coefficients.size() == 2) {
            const auto slope = coefficients[1].number_properties();
            if (!slope || slope->zero) throw Unsupported{};
            auto root = take(negate(take(divide(coefficients[0], coefficients[1], context())), context()));
            auto simplified = take(semantics::formal_simplify(root, context()));
            std::vector<Condition> conditions;
            for (const auto &condition : simplified.conditions()) retain(condition, conditions);
            root = simplified.expression();
            retain({root, Property::Real}, conditions);
            detail::AssumptionScope scope(context(), conditions);
            if (nonzero) {
                auto point = take(sets::interval(root, root, true, true, context()));
                auto complement = take(sets::complement(std::move(point), context()));
                if (!complement) throw Unsupported{};
                return {{std::move(*complement), std::move(conditions)}};
            }
            const bool above = satisfies(1, relation, false) != slope->signbit;
            return {{half_line(root, above, satisfies(0, relation, false)), std::move(conditions)}};
        }
        const bool quadratic = coefficients.size() == 3 && work_.is_zero(coefficients[0]) &&
            work_.is_zero(coefficients[1]);
        if (coefficients.size() != 1 && !quadratic) throw Unsupported{};
        const auto &coefficient = coefficients.back();
        std::vector<Condition> premises;
        retain({coefficient, Property::Real}, premises);
        detail::AssumptionScope scope(context(), premises);
        Cases result;
        for (const int sign : {1, 0, -1}) {
            auto conditions = premises;
            const Condition condition{coefficient, sign > 0 ? Property::Positive :
                sign == 0 ? Property::Nonzero : Property::Nonnegative, sign > 0};
            if (!append(conditions, condition)) continue;
            auto sample = take(integer(sign, context()));
            if (quadratic && sign != 0)
                sample = take(multiply(std::move(sample), take(power(variable_, take(integer(2, context())), context())), context()));
            work_.storage(work_.sum(result.size(), 1));
            auto branch = rational_solution(std::move(sample), relation, nonzero);
            for (const auto &condition : branch.conditions) retain(condition, conditions);
            result.push_back({std::move(branch.intervals), std::move(conditions)});
        }
        return result;
    }

    PolynomialWork work_;
    detail::Execution execution_;
    Expression variable_;
};
} // namespace

Outcome<std::optional<std::vector<IntervalCase>>> parametric_inequality(
    Expression expression, Expression variable, const std::vector<Expression> &parameters,
    InequalityRelation relation, Context &context) {
    return algebra::polynomial_detail::recognized<Cases>([&] {
        ParameterWork work(variable, context);
        (void)satisfies(0, relation, false);
        std::vector<Condition> premises;
        work.input(expression, parameters, premises);
        detail::AssumptionScope variable_scope(context, variable);
        detail::AssumptionScope premise_scope(context, premises);
        auto result = work.solve(expression, relation);
        work.publish(result, premises);
        return result;
    });
}
} // namespace lmcas::solve
