#include "inequalities_internal.hpp"
#include "parametric_roots.hpp"
#include "algebra/polynomial_resultant.hpp"
#include "algebra/rational_projection.hpp"
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>

namespace lmcas::solve {
namespace {
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::RingPolynomial;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;
using Cases = std::vector<IntervalCase>;
using inequality_detail::ray;
using inequality_detail::resolved;
using inequality_detail::satisfies;
using parametric_detail::normal;

Expression vertex(const Expression &a, const Expression &b, Context &context) {
    auto denominator = take(multiply(take(integer(2, context)), a, context));
    return normal(take(divide(take(negate(b, context)), denominator, context)), context);
}

Expression radius_squared(const Expression &center, const Expression &a, const Expression &c, Context &context) {
    return normal(take(subtract(take(power(center, take(integer(2, context)), context)),
        take(divide(c, a, context)), context)), context);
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
        if (auto rational = rational_solution(expression, relation, nonzero)) {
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
        for (const auto &hole : holes)
            result = intersect(result, solve(hole.subject, relation, true));
        for (auto &branch : result) {
            work_.storage(work_.sum(branch.conditions.size(), premises.size()));
            branch.conditions.insert(branch.conditions.begin(), premises.begin(), premises.end());
        }
        return result;
    }

    Cases intersect(const Cases &left, const Cases &right) {
        Cases result;
        for (const auto &branch : left) {
            for (const auto &restriction : right) {
                work_.step();
                work_.storage(work_.sum(branch.conditions.size(), restriction.conditions.size()));
                auto conditions = branch.conditions;
                bool active = true;
                for (const auto &condition : restriction.conditions) {
                    if (!append(conditions, condition)) { active = false; break; }
                }
                if (!active) continue;
                detail::AssumptionScope scope(context(), conditions);
                auto set = resolved(take(sets::intersect(branch.intervals, restriction.intervals, context())));
                work_.storage(work_.sum(result.size(), 1));
                result.push_back({std::move(set), std::move(conditions)});
            }
        }
        return result;
    }

    bool has_divisors() const { return has_divisors_; }

    void parameter_domains(const Expression &expression, Conditions &premises) {
        Conditions holes;
        domains(expression, premises, holes);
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
            if (exponent->signbit || exponent->zero) has_divisors_ = true;
            break;
        }
        case Kind::Divide:
            if (!take(value.child(1)).number_properties()) has_divisors_ = true;
            break;
        case Kind::Add:
        case Kind::NaryAdd:
        case Kind::NaryMultiply:
        case Kind::Subtract:
        case Kind::Multiply:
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
    std::optional<IntervalCase> rational_solution(Expression expression, InequalityRelation relation, bool nonzero) {
        if (nonzero) expression = take(power(std::move(expression), take(integer(2, context())), context()));
        return take(rational_inequality(std::move(expression), variable_,
            nonzero ? InequalityRelation::Greater : relation, context()));
    }

    template<class F>
    void signs(const Expression &value, const Conditions &premises, F &&visit) {
        for (const int sign : {1, 0, -1}) {
            auto branch = premises;
            if (!append(branch, {value, sign > 0 ? Property::Positive :
                sign < 0 ? Property::Negative : Property::Zero})) continue;
            detail::AssumptionScope scope(context(), branch);
            visit(sign, branch);
        }
    }

    Cases symbolic_cases(const std::vector<Expression> &c, InequalityRelation relation, bool nonzero) {
        Cases result;
        const auto emit = [&](std::vector<Expression> spans, const Conditions &conditions) {
            work_.storage(work_.sum(result.size(), 1));
            result.push_back({take(sets::interval_union(std::move(spans), context())), conditions});
        };
        const bool closed = satisfies(0, relation, nonzero);
        signs(c.back(), {}, [&](int leading, const Conditions &guards) {
            if (!leading) {
                auto lower = polynomial_cases({c.begin(), c.end() - 1}, relation, nonzero);
                for (auto &branch : lower) {
                    work_.storage(work_.sum(result.size(), 1));
                    branch.conditions.insert(branch.conditions.begin(), guards.begin(), guards.end());
                    result.push_back(std::move(branch));
                }
                return;
            }
            const bool outside = satisfies(leading, relation, nonzero);
            if (c.size() == 2) {
                auto opposite = normal(take(negate(c[0], context())), context());
                auto root = normal(take(divide(opposite, c[1], context())), context());
                if (!root.number_properties() && !c[1].number_properties()) {
                    auto reduced = take(algebra::cancel(root, context()));
                    if (take(semantics::check_conditions(reduced.conditions(), context())) == Verdict::Proven)
                        root = reduced.expression();
                }
                if (nonzero) emit({ray(root, false, false, context()), ray(root, true, false, context())}, guards);
                else emit({ray(std::move(root), outside, closed, context())}, guards);
                return;
            }

            // The squared distance from the vertex orders the roots for either
            // sign of the leading coefficient, without dividing by |a|.
            auto center = vertex(c[2], c[1], context());
            auto radius = radius_squared(center, c[2], c[0], context());
            signs(radius, guards, [&](int sign, const Conditions &conditions) {
                if (sign < 0 || (!sign && outside == closed)) {
                    if (outside) emit({inequality_detail::entire_line(context())}, conditions);
                    else emit({}, conditions);
                    return;
                }
                auto lower = center, upper = center;
                if (sign > 0) {
                    auto distance = take(apply(Function::Sqrt, radius, context()));
                    lower = normal(take(subtract(center, distance, context())), context());
                    upper = normal(take(add(center, distance, context())), context());
                }
                if (nonzero && sign > 0)
                    emit({ray(lower, false, false, context()), take(sets::interval(lower, upper, false, false, context())),
                        ray(upper, true, false, context())}, conditions);
                else if (outside) emit({ray(lower, false, closed, context()), ray(upper, true, closed, context())}, conditions);
                else emit({take(sets::interval(lower, upper, closed, closed, context()))}, conditions);
            });
        });
        return result;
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
            auto result = rational_solution(std::move(polynomial.expression), relation, nonzero);
            if (!result) throw Unsupported{};
            return {std::move(*result)};
        }
        const bool quadratic = coefficients.size() == 3 && work_.is_zero(coefficients[0]) &&
            work_.is_zero(coefficients[1]);
        if (!quadratic && (coefficients.size() == 2 || coefficients.size() == 3))
            return symbolic_cases(coefficients, relation, nonzero);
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
            if (!branch) throw Unsupported{};
            for (const auto &condition : branch->conditions) retain(condition, conditions);
            result.push_back({std::move(branch->intervals), std::move(conditions)});
        }
        return result;
    }

    PolynomialWork work_;
    detail::Execution execution_;
    Expression variable_;
    bool has_divisors_ = false;
};

// Cohen-Hörmander sign determination. Even rows are open intervals, odd
// rows are their separating points. For one parameter we isolate sections
// over Q; otherwise we retain the projection signs as polynomial guards.
class SignChart {
    using Row = std::vector<int>;
    using Table = std::vector<Row>;
    struct Section {
        std::size_t column;
        Coefficients monic;
    };
    struct Cell {
        Expression domain;
        Table rows;
        Conditions guards;
        std::vector<Section> sections;
    };
    using Cells = std::vector<Cell>;
    struct GcdChain {
        std::size_t source, size, remainder;
    };
    struct Column {
        const RingPolynomial *polynomial;
        std::size_t size;
        int leading;
        std::optional<GcdChain> chain = {};
    };
    struct Anchor {
        std::size_t divisor, remainder;
        int multiplier;
    };
    struct Factor {
        std::size_t column;
        bool odd;
    };
    struct Test {
        Kind kind;
        std::size_t left, right;
        bool accepts[3];
        std::vector<std::size_t> holes;
        std::vector<Factor> factors = {};
    };

public:
    SignChart(Expression variable, Expression parameter, Context &context)
        : context_(context), execution_(context),
          coordinate_(variable, algebra::CoefficientDomain::Symbolic, context),
          work_(parameter, algebra::CoefficientDomain::Rational, context) {}

    SignChart(Expression variable, Context &context)
        : context_(context), execution_(context),
          coordinate_(variable, algebra::CoefficientDomain::Symbolic, context),
          work_(variable, algebra::CoefficientDomain::Symbolic, context), symbolic_(true) {}

    void add(const Inequality &input) {
        auto test = atom(input.expression);
        for (int s = -1; s <= 1; ++s) test.accepts[s + 1] = satisfies(s, input.relation);
        require(store(std::move(test)));
    }

    void require(std::size_t test) {
        if (predicate_) test = store({Kind::LogicalAnd, *predicate_, test, {}, {}});
        predicate_ = test;
    }

    std::size_t predicate(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        const auto kind = value.kind();
        if (kind == Kind::LogicalAnd || kind == Kind::LogicalOr || kind == Kind::LogicalImplies ||
            kind == Kind::LogicalNot) {
            auto left = predicate(take(value.child(0)));
            auto right = kind == Kind::LogicalNot ? left : predicate(take(value.child(1)));
            return store({kind, left, right, {}, {}});
        }
        if (kind == Kind::Number) {
            const auto boolean = take(detail::boolean_value(value, execution_));
            if (!boolean) throw Unsupported{};
            return constant(*boolean);
        }
        if (kind == Kind::Quantifier) return quantified(value);
        if (kind == Kind::Membership) return membership(take(value.child(0)), take(value.child(1)));
        if (!value.relation_op()) throw Unsupported{};
        auto left = take(value.child(0)), right = take(value.child(1));
        if (!(left.shape() == Shape{}) || !(right.shape() == Shape{})) throw Unsupported{};
        const auto zero = [](const Expression &value) {
            const auto n = value.number_properties();
            return n && n->zero && !value.precision();
        };
        const bool reversed = zero(left);
        auto test = atom(reversed ? right : zero(right) ? left :
            take(subtract(std::move(left), std::move(right), context_)));
        const auto op = *value.relation_op();
        test.accepts[0] = op == RelationOp::Less || op == RelationOp::LessEqual || op == RelationOp::NotEqual;
        test.accepts[1] = op == RelationOp::Equal || op == RelationOp::LessEqual || op == RelationOp::GreaterEqual;
        test.accepts[2] = op == RelationOp::Greater || op == RelationOp::GreaterEqual || op == RelationOp::NotEqual;
        if (reversed) std::swap(test.accepts[0], test.accepts[2]);
        return store(std::move(test));
    }

    void restrict(const Condition &condition) {
        if (condition.scope) throw Unsupported{};
        if (condition.truth && (condition.property == Property::Real || condition.property == Property::Finite ||
            condition.property == Property::Defined || condition.property == Property::ExtendedReal)) {
            auto test = atom(condition.subject);
            std::fill_n(test.accepts, 3, true);
            require(store(std::move(test)));
            return;
        }
        auto guard = take(condition_predicate(condition, context_));
        if (!guard) throw Unsupported{};
        require(predicate(*guard));
    }

    Expression eliminate(QuantifierType quantifier) {
        auto result = take(sets::interval_union({}, context_));
        const bool exists = quantifier == QuantifierType::Exists;
        const auto witness = [&](const Row &row) { return truth(*predicate_, row).value_or(false) == exists; };
        for (auto &cell : partition()) {
            if (std::any_of(cell.rows.begin(), cell.rows.end(), witness))
                result = resolved(take(sets::unite(std::move(result), std::move(cell.domain), context_)));
        }
        if (!exists) result = resolved(take(sets::complement(std::move(result), context_)));
        work_.measure_output(result);
        return result;
    }

    Expression parameter_set(const Expression &parameter, QuantifierType quantifier) {
        const auto cells = decisions(quantifier == QuantifierType::ForAll);
        std::optional<Expression> predicate;
        for (const auto &[guards, answer] : cells) {
            if (!answer.value_or(false)) continue;
            if (guards.empty()) return inequality_detail::entire_line(context_);
            std::optional<Expression> part;
            for (const auto &guard : guards) {
                auto term = take(condition_predicate(guard, context_));
                if (!term) throw Unsupported{};
                part = part ? take(relations::logical_and(std::move(*part), std::move(*term), context_)) :
                    std::move(*term);
            }
            predicate = predicate ? take(relations::logical_or(std::move(*predicate), std::move(*part), context_)) :
                std::move(*part);
        }
        if (!predicate) return take(sets::interval_union({}, context_));
        auto set = take(set_builder(parameter, take(sets::number_domain(NumberDomain::Reals, context_)),
            std::move(*predicate), context_));
        work_.measure_output(set);
        return set;
    }

    static Verdict decide(const Expression &value, bool defined_only, Context &context) {
        return bound_chart(value, context, [&](SignChart &chart, bool all) {
            auto cells = chart.decisions(all);
            const auto first = cells.front().second;
            for (const auto &cell : cells) {
                chart.work_.step();
                if (cell.second.has_value() != first.has_value() || (!defined_only && cell.second != first))
                    return Verdict::Undetermined;
            }
            if (defined_only) return first ? Verdict::Proven : Verdict::Disproven;
            if (!first) throw Failure{ErrorCode::Domain, "quantifier predicate is undefined"};
            return *first ? Verdict::Proven : Verdict::Disproven;
        });
    }

    static Expression region(const Expression &value, Context &context) {
        return bound_chart(value, context, [](SignChart &chart, bool) {
            auto cases = chart.fibers(true);
            if (cases.size() != 1 || !cases.front().conditions.empty()) throw Unsupported{};
            chart.work_.measure_output(cases.front().intervals);
            return std::move(cases.front().intervals);
        });
    }

    Cases fibers(bool require_defined = false) {
        Cases result;
        std::vector<std::pair<Expression, Expression>> groups;
        for (auto &cell : partition(true)) {
            std::vector<Expression> spans;
            std::optional<std::size_t> start;
            for (std::size_t i = 0; i <= cell.rows.size(); ++i) {
                const auto member = i < cell.rows.size() ? truth(*predicate_, cell.rows[i]) : std::optional<bool>(false);
                if (require_defined && !member) throw Unsupported{};
                if (member.value_or(false)) {
                    if (!start) start = i;
                } else if (start) {
                    auto lower = !*start ? take(infinity(InfinitySign::Negative, context_)) :
                        endpoint(cell, (*start - 1) | 1U);
                    auto upper = i == cell.rows.size() ? take(infinity(InfinitySign::Positive, context_)) :
                        endpoint(cell, (i - 1) | 1U);
                    take(execution_.terms(spans.size() + 1));
                    spans.push_back(take(sets::interval(std::move(lower), std::move(upper),
                        *start % 2 != 0, i % 2 == 0, context_)));
                    start.reset();
                }
            }
            auto set = take(sets::interval_union(std::move(spans), context_));
            if (symbolic_) {
                work_.storage(work_.sum(result.size(), 1));
                result.push_back({std::move(set), std::move(cell.guards)});
                continue;
            }
            auto group = std::find_if(groups.begin(), groups.end(), [&](const auto &item) {
                return take(detail::structural_equal(set, item.first, execution_));
            });
            if (group == groups.end()) {
                take(execution_.terms(groups.size() + 1));
                groups.emplace_back(std::move(set), std::move(cell.domain));
            } else group->second = resolved(take(sets::unite(group->second, cell.domain, context_)));
        }
        work_.storage(groups.size());
        for (auto &group : groups) {
            auto guard = take(relations::membership(work_.variable(), std::move(group.second), context_));
            result.push_back({std::move(group.first), {{std::move(guard), Property::Truth}}});
        }
        return result;
    }

private:
    std::size_t store(Test test) {
        take(execution_.terms(tests_.size() + 1));
        tests_.push_back(std::move(test));
        return tests_.size() - 1;
    }

    std::size_t constant(bool truth) {
        auto test = atom(work_.zero());
        test.accepts[1] = truth;
        return store(std::move(test));
    }

    template<class F>
    static auto bound_chart(const Expression &value, Context &context, F evaluate)
        -> decltype(evaluate(std::declval<SignChart &>(), false)) {
        detail::Execution execution(context);
        // The binder declares its own domain, not that of the free coefficients.
        for (const auto &symbol : take(free_variables(value, context))) {
            const auto real = take(semantics::query(symbol, Property::Real, context));
            if (!real.conditions().empty() || real.verdict() != Verdict::Proven) throw Unsupported{};
        }
        // Set binders admit arbitrary values. Rebind to a fresh scalar before
        // extracting coefficients, without capturing any outer assumptions.
        const auto &bound = *detail::binding_variable(value);
        auto variable = take(detail::fresh_variable(bound.symbol_name(), {&value}, execution));
        auto domain = take(value.child(1));
        auto rebound = take(substitute(take(value.child(0)), take(rule(bound, variable, context)), context));
        const bool all = value.quantifier_type() == QuantifierType::ForAll;
        detail::AssumptionScope scope(context, variable);
        SignChart inner(variable, context);
        auto body = inner.predicate(rebound);
        if (domain.number_domain() != NumberDomain::Reals) {
            if (take(detail::occurs_free(domain, bound, execution))) throw Unsupported{};
            auto inside = inner.membership(variable, domain);
            body = inner.store({all ? Kind::LogicalImplies : Kind::LogicalAnd, inside, body, {}, {}});
        }
        inner.require(body);
        return evaluate(inner, all);
    }

    std::size_t quantified(const Expression &value) {
        auto cells = bound_chart(value, context_, [](SignChart &inner, bool all) { return inner.decisions(all); });

        // Undefined sections must not become witnesses through negation.
        // On the defined cells use whichever disjunction is smaller.
        const auto count = [&](bool answer) {
            return std::count_if(cells.begin(), cells.end(), [&](const auto &cell) {
                return cell.second == answer;
            });
        };
        const bool complement = count(false) < count(true);
        std::optional<std::size_t> yes, undefined;
        for (auto &cell : cells) {
            if (cell.second == complement) continue;
            auto &target = cell.second ? yes : undefined;
            std::optional<std::size_t> part;
            for (const auto &guard : cell.first) {
                auto test = take(condition_predicate(guard, context_));
                if (!test) throw Unsupported{};
                auto term = predicate(*test);
                part = part ? store({Kind::LogicalAnd, *part, term, {}, {}}) : term;
            }
            if (!part) part = constant(true);
            target = target ? store({Kind::LogicalOr, *target, *part, {}, {}}) : *part;
        }
        if (!yes) yes = constant(complement);
        else if (complement) yes = store({Kind::LogicalNot, *yes, *yes, {}, {}});
        return undefined ? store({Kind::Quantifier, *undefined, *yes, {}, {}}) : *yes;
    }

    using Decisions = std::vector<std::pair<Conditions, std::optional<bool>>>;

    // Projection visits each sign subtree contiguously. If all its leaves
    // agree, none of the lower cuts are needed by the enclosing quantifier.
    void collapse(Decisions &cells, std::size_t begin, std::size_t end, std::size_t depth,
                  std::size_t &out) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        auto &first = cells[begin];
        if (std::all_of(cells.begin() + begin + 1, cells.begin() + end, [&](const auto &item) {
            work_.step();
            return item.second == first.second;
        })) {
            first.first.erase(first.first.begin() + depth, first.first.end());
            if (out != begin) cells[out] = std::move(first);
            ++out;
            return;
        }
        while (begin < end) {
            auto next = begin + 1;
            while (next < end && take(semantics::detail::condition_equal(
                cells[begin].first[depth], cells[next].first[depth], execution_))) ++next;
            collapse(cells, begin, next, depth + 1, out);
            begin = next;
        }
    }

    Decisions decisions(bool all) {
        Decisions result;
        for (auto &cell : partition()) {
            std::optional<bool> decision = all;
            for (const auto &row : cell.rows) {
                const auto value = truth(*predicate_, row);
                if (!value) decision.reset();
                else if (*value != all) {
                    decision = *value;
                    break;
                }
            }
            work_.storage(work_.sum(result.size(), 1));
            result.emplace_back(std::move(cell.guards), decision);
        }
        std::size_t out = 0;
        collapse(result, 0, result.size(), 0, out);
        result.resize(out);
        return result;
    }

    std::size_t membership(const Expression &value, const Expression &set) {
        auto valid = atom(value);
        std::fill_n(valid.accepts, 3, true);
        const auto defined = store(std::move(valid));
        if (set.number_domain() == NumberDomain::Reals) return defined;
        if (set.kind() == Kind::FiniteSet) {
            if (!set.child_count()) return store({Kind::LogicalNot, defined, defined, {}, {}});
            auto result = predicate(take(relations::relation(RelationOp::Equal, value, take(set.child(0)), context_)));
            for (std::size_t i = 1; i < set.child_count(); ++i) {
                auto term = predicate(take(relations::relation(RelationOp::Equal, value, take(set.child(i)), context_)));
                result = store({Kind::LogicalOr, result, term, {}, {}});
            }
            return result;
        }
        if (set.kind() != Kind::Interval && set.kind() != Kind::IntervalUnion) throw Unsupported{};
        // The bounds can cross as parameters move. Test the two cuts on
        // each fiber instead of requiring a global order to normalize.
        const bool single = set.kind() == Kind::Interval;
        std::optional<std::size_t> result;
        for (std::size_t i = 0; i < (single ? 1 : set.child_count()); ++i) {
            auto span = single ? set : take(set.child(i));
            const auto closure = *span.interval_closure();
            auto part = defined;
            for (auto j : {0, 1}) {
                auto bound = take(span.child(j));
                if (const auto n = bound.number_properties(); n && !n->finite) {
                    if (n->signbit == (j != 0)) part = store({Kind::LogicalNot, defined, defined, {}, {}});
                    continue;
                }
                auto op = j ? (closure.upper_closed ? RelationOp::LessEqual : RelationOp::Less) :
                    (closure.lower_closed ? RelationOp::GreaterEqual : RelationOp::Greater);
                auto cut = predicate(take(relations::relation(op, value, bound, context_)));
                // Undefined bounds invalidate the set even when a previous
                // cut or a different interval decides membership.
                auto &holes = tests_[defined].holes;
                const auto &test = tests_[cut];
                work_.storage(work_.sum(holes.size(), test.holes.size()));
                holes.insert(holes.end(), test.holes.begin(), test.holes.end());
                part = store({Kind::LogicalAnd, part, cut, {}, {}});
            }
            result = result ? store({Kind::LogicalOr, *result, part, {}, {}}) : part;
        }
        return result ? *result : store({Kind::LogicalNot, defined, defined, {}, {}});
    }

    std::size_t column(const Expression &value) {
        auto coefficients = coordinate_.input(value);
        RingPolynomial polynomial;
        work_.storage(coefficients.size());
        for (const auto &c : coefficients) polynomial.push_back(work_.input(c));
        if (!coordinate_.premises().empty() || !work_.premises().empty()) throw Unsupported{};
        while (!polynomial.empty() && polynomial.back().empty()) polynomial.pop_back();
        for (std::size_t i = 0; i < polynomials_.size(); ++i) {
            const auto &old = polynomials_[i];
            work_.step();
            if (old.size() == polynomial.size() && std::equal(old.begin(), old.end(), polynomial.begin(),
                [&](const Coefficients &a, const Coefficients &b) {
                    return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(),
                        [&](const auto &x, const auto &y) { return take(detail::structural_equal(x, y, execution_)); });
                })) return i;
        }
        take(execution_.terms(polynomials_.size() + 1));
        polynomials_.push_back(std::move(polynomial));
        return polynomials_.size() - 1;
    }

    enum class Part { Numerator, Denominator, Hole };

    // Project a factored basis rather than the expanded product. A positive
    // even power preserves its zero sections but not the sign of its base.
    void factors(Test &test, const Expression &value, Part part, bool odd = true) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (value.kind() == Kind::Negate) {
            if (part != Part::Hole && odd)
                factors(test, take(integer(-1, context_)), part, true);
            factors(test, take(value.child(0)), part, odd);
            return;
        }
        if (value.kind() == Kind::Multiply || value.kind() == Kind::NaryMultiply) {
            for (std::size_t i = 0; i < value.child_count(); ++i)
                factors(test, take(value.child(i)), part, odd);
            return;
        }
        if (value.kind() == Kind::Power) {
            const auto exponent = take(value.child(1));
            const auto n = exponent.number_properties();
            if (n && n->integer && !n->signbit && !n->zero && !exponent.precision()) {
                const auto degree = work_.exponent_size(exponent);
                factors(test, take(value.child(0)), part, odd && (degree & 1U));
                return;
            }
        }
        const auto index = column(value);
        if (part != Part::Numerator) {
            take(execution_.terms(test.holes.size() + 1));
            test.holes.push_back(index);
        }
        if (part != Part::Hole) {
            take(execution_.terms(test.factors.size() + 1));
            test.factors.push_back({index, odd});
        }
    }

    Test atom(const Expression &expression) {
        auto fraction = take(semantics::detail::rational_form(expression, context_));
        if (!fraction) throw Unsupported{};
        Test result{Kind::Relation, 0, 0, {}, {}};
        factors(result, fraction->numerator, Part::Numerator);
        if (fraction->denominator) factors(result, *fraction->denominator, Part::Denominator);
        // The final denominator need not include a divisor lost to a
        // reciprocal or a zero power. Keep these guards local to this atom.
        for (const auto &condition : fraction->conditions) {
            if (condition.scope || !condition.truth) throw Unsupported{};
            if (condition.property != Property::Nonzero && condition.property != Property::Finite &&
                condition.property != Property::Defined) throw Unsupported{};
            auto divisor = take(semantics::detail::rational_form(condition.subject, context_));
            if (!divisor) throw Unsupported{};
            if (condition.property == Property::Nonzero) factors(result, divisor->numerator, Part::Hole);
            if (divisor->denominator) factors(result, *divisor->denominator, Part::Hole);
        }
        return result;
    }

    std::optional<bool> truth(std::size_t index, const Row &row) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        const auto &test = tests_[index];
        if (test.kind == Kind::Relation) {
            for (auto hole : test.holes) {
                work_.step();
                if (!row[hole]) return {};
            }
            int sign = 1;
            for (const auto &factor : test.factors) {
                work_.step();
                const auto s = row[factor.column];
                if (!s) return test.accepts[1];
                if (factor.odd) sign *= s;
            }
            return test.accepts[1 + sign];
        }
        const auto left = truth(test.left, row);
        if (!left) return {};
        if (test.kind == Kind::Quantifier && *left) return {};
        if (test.kind == Kind::LogicalNot) return !*left;
        if (test.kind == Kind::LogicalAnd && !*left) return false;
        if (test.kind == Kind::LogicalOr && *left) return true;
        if (test.kind == Kind::LogicalImplies && !*left) return true;
        return truth(test.right, row);
    }

    Cells partition(bool sections = false) {
        sections_ = sections;
        std::vector<Column> columns;
        work_.storage(polynomials_.size());
        for (const auto &p : polynomials_) columns.push_back({&p, p.size(), 0});
        auto cells = project(std::move(columns), 0, inequality_detail::entire_line(context_));
        if (cells.empty() || !work_.premises().empty() || !coordinate_.premises().empty()) throw Unsupported{};
        return cells;
    }

    std::vector<PolynomialRoot> roots(Coefficients coefficients) {
        auto points = work_.roots(std::move(coefficients), RootDomain::Real);
        std::sort(points.begin(), points.end(), [&](const auto &a, const auto &b) {
            return take(numeric_compare(a.value, b.value, context_)) < 0;
        });
        return points;
    }

    // Split all three signs from one isolation. An even-multiplicity root
    // still has its own zero section but leaves the two sectors alike.
    std::array<std::vector<Expression>, 3> signs(const Coefficients &lead) {
        auto points = roots(work_.copy(lead));
        std::array<std::vector<Expression>, 3> spans;
        auto lower = take(infinity(InfinitySign::Negative, context_));
        int sign = lead.back().number_properties()->signbit ? -1 : 1;
        if (lead.size() % 2 == 0) sign = -sign;
        work_.storage(work_.sum(work_.product(2, points.size()), 1));
        for (const auto &root : points) {
            spans[1 + sign].push_back(take(sets::interval(lower, root.value, false, false, context_)));
            spans[1].push_back(take(sets::interval(root.value, root.value, true, true, context_)));
            lower = root.value;
            if (algebra::polynomial_detail::changes_sign_at(root)) sign = -sign;
        }
        spans[1 + sign].push_back(ray(std::move(lower), true, false, context_));
        return spans;
    }

    // Classify the leading coefficients before pseudo-division. On a zero
    // section the next lower coefficient must be classified in its own turn.
    Cells project(std::vector<Column> columns, std::size_t known, Expression domain) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        for (; known < columns.size(); ++known) {
            auto &c = columns[known];
            while (c.size && (*c.polynomial)[c.size - 1].empty()) --c.size;
            if (!c.size) continue;
            const auto &lead = (*c.polynomial)[c.size - 1];
            if (lead.size() == 1 && lead.front().number_properties()) {
                c.leading = lead.front().number_properties()->signbit ? -1 : 1;
                continue;
            }
            Cells result;
            if (symbolic_) {
                const auto &value = lead.front();
                const auto real = take(semantics::query(value, Property::Real, context_));
                if (!real.conditions().empty() || real.verdict() != Verdict::Proven) throw Unsupported{};
                for (int sign : {1, -1, 0}) {
                    Condition guard{value, sign > 0 ? Property::Positive :
                        sign < 0 ? Property::Negative : Property::Zero};
                    const auto proof = take(semantics::query(guard, context_));
                    if (proof.conditions().empty() && proof.verdict() == Verdict::Disproven) continue;
                    c.leading = sign;
                    if (!sign) --c.size;
                    if (proof.conditions().empty() && proof.verdict() == Verdict::Proven)
                        return project(std::move(columns), known + (sign != 0), std::move(domain));
                    // An undecided sign can still contradict an earlier guard
                    // once its consequences are propagated. Prune only that cell.
                    const Conditions branch{guard};
                    detail::AssumptionScope scope(context_, branch);
                    std::optional<semantics::detail::ScopedFacts> facts;
                    try {
                        facts.emplace(context_);
                    } catch (const Failure &failure) {
                        if (failure.code == ErrorCode::ConflictingRules) continue;
                        throw;
                    }
                    work_.storage(work_.sum(guards_.size(), 1));
                    guards_.push_back(std::move(guard));
                    work_.storage(columns.size());
                    auto parts = project(columns, known + (sign != 0), domain);
                    take(execution_.terms(work_.sum(result.size(), parts.size())));
                    for (auto &part : parts) result.push_back(std::move(part));
                    guards_.pop_back();
                }
                return result;
            }
            auto spans = signs(lead);
            for (int sign : {1, -1, 0}) {
                if (spans[1 + sign].empty()) continue;
                auto mask = take(sets::interval_union(std::move(spans[1 + sign]), context_));
                auto active = resolved(take(sets::intersect(domain, std::move(mask), context_)));
                if (!active.child_count()) continue;
                c.leading = sign;
                if (!sign) --c.size;
                work_.storage(columns.size());
                auto parts = project(columns, known + (sign != 0), std::move(active));
                take(execution_.terms(work_.sum(result.size(), parts.size())));
                for (auto &part : parts) result.push_back(std::move(part));
            }
            return result;
        }

        const auto pivot = static_cast<std::size_t>(std::max_element(columns.begin(), columns.end(),
            [](const Column &a, const Column &b) { return a.size < b.size; }) - columns.begin());
        const auto p = columns[pivot];
        if (p.size <= 1) {
            Row row;
            work_.storage(columns.size());
            for (const auto &c : columns) row.push_back(c.leading);
            Cells result;
            work_.storage(guards_.size());
            result.push_back({std::move(domain), {}, guards_, {}});
            result.back().rows.push_back(std::move(row));
            return result;
        }

        if (!sections_ && !symbolic_ && p.size == 3 && columns.size() == polynomials_.size() &&
            std::count_if(columns.begin(), columns.end(), [](const Column &c) { return c.size == 3; }) > 1)
            return virtual_samples(columns, domain);

        const auto width = columns.size();
        RingPolynomial derivative;
        work_.storage(p.size - 1);
        for (std::size_t i = 1; i < p.size; ++i)
            derivative.push_back(work_.convolution((*p.polynomial)[i], {take(numbers::from_unsigned(i, context_))}));
        columns[pivot] = {&derivative, derivative.size(), p.leading};
        std::vector<Anchor> anchors;
        std::vector<RingPolynomial> remainders;
        work_.storage(width);
        remainders.reserve(width);
        // RootOf indexes by multiplicity before real order. Follow the
        // Euclidean chain (P', rem(P,P')) already present in the chart so
        // that each fiber uses the square-free part *after* specialization.
        const bool source = sections_ && pivot < polynomials_.size() &&
            p.polynomial == &polynomials_[pivot] && p.polynomial->size() > 3;
        std::optional<Section> section;
        if (source && p.size <= 3)
            section = Section{pivot, section_coefficients(pivot, p.size, nullptr)};
        if (p.chain) {
            const auto size = columns[p.chain->remainder].size;
            if (size <= 1)
                section = Section{p.chain->source,
                    section_coefficients(p.chain->source, p.chain->size, size ? nullptr : &p)};
        }
        for (std::size_t i = 0; i < width; ++i) {
            auto &q = columns[i];
            if (q.size < 2) continue;
            int multiplier = 1;
            auto &r = remainders.emplace_back(remainder(p, q, multiplier));
            anchors.push_back({i, columns.size(), multiplier});
            if (source && p.size > 3 && i == pivot)
                q.chain = GcdChain{pivot, p.size, columns.size()};
            else if (p.chain && i == p.chain->remainder)
                q.chain = GcdChain{p.chain->source, p.chain->size, columns.size()};
            take(execution_.terms(columns.size() + 1));
            columns.push_back({&r, r.size(), 0});
        }
        auto parts = project(std::move(columns), width, std::move(domain));
        for (auto &part : parts)
            part.rows = lift(part.rows, anchors, width, pivot, p);
        if (symbolic_)
            parts.erase(std::remove_if(parts.begin(), parts.end(),
                [](const Cell &part) { return part.rows.empty(); }), parts.end());
        if (section) {
            for (auto &part : parts) {
                work_.storage(work_.sum(part.sections.size(), 1));
                work_.storage(section->monic.size());
                part.sections.push_back(*section);
            }
        }
        return parts;
    }

    // Quantification needs witnesses, not a common ordering of all roots.
    // Sample -infinity, each root of P and its right-hand germ. At P = 0,
    // replace every other quadratic Q by its affine pseudo-remainder; if
    // that vanishes too, Q' distinguishes a crossing from a double root.
    Cells virtual_samples(const std::vector<Column> &columns, const Expression &domain) {
        const auto width = columns.size();
        work_.storage(width);
        Row left;
        left.reserve(width);
        for (const auto &c : columns) left.push_back(c.size == 2 ? -c.leading : c.leading);
        Cells samples;
        samples.push_back({domain, {}, {}, {}});
        samples.back().rows.push_back(std::move(left));
        const Coefficients two{take(integer(2, context_))};
        for (std::size_t pivot = 0; pivot < width; ++pivot) {
            const auto &p = columns[pivot];
            if (p.size < 2) continue;
            const auto capacity = work_.product(2, width);
            work_.storage(capacity);
            std::vector<RingPolynomial> reduced;
            reduced.reserve(capacity);
            std::vector<Column> basis;
            basis.reserve(capacity);
            std::vector<int> multiplier(width, 1);
            std::vector<std::size_t> derivative(width);
            const auto append = [&](RingPolynomial poly) {
                auto &stored = reduced.emplace_back(std::move(poly));
                basis.push_back({&stored, stored.size(), 0});
            };
            for (std::size_t i = 0; i < width; ++i) {
                const auto &q = columns[i];
                if (i != pivot && q.size >= p.size) append(remainder(q, p, multiplier[i]));
                else basis.push_back(q);
            }
            for (std::size_t i = 0; i < width; ++i) {
                if (i == pivot || columns[i].size != 3) continue;
                derivative[i] = basis.size();
                const auto &q = *columns[i].polynomial;
                append({work_.copy(q[1]), work_.convolution(q[2], two)});
            }
            for (auto &cell : project(std::move(basis), 0, domain)) {
                Table rows;
                for (std::size_t j = 1; j < cell.rows.size(); j += 2) {
                    const auto &point = cell.rows[j];
                    if (point[pivot]) continue;
                    work_.storage(work_.product(width, work_.sum(rows.size(), 2)));
                    Row root(width), right(width);
                    for (std::size_t i = 0; i < width; ++i) {
                        root[i] = right[i] = point[i] * multiplier[i];
                        if (root[i]) continue;
                        if (i == pivot) right[i] = cell.rows[j + 1][i];
                        else if (derivative[i] && point[derivative[i]]) right[i] = point[derivative[i]];
                        else right[i] = columns[i].leading;
                    }
                    rows.push_back(std::move(root));
                    rows.push_back(std::move(right));
                }
                if (rows.empty()) continue;
                work_.storage(work_.sum(samples.size(), 1));
                cell.rows = std::move(rows);
                samples.push_back(std::move(cell));
            }
        }
        return samples;
    }

    Coefficients section_coefficients(std::size_t source, std::size_t count, const Column *gcd) {
        const auto coefficients = [&](const RingPolynomial &p, std::size_t size) {
            work_.storage(size);
            Coefficients result;
            result.reserve(size);
            for (std::size_t i = 0; i < size; ++i) result.push_back(work_.output(p[i]));
            return result;
        };
        auto values = coefficients(polynomials_[source], count);
        if (gcd) {
            auto factor = coefficients(*gcd->polynomial, gcd->size);
            // The pivot leading coefficient was signed before division.
            // The remainder vanishes on the cell, not necessarily identically.
            Conditions nonzero{{factor.back(), Property::Nonzero}};
            detail::AssumptionScope scope(context_, nonzero);
            values = coordinate_.division(std::move(values), factor, true,
                algebra::CoefficientDomain::Symbolic).quotient;
        }
        auto lead = std::move(values.back());
        values.pop_back();
        for (auto &c : values) c = normal(take(divide(std::move(c), lead, context_)), context_);
        return values;
    }

    RingPolynomial remainder(Column p, Column q, int &multiplier) {
        const auto &b = *q.polynomial;
        const auto &a = *p.polynomial;
        // Virtual substitution at the affine section -b0/b1, including
        // the vertex P'=0. Homogenization avoids division on a degree drop.
        // lift() supplies the one-sided signs of the adjacent open sectors.
        if (q.size == 2) {
            auto value = work_.combined(work_.convolution(a[p.size - 2], b[1]),
                work_.convolution(a[p.size - 1], b[0]), true);
            multiplier = q.leading;
            Coefficients scale;
            for (std::size_t i = p.size - 2; i; --i) {
                scale = work_.convolution(i == p.size - 2 ? b[1] : scale, b[1]);
                value = work_.combined(work_.convolution(a[i - 1], scale), work_.convolution(value, b[0]), true);
                multiplier *= q.leading;
            }
            RingPolynomial result;
            if (!value.empty()) result.push_back(std::move(value));
            return result;
        }
        RingPolynomial r;
        work_.storage(p.size);
        for (std::size_t i = 0; i < p.size; ++i) r.push_back(work_.copy((*p.polynomial)[i]));
        while (r.size() >= q.size) {
            const auto shift = r.size() - q.size;
            auto lead = std::move(r.back());
            r.pop_back();
            if (lead.empty()) continue;
            multiplier *= q.leading;
            for (std::size_t i = 0; i < r.size(); ++i) {
                auto product = work_.convolution(r[i], b[q.size - 1]);
                if (i >= shift)
                    product = work_.combined(std::move(product), work_.convolution(lead, b[i - shift]), true);
                r[i] = std::move(product);
            }
        }
        return r;
    }

    Table lift(const Table &rows, const std::vector<Anchor> &anchors, std::size_t width,
               std::size_t pivot, Column p) {
        Table result;
        const auto emit = [&](const Row &source, int sign) {
            take(execution_.terms(work_.product(width, result.size() + 1)));
            work_.storage(width);
            result.emplace_back(source.begin(), source.begin() + width);
            result.back()[pivot] = sign;
        };
        int left = p.size % 2 ? p.leading : -p.leading;
        for (std::size_t i = 1; i <= rows.size(); i += 2) {
            int right = p.leading;
            bool keep = false;
            if (i < rows.size()) {
                bool root = false;
                for (const auto &a : anchors) {
                    work_.step();
                    if (rows[i][a.divisor]) continue;
                    const auto sign = a.multiplier * rows[i][a.remainder];
                    if (root && sign != right) {
                        if (!symbolic_) throw Unsupported{};
                        return {};
                    }
                    right = sign;
                    root = true;
                    if (a.divisor != pivot) keep = true;
                }
                if (!root) continue;
            }
            // Between successive roots of P' and the other columns P is
            // strictly monotone. Opposite endpoint signs insert a simple root.
            // Inconsistent symbolic sign assignments cannot lift to a cell.
            if (symbolic_ && ((!left && !right) || (right - left) * rows[i - 1][pivot] < 0)) return {};
            if (result.size() % 2 == 0) emit(rows[i - 1], left ? left : right);
            if (left * right < 0) {
                emit(rows[i - 1], 0);
                emit(rows[i - 1], right);
            }
            if (i < rows.size() && (keep || !right)) emit(rows[i], right);
            left = right;
        }
        return result;
    }

    Expression endpoint(const Cell &cell, std::size_t point) {
        const auto &rows = cell.rows;
        for (std::size_t i = 0; i < polynomials_.size(); ++i) {
            work_.step();
            if (rows[point][i] || !rows[point - 1][i]) continue;
            const auto &p = polynomials_[i];
            const auto before = rows[point - 1][i], after = rows[point + 1][i];
            if (p.size() > 3) continue;
            // Opposite signs at infinity distinguish the affine degree drop.
            auto b = work_.output(p[1]);
            if (rows.front()[i] != rows.back()[i])
                return normal(take(divide(take(negate(work_.output(p[0]), context_)), b, context_)), context_);
            auto a = work_.output(p[2]);
            auto center = vertex(a, b, context_);
            if (before == after) return center;
            auto radius = radius_squared(center, a, work_.output(p[0]), context_);
            auto offset = take(apply(Function::Sqrt, radius, context_));
            return normal(before == rows.front()[i] ? take(subtract(center, offset, context_)) :
                take(lmcas::add(center, offset, context_)), context_);
        }
        for (const auto &section : cell.sections) {
            const auto i = section.column;
            if (rows[point][i] || !rows[point - 1][i]) continue;
            std::size_t index = 0;
            for (std::size_t j = 1; j < point; j += 2) {
                work_.step();
                if (!rows[j][i]) ++index;
            }
            work_.storage(work_.sum(section.monic.size(), 1));
            Coefficients arguments;
            arguments.reserve(section.monic.size() + 1);
            arguments.push_back(take(numbers::from_unsigned(index, context_)));
            arguments.insert(arguments.end(), section.monic.begin(), section.monic.end());
            auto root = take(apply(Function::RootOf, std::move(arguments), context_));
            // The chart certifies a real sheet. Keep that fact visible to
            // interval arithmetic even before structural substitution folds.
            return root.function() == Function::RootOf ?
                take(apply(Function::RealPart, std::move(root), context_)) : root;
        }
        throw Unsupported{};
    }

    Context &context_;
    detail::Execution execution_;
    PolynomialWork coordinate_, work_;
    bool symbolic_ = false;
    bool sections_ = false;
    Conditions guards_;
    std::vector<RingPolynomial> polynomials_;
    std::vector<Test> tests_;
    std::optional<std::size_t> predicate_;
};
} // namespace

Outcome<std::optional<Verdict>> inequality_detail::real_quantifier(const Expression &value,
    bool defined_only, Context &context) {
    return algebra::polynomial_detail::recognized<Verdict>([&] {
        return SignChart::decide(value, defined_only, context);
    });
}

Outcome<std::optional<Expression>> inequality_detail::real_builder(const Expression &value, Context &context) {
    return algebra::polynomial_detail::recognized<Expression>([&] { return SignChart::region(value, context); });
}
Outcome<std::optional<std::vector<IntervalCase>>> parametric_inequality(
    Expression expression, Expression variable, const std::vector<Expression> &parameters,
    InequalityRelation relation, Context &context) {
    return algebra::polynomial_detail::recognized<Cases>([&] {
        ParameterWork work(variable, context);
        (void)satisfies(0, relation);
        std::vector<Condition> premises;
        work.input(expression, parameters, premises);
        detail::AssumptionScope variable_scope(context, variable);
        detail::AssumptionScope premise_scope(context, premises);
        Cases result;
        try {
            result = work.solve(expression, relation);
        } catch (const Unsupported &) {
            if (parameters.empty()) throw;
            if (work.has_divisors()) work.parameter_domains(expression, premises);
            SignChart chart = parameters.size() == 1 ? SignChart(variable, parameters.front(), context) :
                SignChart(variable, context);
            chart.add({expression, relation});
            result = chart.fibers();
        }
        work.publish(result, premises);
        return result;
    });
}

Outcome<std::optional<std::vector<IntervalCase>>> inequality_detail::guarded_fibers(
    const std::vector<Inequality> &inputs, const Expression &variable, const std::vector<Expression> &parameters,
    const Conditions &restrictions, Context &context) {
    return algebra::polynomial_detail::recognized<Cases>([&] {
        ParameterWork work(variable, context);
        detail::Execution execution(context);
        Conditions premises;
        work.input(variable, parameters, premises);
        take(execution.terms(inputs.size()));
        for (const auto &input : inputs) {
            (void)satisfies(0, input.relation);
            work.input(input.expression, parameters, premises);
        }
        const bool dependent = !premises.empty() || std::any_of(inputs.begin(), inputs.end(), [&](const auto &input) {
            return std::any_of(parameters.begin(), parameters.end(), [&](const auto &parameter) {
                return take(detail::occurs_free(input.expression, parameter, execution));
            });
        });
        if (restrictions.empty() && !dependent) {
            auto answer = take(inequalities(inputs, variable, context));
            if (!answer) throw Unsupported{};
            return Cases{std::move(*answer)};
        }
        for (const auto &guard : restrictions) {
            if (guard.scope) throw Unsupported{};
            for (const auto &symbol : take(free_variables(guard.subject, context)))
                work.input(symbol, parameters, premises);
        }
        detail::AssumptionScope variable_scope(context, variable);
        if (work.has_divisors())
            for (const auto &input : inputs) work.parameter_domains(input.expression, premises);
        detail::AssumptionScope premise_scope(context, premises);
        const auto chart_fibers = [&] {
            SignChart chart = parameters.size() == 1 ? SignChart(variable, parameters.front(), context) :
                SignChart(variable, context);
            for (const auto &input : inputs) chart.add(input);
            for (const auto &guard : restrictions) chart.restrict(guard);
            auto result = chart.fibers();
            work.publish(result, premises);
            return result;
        };
        if (!restrictions.empty() || inputs.size() > 1 || work.has_divisors()) return chart_fibers();
        Cases result;
        try {
            result = work.solve(inputs.front().expression, inputs.front().relation);
        } catch (const Unsupported &) {
            return chart_fibers();
        }
        work.publish(result, premises);
        if (parameters.size() == 1 && result.size() > 1 &&
            std::any_of(result.begin(), result.end(), [](const IntervalCase &branch) {
                return std::count_if(branch.conditions.begin(), branch.conditions.end(),
                    [](const Condition &guard) { return guard.property != Property::Real; }) > 1;
            })) {
            auto partition = take(intersect_cases(result, inequality_detail::entire_line(context), context));
            if (partition) return std::move(*partition);
        }
        return result;
    });
}

Outcome<std::optional<std::vector<IntervalCase>>> parametric_inequalities(
    const std::vector<Inequality> &inputs, Expression variable,
    const std::vector<Expression> &parameters, Context &context) {
    return inequality_detail::guarded_fibers(inputs, variable, parameters, {}, context);
}

Outcome<std::optional<IntervalCase>> parameter_values(
    Expression predicate, Expression variable, Expression parameter, QuantifierType quantifier, Context &context,
    Conditions inherited) {
    return algebra::polynomial_detail::recognized<IntervalCase>([&] {
        if (quantifier != QuantifierType::ForAll && quantifier != QuantifierType::Exists)
            throw Failure{ErrorCode::InvalidArgument, "invalid inequality quantifier"};
        detail::Execution execution(context);
        take(detail::measure(variable, execution));
        take(detail::measure(parameter, execution));
        if (variable.kind() != Kind::Symbol || parameter.kind() != Kind::Symbol ||
            take(detail::structural_equal(variable, parameter, execution)))
            throw Failure{ErrorCode::InvalidArgument, "expected distinct inequality symbols"};
        take(detail::measure(predicate, execution));
        auto constraints = take(solution_conditions({variable, parameter}, true, std::move(inherited), context));
        detail::AssumptionScope x(context, variable);
        detail::AssumptionScope p(context, parameter);
        bool symbolic = false;
        const auto parameters = [&](const Expression &value) {
            for (auto &symbol : take(free_variables(value, context))) {
                if (take(detail::structural_equal(symbol, variable, execution)) ||
                    take(detail::structural_equal(symbol, parameter, execution))) continue;
                if (!(symbol.shape() == Shape{})) throw Unsupported{};
                symbolic = true;
                const auto real = take(semantics::query(symbol, Property::Real, context));
                if (!real.conditions().empty() || real.verdict() == Verdict::Undetermined)
                    take(append_conditions(constraints.premises, {{symbol, Property::Real}}, context));
                else if (real.verdict() == Verdict::Disproven) throw Unsupported{};
            }
        };
        parameters(predicate);
        for (const auto &guard : constraints.restrictions) parameters(guard.subject);
        detail::AssumptionScope scope(context, constraints.premises);
        SignChart chart = symbolic ? SignChart(variable, context) : SignChart(variable, parameter, context);
        chart.require(chart.predicate(predicate));
        for (const auto &guard : constraints.restrictions) chart.restrict(guard);
        auto result = symbolic ? chart.parameter_set(parameter, quantifier) : chart.eliminate(quantifier);
        return IntervalCase{std::move(result), std::move(constraints.premises)};
    });
}
} // namespace lmcas::solve
