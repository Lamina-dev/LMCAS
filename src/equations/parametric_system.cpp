#include <lmcas/parametric_system.hpp>
#include <lmcas/polynomial_system.hpp>
#include <lmcas/ideals.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/multivariate_factor.hpp>
#include <lmcas/rules.hpp>

#include "algebra/polynomial_internal.hpp"
#include "semantics/internal.hpp"
#include "parametric_roots.hpp"

namespace lmcas::solve {
namespace {
using algebra::polynomial_detail::take;
using algebra::polynomial_detail::Unsupported;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Matrix = std::vector<std::vector<Expression>>;

class ParametricWork {
public:
    ParametricWork(const std::vector<Expression> &equations, const std::vector<Expression> &unknowns,
                   const std::vector<Expression> &parameters, Context &context)
        : execution_(context), equations_(equations), unknowns_(unknowns), parameters_(parameters),
          zero_(take(integer(0, context))) {}

    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    void storage(std::size_t count) {
        take(execution_.terms(count));
        take(execution_.nodes(count));
    }
    bool equal(const Expression &left, const Expression &right) {
        return take(detail::structural_equal(left, right, execution_));
    }
    bool depends(const Expression &value, const std::vector<Expression> &variables) {
        for (const auto &variable : variables) {
            step();
            if (take(detail::occurs_free(value, variable, execution_))) return true;
        }
        return false;
    }
    void validate() {
        if (equations_.empty() || unknowns_.empty())
            throw Failure{ErrorCode::InvalidArgument, "parametric system requires equations and unknowns"};
        storage(equations_.size());
        storage(unknowns_.size());
        storage(parameters_.size());
        std::vector<Expression> names;
        for (const auto *list : {&unknowns_, &parameters_}) {
            for (const auto &name : *list) {
                take(detail::measure(name, execution_));
                if (name.kind() != ExpressionKind::Symbol)
                    throw Failure{ErrorCode::InvalidArgument, "parametric system variable must be a symbol"};
                for (const auto &old : names)
                    if (equal(old, name))
                        throw Failure{ErrorCode::InvalidArgument, "duplicate parametric system variable"};
                names.push_back(name);
            }
        }
        for (const auto &equation : equations_) {
            take(detail::measure(equation, execution_));
            if (!(equation.shape() == Shape{}))
                throw Failure{ErrorCode::InvalidArgument, "parametric system equation must be scalar"};
        }
    }
    ParametricSystemSolutions run(std::size_t index = 0) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (!index) validate();
        if (index < unknowns_.size()) {
            detail::AssumptionScope scope(context(), unknowns_[index], BindingDomain::Complex);
            return run(index + 1);
        }
        for (const auto &equation : equations_) {
            auto projected = take(semantics::detail::rational_form(equation, context()));
            if (!projected) throw Unsupported{};
            cleared_.push_back(std::move(projected->numerator));
            constraints_.insert(constraints_.end(), projected->conditions.begin(), projected->conditions.end());
        }
        Matrix matrix;
        if (linear_matrix(matrix)) {
            linear(std::move(matrix), 0, 0, {}, {});
        } else {
            auto basis = cleared_;
            bool lex = false;
            if (unknowns_.size() > 1) {
                auto variables = unknowns_;
                for (const auto &equation : cleared_)
                    for (auto &variable : take(free_variables(equation, context()))) {
                        bool found = false;
                        for (const auto &old : variables) if (equal(old, variable)) { found = true; break; }
                        if (!found) variables.push_back(std::move(variable));
                    }
                auto groebner = take(algebra::groebner_basis(basis, std::move(variables),
                    algebra::MonomialOrder::Lex, context()));
                if (groebner) {
                    basis = groebner->polynomials();
                    lex = true;
                }
            }
            solve_basis(std::move(basis), lex);
        }
        return std::move(result_);
    }
    ParametricSystemSolutions components(RootDomain domain, std::vector<Condition> constraints) {
        component_domain_ = domain;
        constraints_ = std::move(constraints);
        solve_basis(equations_, true);
        return std::move(result_);
    }
    std::vector<linear_algebra::RankCase> ranks(Matrix matrix, std::vector<Condition> conditions) {
        std::vector<linear_algebra::RankCase> result;
        linear(std::move(matrix), 0, 0, {}, std::move(conditions), &result);
        return result;
    }

private:
    void solve_basis(std::vector<Expression> basis, bool lex) {
        std::vector<std::size_t> remaining;
        remaining.reserve(unknowns_.size());
        for (std::size_t i = 0; i < unknowns_.size(); ++i) remaining.push_back(i);
        nonlinear(std::move(basis), std::move(remaining), unknowns_, {}, lex);
    }
    void append(std::vector<Condition> &conditions, Condition condition) {
        for (const auto &old : conditions) {
            step();
            if (take(semantics::detail::condition_equal(old, condition, execution_, false))) {
                if (old.truth != condition.truth)
                    throw Failure{ErrorCode::InternalInvariant, "conflicting parameter branch"};
                return;
            }
        }
        storage(conditions.size() + 1);
        conditions.push_back(std::move(condition));
    }
    Expression normal(Expression value, std::vector<Condition> &conditions) {
        auto result = take(semantics::formal_simplify(value, context()));
        for (const auto &condition : result.conditions()) append(conditions, condition);
        return result.expression();
    }
    Verdict nonzero(Expression &value) {
        const auto verdict = parametric_detail::nonzero_test(value, execution_);
        if (verdict != Verdict::Undetermined) return verdict;
        auto identity = take(semantics::equivalent(value, zero_, context()));
        if (identity.verdict() == Verdict::Proven && identity.conditions().empty()) return Verdict::Disproven;
        return Verdict::Undetermined;
    }
    bool linear_matrix(Matrix &matrix) {
        const auto width = unknowns_.size() + 1;
        if (!width || equations_.size() > std::numeric_limits<std::size_t>::max() / width)
            throw Failure{ErrorCode::ResourceLimit, "parametric matrix size overflow"};
        storage(equations_.size() * width);
        matrix.reserve(equations_.size());
        for (const auto &equation : cleared_) {
            std::vector<Expression> row;
            row.reserve(width);
            auto constant = equation;
            for (const auto &variable : unknowns_) {
                auto coefficients = take(algebra::coefficients(constant, variable,
                    algebra::CoefficientDomain::Symbolic, context()));
                if (!coefficients || coefficients->coefficients.size() > 2) return false;
                auto &c = coefficients->coefficients;
                auto coefficient = c.size() == 2 ? c[1] : zero_;
                if (depends(coefficient, unknowns_)) return false;
                constraints_.insert(constraints_.end(), coefficients->conditions.begin(), coefficients->conditions.end());
                row.push_back(std::move(coefficient));
                constant = c.empty() ? zero_ : c[0];
            }
            row.push_back(take(negate(constant, context())));
            matrix.push_back(std::move(row));
        }
        return true;
    }
    void emit(std::vector<Condition> conditions, std::optional<std::vector<Expression>> point) {
        step();
        detail::AssumptionScope scope(context(), conditions);
        if (point && !constraints_.empty()) {
            std::vector<Rule> replacements;
            replacements.reserve(unknowns_.size());
            for (std::size_t i = 0; i < unknowns_.size(); ++i)
                replacements.push_back(take(rule(unknowns_[i], (*point)[i], context())));
            for (const auto &constraint : constraints_) try {
                auto bound = take(semantics::substitute(constraint, replacements, context()));
                if (!bound.scope) {
                    const auto defined = take(semantics::query(bound.subject, Property::Defined, context()));
                    if (defined.conditions().empty() && defined.verdict() == Verdict::Disproven) {
                        point.reset(); break;
                    }
                    if (!defined.conditions().empty() || defined.verdict() == Verdict::Undetermined)
                        append(conditions, {bound.subject, Property::Defined});
                }
                const auto proof = take(semantics::query(bound, context()));
                if (!proof.conditions().empty() || proof.verdict() == Verdict::Undetermined)
                    append(conditions, std::move(bound));
                else if (proof.verdict() != Verdict::Proven) { point.reset(); break; }
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                point.reset();
                break;
            }
        }
        if (!point && component_domain_) return;
        if (!point && !exclusions_.empty()) {
            // One sufficient exclusion per candidate certifies their intersection.
            // All positive cases still contribute to the union.
            if (!exclusions_.back()) exclusions_.back() = std::move(conditions);
            return;
        }
        for (auto &item : result_.cases) {
            if (item.conditions.size() != conditions.size()) continue;
            bool same = true;
            for (std::size_t i = 0; i < conditions.size(); ++i) {
                const auto &a = item.conditions[i], &b = conditions[i];
                if (!take(semantics::detail::condition_equal(a, b, execution_))) { same = false; break; }
            }
            if (!same) continue;
            if (point) {
                for (const auto &old : item.values) {
                    bool duplicate = true;
                    for (std::size_t i = 0; i < old.size(); ++i)
                        if (!equal(old[i], (*point)[i])) { duplicate = false; break; }
                    if (duplicate) return;
                }
                measure(*point);
                storage(item.values.size() + 1);
                item.values.push_back(std::move(*point));
            }
            return;
        }
        for (const auto &condition : conditions)
            take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
        storage(result_.cases.size() + 1);
        ParametricCase item{std::move(conditions), {}};
        if (point) { measure(*point); item.values.push_back(std::move(*point)); }
        result_.cases.push_back(std::move(item));
    }
    void measure(const Expression &value) {
        take(detail::measure(value, execution_));
        const auto count = detail::ExpressionAccess::get(value)->occurrences;
        if (output_nodes_ > std::numeric_limits<std::size_t>::max() - count)
            throw Failure{ErrorCode::ResourceLimit, "parametric result size overflow"};
        output_nodes_ += count;
        take(execution_.nodes(output_nodes_));
    }
    void measure(const std::vector<Expression> &point) { for (const auto &value : point) measure(value); }

    void linear(Matrix matrix, std::size_t row, std::size_t column,
                std::vector<std::size_t> pivots, std::vector<Condition> conditions,
                std::vector<linear_algebra::RankCase> *ranks = nullptr) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        detail::AssumptionScope scope(context(), conditions);
        const auto n = ranks ? matrix.front().size() : unknowns_.size();
        if (row == matrix.size() || column == n) {
            if (ranks) {
                for (const auto &condition : conditions)
                    take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
                storage(ranks->size() + 1);
                ranks->push_back({row, std::move(conditions)});
                return;
            }
            for (std::size_t r = row; r < matrix.size(); ++r) {
                auto residual = normal(matrix[r][n], conditions);
                const auto verdict = nonzero(residual);
                if (verdict == Verdict::Proven) { emit(std::move(conditions), {}); return; }
                if (verdict == Verdict::Undetermined) {
                    auto impossible = conditions;
                    append(impossible, {residual, Property::Nonzero});
                    emit(std::move(impossible), {});
                    append(conditions, {residual, Property::Nonzero, false});
                }
            }
            auto point = unknowns_;
            for (std::size_t r = pivots.size(); r-- > 0;) {
                const auto pivot = pivots[r];
                auto value = matrix[r][n];
                for (std::size_t c = pivot + 1; c < n; ++c)
                    value = normal(take(subtract(value, take(multiply(matrix[r][c], point[c], context())), context())), conditions);
                point[pivot] = normal(take(divide(value, matrix[r][pivot], context())), conditions);
            }
            emit(std::move(conditions), std::move(point));
            return;
        }
        std::size_t selected = matrix.size();
        std::optional<std::size_t> uncertain;
        auto pivot = zero_;
        for (std::size_t r = row; r < matrix.size(); ++r) {
            matrix[r][column] = normal(matrix[r][column], conditions);
            auto subject = matrix[r][column];
            const auto verdict = nonzero(subject);
            if (verdict == Verdict::Proven) { selected = r; break; }
            if (verdict == Verdict::Undetermined && !uncertain) {
                uncertain = r;
                pivot = std::move(subject);
            }
            if (verdict == Verdict::Disproven) matrix[r][column] = zero_;
        }
        if (selected == matrix.size()) {
            if (!uncertain) {
                linear(std::move(matrix), row, column + 1, std::move(pivots), std::move(conditions), ranks);
                return;
            }
            selected = *uncertain;
            auto zero_matrix = matrix;
            auto zero_conditions = conditions;
            zero_matrix[selected][column] = zero_;
            append(zero_conditions, {pivot, Property::Nonzero, false});
            linear(std::move(zero_matrix), row, column, pivots, std::move(zero_conditions), ranks);
            append(conditions, {pivot, Property::Nonzero});
        }
        if (selected != row) std::swap(matrix[selected], matrix[row]);
        for (std::size_t r = row + 1; r < matrix.size(); ++r) {
            auto subject = matrix[r][column];
            if (nonzero(subject) == Verdict::Disproven) { matrix[r][column] = zero_; continue; }
            auto factor = normal(take(divide(matrix[r][column], matrix[row][column], context())), conditions);
            for (std::size_t c = column + 1; c < matrix[r].size(); ++c)
                matrix[r][c] = normal(take(subtract(matrix[r][c],
                    take(multiply(factor, matrix[row][c], context())), context())), conditions);
            matrix[r][column] = zero_;
        }
        if (!ranks) pivots.push_back(column);
        linear(std::move(matrix), row + 1, column + 1, std::move(pivots), std::move(conditions), ranks);
    }

    void root_branches(const std::vector<Expression> &roots, const std::vector<Expression> &equations,
                       const std::vector<std::size_t> &remaining, const std::vector<Expression> &point,
                       const std::vector<Condition> &conditions, std::size_t target, std::size_t position) {
        if (component_domain_) {
            for (const auto &root : roots)
                root_branch(root, equations, remaining, point, conditions, target, position);
            return;
        }
        std::vector<Condition> excluded;
        bool all_excluded = true;
        for (const auto &root : roots) {
            if (roots.size() > 1) exclusions_.emplace_back();
            root_branch(root, equations, remaining, point, conditions, target, position);
            if (roots.size() == 1) return;
            auto failure = std::move(exclusions_.back());
            exclusions_.pop_back();
            if (!failure) all_excluded = false;
            if (!all_excluded) continue;
            for (auto &condition : *failure) {
                for (const auto &old : excluded) {
                    if (old.truth != condition.truth &&
                        take(semantics::detail::condition_equal(old, condition, execution_, false))) {
                        all_excluded = false;
                        break;
                    }
                }
                if (!all_excluded) break;
                append(excluded, std::move(condition));
            }
        }
        if (roots.empty()) emit(conditions, {});
        else if (all_excluded) emit(std::move(excluded), {});
    }
    void root_branch(const Expression &root, const std::vector<Expression> &equations,
                     const std::vector<std::size_t> &remaining, const std::vector<Expression> &point,
                     std::vector<Condition> conditions, std::size_t target, std::size_t position) {
        step();
        const auto axis = remaining[position];
        detail::AssumptionScope scope(context(), conditions);
        auto replacement = take(rule(unknowns_[axis], root, context()));
        auto reduced = equations;
        // The selected equation is certified by the root construction.
        reduced[target] = zero_;
        for (std::size_t i = 0; i < reduced.size(); ++i)
            if (i != target) reduced[i] = take(substitute(reduced[i], replacement, context()));
        auto solved = point;
        if (component_domain_ == RootDomain::Real)
            for (std::size_t i = 0; i < solved.size(); ++i)
                if (!same_structure(solved[i], unknowns_[i]) && take(detail::occurs_free(solved[i], unknowns_[axis], execution_)))
                    solved[i] = normal(take(substitute(solved[i], replacement, context())), conditions);
        solved[axis] = root;
        auto next = remaining;
        next.erase(next.begin() + static_cast<std::ptrdiff_t>(position));
        nonlinear(std::move(reduced), std::move(next), std::move(solved), std::move(conditions));
    }

    bool split_factors(std::vector<Expression> &equations, const std::vector<Expression> &variables,
                       const std::vector<std::size_t> &remaining, const std::vector<Expression> &point,
                       const std::vector<Condition> &conditions) {
        const auto one = take(integer(1, context()));
        for (auto &equation : equations) {
            if (!depends(equation, variables)) continue;
            auto properties = take(algebra::multivariate_properties(equation, variables, context()));
            if (!properties || take(numeric_compare(properties->total_degree, one, context())) <= 0) continue;
            // A primitive polynomial linear in one variable is irreducible.
            // Avoid a Kronecker substitution even when other degrees are large.
            bool primitive_linear = false;
            for (std::size_t i = 0; i < variables.size(); ++i) {
                if (!take(numeric_equal(properties->degrees[i], one, context()))) continue;
                auto content = take(algebra::multivariate_content(equation, variables[i], variables, context()));
                primitive_linear = content && !depends(*content, variables);
                break;
            }
            if (primitive_linear) continue;
            std::vector<Expression> factors;
            std::vector<std::size_t> active;
            if (properties->homogeneous) {
                for (std::size_t i = 0; i < variables.size(); ++i)
                    if (!take(numeric_equal(properties->degrees[i], zero_, context()))) active.push_back(i);
            }
            if (active.size() == 2) {
                // Homogenize the exact roots on the chart x=1. The missing
                // direction x=0 is a factor precisely when the degree drops.
                const auto x = variables[active[0]], y = variables[active[1]];
                const auto chart = take(substitute(equation, take(rule(x, one, context())), context()));
                auto roots = take(polynomial(chart, y, *component_domain_, context()));
                if (!roots || !solve::conditions(*roots).empty()) throw Unsupported{};
                if (!take(numeric_equal(properties->degrees[active[1]], properties->total_degree, context())))
                    factors.push_back(x);
                if (const auto *finite = std::get_if<FinitePolynomialSolutions>(&*roots)) {
                    for (const auto &root : finite->roots) {
                        storage(factors.size() + 1);
                        factors.push_back(take(subtract(y, take(multiply(root.value, x, context())), context())));
                    }
                }
                if (factors.empty()) {
                    // Without a real projective root only the origin remains.
                    equation = x;
                    storage(equations.size() + 1);
                    equations.push_back(y);
                    nonlinear(std::move(equations), remaining, point, conditions);
                    return true;
                }
            } else {
                auto decomposition = take(algebra::factor_multivariate(equation, variables,
                    algebra::MonomialOrder::Lex, context()));
                if (!decomposition || decomposition->factors.empty()) continue;
                if (decomposition->factors.size() == 1 &&
                    take(numeric_equal(decomposition->factors.front().multiplicity, one, context())) &&
                    decomposition->completeness == algebra::FactorizationCompleteness::Complete) continue;
                for (auto &factor : decomposition->factors) factors.push_back(std::move(factor.expression));
                if (decomposition->completeness == algebra::FactorizationCompleteness::Incomplete)
                    factors.push_back(std::move(decomposition->remaining_cofactor));
            }
            for (auto &factor : factors) {
                equation = std::move(factor);
                // A new linear direction can collapse the other rows before factorization.
                if (active.size() == 2 && equations.size() > 1) {
                    auto reduced = take(algebra::groebner_basis(equations, variables,
                        algebra::MonomialOrder::Lex, context()));
                    if (reduced) {
                        nonlinear(reduced->polynomials(), remaining, point, conditions);
                        continue;
                    }
                }
                nonlinear(equations, remaining, point, conditions);
            }
            return true;
        }
        return false;
    }

    void project(std::vector<Expression> equations, const std::vector<Expression> &variables,
                 std::vector<std::size_t> remaining, std::vector<Expression> point,
                 std::vector<Condition> conditions) {
        // Keep one pivot and move the other coordinates in that equation
        // to the base. The degree-drop branches below cover exceptional fibres.
        std::optional<std::size_t> pivot, target;
        std::size_t degree = 0;
        for (std::size_t p = variables.size(); p-- > 0;) {
            for (std::size_t i = 0; i < equations.size(); ++i) {
                if (!take(detail::occurs_free(equations[i], variables[p], execution_))) continue;
                auto c = take(algebra::coefficients(equations[i], variables[p],
                    algebra::CoefficientDomain::Symbolic, context()));
                if (!c || c->coefficients.size() < 2) continue;
                // An affine row with a constant pivot is a graph, so substitute
                // it before choosing free coordinates or splitting factors.
                const auto &row = c->coefficients;
                if (component_domain_ == RootDomain::Real && row.size() == 2 &&
                    c->conditions.empty() && row[1].number_properties()) {
                    const auto real = take(semantics::query(row[0], Property::Real, context()));
                    if (real.conditions().empty() && real.verdict() == Verdict::Proven) {
                        auto root = take(divide(take(negate(row[0], context())), row[1], context()));
                        root_branch(root, equations, remaining, point, conditions, i, p);
                        return;
                    }
                }
                if (!pivot || c->coefficients.size() - 1 < degree) {
                    pivot = p;
                    target = i;
                    degree = c->coefficients.size() - 1;
                }
            }
            if (degree == 1 && component_domain_ != RootDomain::Real) break;
        }
        if (split_factors(equations, variables, remaining, point, conditions)) return;
        if (!pivot || degree > 2) throw Unsupported{};
        const auto count = remaining.size();
        for (std::size_t p = count; p-- > 0;)
            if (p != *pivot && take(detail::occurs_free(equations[*target], variables[p], execution_)))
                remaining.erase(remaining.begin() + static_cast<std::ptrdiff_t>(p));
        if (remaining.size() == count) throw Unsupported{};
        nonlinear(std::move(equations), std::move(remaining), std::move(point), std::move(conditions));
    }

    bool invert_row(const std::vector<Expression> &equations, const std::vector<std::size_t> &remaining,
                    const std::vector<Expression> &point, const std::vector<Condition> &conditions,
                    std::size_t target, std::size_t position) {
        auto roots = take(transcendental(equations[target], unknowns_[remaining[position]], context()));
        if (const auto *none = std::get_if<NoRealSolutions>(&roots)) return none->conditions.empty();
        const auto *families = std::get_if<RealSolutionFamilies>(&roots);
        if (!families) return false;
        for (const auto &family : families->values)
            if (!family.integer_parameters.empty()) return false;
        for (const auto &family : families->values) {
            auto guards = conditions;
            for (const auto &condition : family.conditions) append(guards, condition);
            root_branch(family.value, equations, remaining, point, std::move(guards), target, position);
        }
        return true;
    }

    void nonlinear(std::vector<Expression> equations, std::vector<std::size_t> remaining,
                   std::vector<Expression> point, std::vector<Condition> conditions, bool lex = false) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        detail::AssumptionScope scope(context(), conditions);
        std::vector<Expression> variables;
        variables.reserve(remaining.size());
        for (const auto axis : remaining) variables.push_back(unknowns_[axis]);
        for (auto &equation : equations) {
            equation = normal(std::move(equation), conditions);
            if (component_domain_ == RootDomain::Real && equation.kind() == ExpressionKind::Multiply)
                parametric_detail::nonzero_test(equation, execution_);
            if (depends(equation, variables)) continue;
            const auto verdict = nonzero(equation);
            if (verdict == Verdict::Proven) { emit(std::move(conditions), {}); return; }
            if (verdict == Verdict::Undetermined) {
                auto impossible = conditions;
                append(impossible, {equation, Property::Nonzero});
                emit(std::move(impossible), {});
                append(conditions, {equation, Property::Nonzero, false});
            }
            equation = zero_;
        }
        if (remaining.empty()) { emit(std::move(conditions), std::move(point)); return; }
        std::optional<std::size_t> target, position;
        std::optional<std::pair<std::size_t, std::size_t>> inverse;
        std::optional<algebra::PolynomialCoefficients> selected;
        for (std::size_t p = remaining.size(); p-- > 0;) {
            bool appears = false;
            for (std::size_t i = 0; i < equations.size(); ++i) {
                if (!take(detail::occurs_free(equations[i], variables[p], execution_))) continue;
                appears = true;
                auto other = variables;
                other.erase(other.begin() + static_cast<std::ptrdiff_t>(p));
                if (depends(equations[i], other)) continue;
                auto c = take(algebra::coefficients(equations[i], variables[p], algebra::CoefficientDomain::Symbolic, context()));
                if (!c) {
                    if (component_domain_ == RootDomain::Real) inverse = std::make_pair(i, p);
                    continue;
                }
                if (c->coefficients.size() < 2) {
                    for (const auto &condition : c->conditions) append(conditions, condition);
                    equations[i] = c->coefficients.empty() ? zero_ : c->coefficients.front();
                    nonlinear(std::move(equations), std::move(remaining), std::move(point), std::move(conditions));
                    return;
                }
                if (!selected || c->coefficients.size() < selected->coefficients.size() ||
                    (c->coefficients.size() == selected->coefficients.size() &&
                     depends(equations[*target], parameters_) && !depends(equations[i], parameters_))) {
                    target = i; position = p; selected = std::move(c);
                }
            }
            if (!appears) {
                remaining.erase(remaining.begin() + static_cast<std::ptrdiff_t>(p));
                nonlinear(std::move(equations), std::move(remaining), std::move(point), std::move(conditions));
                return;
            }
        }
        if (!selected) {
            if (inverse && invert_row(equations, remaining, point, conditions, inverse->first, inverse->second)) return;
            if (inverse && remaining.size() == 1) throw Unsupported{};
            // A lex basis of a zero-dimensional ideal has a univariate
            // eliminant. With no eliminant at the first step we need a base.
            if (lex && !component_domain_) component_domain_ = RootDomain::Complex;
            if (component_domain_) {
                project(std::move(equations), variables, std::move(remaining), std::move(point), std::move(conditions));
                return;
            }
            auto finite = take(polynomial_system(equations, variables, RootDomain::Complex, context()));
            if (!finite) throw Unsupported{};
            for (const auto &condition : finite->conditions) {
                const auto proof = take(semantics::query(condition, context()));
                if (proof.verdict() != Verdict::Proven || !proof.conditions().empty())
                    throw Unsupported{};
            }
            if (finite->values.empty() && finite->components.empty()) { emit(std::move(conditions), {}); return; }
            const auto lift = [&](const auto &rows, const std::vector<Condition> &guards) {
                for (const auto &row : rows) {
                    auto solved = point;
                    for (std::size_t i = 0; i < remaining.size(); ++i) solved[remaining[i]] = row[i];
                    emit(guards, std::move(solved));
                }
            };
            lift(finite->values, conditions);
            for (const auto &item : finite->components) {
                auto branch = conditions;
                for (const auto &condition : item.conditions) append(branch, condition);
                lift(item.values, branch);
            }
            return;
        }
        for (const auto &condition : selected->conditions) append(conditions, condition);
        auto &c = selected->coefficients;
        const auto variable = variables[*position];
        if (component_domain_ == RootDomain::Real && c.size() == 3) {
            auto cases = take(parametric_detail::real_quadratic(c, conditions, context()));
            if (cases) {
                for (auto &item : *cases) {
                    if (item.all) {
                        auto reduced = equations;
                        reduced[*target] = zero_;
                        nonlinear(std::move(reduced), remaining, point, std::move(item.conditions));
                    } else root_branches(item.roots, equations, remaining, point, item.conditions, *target, *position);
                }
                return;
            }
        }
        auto leading = c.back();
        const auto verdict = nonzero(leading);
        if (verdict != Verdict::Proven) {
            auto degenerate = equations;
            auto lower = c;
            lower.pop_back();
            auto rebuilt = take(algebra::polynomial(std::move(lower), variable, algebra::CoefficientDomain::Symbolic, context()));
            degenerate[*target] = std::move(rebuilt.expression);
            auto branch = conditions;
            if (verdict == Verdict::Undetermined) append(branch, {leading, Property::Nonzero, false});
            nonlinear(std::move(degenerate), remaining, point, std::move(branch));
            if (verdict == Verdict::Disproven) return;
            append(conditions, {leading, Property::Nonzero});
        }
        std::vector<Expression> roots;
        auto exact = take(polynomial(equations[*target], variable, component_domain_.value_or(RootDomain::Complex), context()));
        if (exact) {
            for (const auto &condition : solve::conditions(*exact)) append(conditions, condition);
            if (auto *finite = std::get_if<FinitePolynomialSolutions>(&*exact))
                for (auto &root : finite->roots) roots.push_back(std::move(root.value));
            else if (std::holds_alternative<AllPolynomialSolutions>(*exact)) throw Unsupported{};
        } else {
            if (c.size() > 4 || (c.size() == 4 && component_domain_ == RootDomain::Real)) throw Unsupported{};
            auto cases = take(parametric_detail::radical_roots(c, conditions, context()));
            for (const auto &item : cases) {
                if (component_domain_ != RootDomain::Real) {
                    root_branches(item.roots, equations, remaining, point, item.conditions, *target, *position);
                    continue;
                }
                detail::AssumptionScope branch(context(), item.conditions);
                for (const auto &root : item.roots) {
                    auto proof = take(semantics::query(root, Property::Real, context()));
                    if (proof.conditions().empty() && proof.verdict() == Verdict::Disproven) continue;
                    auto guards = item.conditions;
                    if (!proof.conditions().empty() || proof.verdict() == Verdict::Undetermined)
                        append(guards, {root, Property::Real});
                    root_branch(root, equations, remaining, point, std::move(guards), *target, *position);
                }
            }
            return;
        }
        root_branches(roots, equations, remaining, point, conditions, *target, *position);
    }

    detail::Execution execution_;
    const std::vector<Expression> &equations_, &unknowns_, &parameters_;
    Expression zero_;
    std::optional<RootDomain> component_domain_;
    std::vector<Expression> cleared_;
    std::vector<Condition> constraints_;
    std::vector<std::optional<std::vector<Condition>>> exclusions_;
    ParametricSystemSolutions result_;
    std::size_t output_nodes_ = 0;
};
}

Outcome<std::optional<ParametricSystemSolutions>> parametric_detail::components(
    const std::vector<Expression> &basis, const std::vector<Expression> &variables,
    RootDomain domain, std::vector<Condition> constraints, Context &context) {
    return algebra::polynomial_detail::recognized<ParametricSystemSolutions>([&] {
        return ParametricWork(basis, variables, {}, context).components(domain, std::move(constraints));
    });
}

Outcome<std::vector<linear_algebra::RankCase>> parametric_detail::pivot_ranks(
    Matrix matrix, std::vector<Condition> conditions, Context &context) {
    return detail::guarded([&]() -> Outcome<std::vector<linear_algebra::RankCase>> { try {
        return ParametricWork({}, {}, {}, context).ranks(std::move(matrix), std::move(conditions));
    } catch (const Failure &failure) { return failure; } });
}

Outcome<std::optional<ParametricSystemSolutions>> parametric_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &unknowns,
    const std::vector<Expression> &parameters, Context &context) {
    return algebra::polynomial_detail::recognized<ParametricSystemSolutions>([&] {
        ParametricWork work(equations, unknowns, parameters, context);
        return work.run();
    });
}

Outcome<std::optional<std::vector<std::vector<Expression>>>> select_parametric_cases(
    const ParametricSystemSolutions &solutions, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<std::vector<std::vector<Expression>>>> { try {
        detail::Execution execution(context);
        take(execution.check());
        take(execution.terms(solutions.cases.size()));
        std::vector<const ParametricCase *> applicable;
        for (const auto &item : solutions.cases) {
            bool unknown = false, excluded = false;
            for (const auto &condition : item.conditions) {
                take(execution.step());
                take(semantics::detail::measure_condition(condition, execution));
                if (!condition.scope && condition.property != Property::Defined) {
                    const auto defined = take(semantics::query(condition.subject, Property::Defined, context));
                    if (defined.verdict() == Verdict::Disproven && defined.conditions().empty()) {
                        excluded = true;
                        break;
                    }
                }
                auto proof = take(semantics::query(condition, context));
                if (!proof.conditions().empty() || proof.verdict() == Verdict::Undetermined) unknown = true;
                else if (proof.verdict() != Verdict::Proven) { excluded = true; break; }
            }
            if (excluded) continue;
            if (unknown) return std::optional<std::vector<std::vector<Expression>>>{};
            applicable.push_back(&item);
        }
        std::vector<std::vector<Expression>> values;
        std::optional<std::size_t> width;
        std::size_t nodes = 0;
        for (const auto *item : applicable) {
            for (const auto &point : item->values) {
                take(execution.step());
                if (width && *width != point.size())
                    return Failure{ErrorCode::InvalidArgument, "parametric case coordinate counts differ"};
                width = point.size();
                bool duplicate = false;
                for (const auto &old : values) {
                    bool same = true;
                    for (std::size_t i = 0; i < point.size(); ++i) {
                        if (take(detail::structural_equal(old[i], point[i], execution))) continue;
                        auto proof = take(semantics::equivalent(old[i], point[i], context));
                        if (proof.verdict() != Verdict::Proven) { same = false; break; }
                        for (const auto &condition : proof.conditions()) {
                            auto premise = take(semantics::query(condition, context));
                            if (premise.verdict() != Verdict::Proven ||
                                !premise.conditions().empty()) { same = false; break; }
                        }
                        if (!same) break;
                    }
                    if (same) { duplicate = true; break; }
                }
                if (duplicate) continue;
                for (const auto &coordinate : point) {
                    take(detail::measure(coordinate, execution));
                    const auto count = detail::ExpressionAccess::get(coordinate)->occurrences;
                    if (nodes > std::numeric_limits<std::size_t>::max() - count)
                        return Failure{ErrorCode::ResourceLimit, "parametric projection size overflow"};
                    nodes += count;
                    take(execution.nodes(nodes));
                }
                take(execution.terms(values.size() + 1));
                values.push_back(point);
            }
        }
        return std::optional<std::vector<std::vector<Expression>>>(std::move(values));
    } catch (const Failure &failure) { return failure; } });
}
} // namespace lmcas::solve
