#include <lmcas/polynomial_system.hpp>
#include <lmcas/complex_analysis.hpp>
#include <lmcas/ideals.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>

#include "parametric_roots.hpp"
#include "algebra/algebraic_internal.hpp"
#include "algebra/lex_row.hpp"
#include "algebra/polynomial_internal.hpp"
#include "semantics/internal.hpp"

#include <algorithm>
#include <unordered_map>

namespace lmcas::solve {
namespace {
using algebra::polynomial_detail::take;
using algebra::polynomial_detail::Unsupported;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;

template<class T>
T recognized(Outcome<std::optional<T>> result) {
    auto value = take(std::move(result));
    if (!value) throw Unsupported{};
    return std::move(*value);
}

class SystemWork {
public:
    SystemWork(const std::vector<Expression> &equations, const std::vector<Expression> &variables,
               RootDomain domain, Context &context)
        : execution_(context), equations_(equations), variables_(variables), domain_(domain),
          zero_(take(integer(0, context))) {}

    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    void storage(std::size_t size) {
        take(execution_.terms(size));
        take(execution_.nodes(size));
    }
    std::size_t sum(std::size_t a, std::size_t b) {
        step();
        if (a > std::numeric_limits<std::size_t>::max() - b)
            throw Failure{ErrorCode::ResourceLimit, "polynomial system storage overflow"};
        return a + b;
    }
    void measure(const Expression &value, std::size_t &nodes) {
        take(detail::measure(value, execution_));
        nodes = sum(nodes, detail::ExpressionAccess::get(value)->occurrences);
        take(execution_.nodes(nodes));
    }
    void validate() {
        if (equations_.empty() || variables_.empty())
            throw Failure{ErrorCode::InvalidArgument, "polynomial system requires equations and variables"};
        if (domain_ != RootDomain::Real && domain_ != RootDomain::Complex)
            throw Failure{ErrorCode::InvalidArgument, "invalid polynomial root domain"};
        storage(equations_.size());
        storage(variables_.size());
        std::size_t nodes = 0;
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            measure(variables_[i], nodes);
            if (variables_[i].kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "polynomial system variable must be a symbol"};
            for (std::size_t j = 0; j < i; ++j) {
                step();
                if (take(detail::structural_equal(variables_[i], variables_[j], execution_)))
                    throw Failure{ErrorCode::InvalidArgument, "duplicate polynomial system variable"};
            }
        }
        bool scalar = false;
        for (const auto &equation : equations_) {
            measure(equation, nodes);
            if (equation.shape() == Shape{}) scalar = true;
            else if (!equation.shape() || equation.shape()->kind != ShapeKind::Proposition)
                throw Failure{ErrorCode::InvalidArgument, "expected scalar equation or proposition"};
        }
        if (!scalar) throw Failure{ErrorCode::InvalidArgument, "polynomial system requires a scalar equation"};
    }
    PolynomialSystemSolutions scoped(std::size_t index = 0) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (index != variables_.size()) {
            detail::AssumptionScope scope(context(), variables_[index],
                domain_ == RootDomain::Real ? BindingDomain::Real : BindingDomain::Complex);
            return scoped(index + 1);
        }
        detail::AssumptionScope scope(context(), result_.conditions);
        return solve();
    }

private:
    bool depends(const Expression &value, std::size_t count) {
        for (std::size_t i = 0; i < count; ++i) {
            step();
            if (take(detail::occurs_free(value, variables_[i], execution_))) return true;
        }
        return false;
    }
    bool depends(const Condition &condition, std::size_t count) {
        for (std::size_t i = 0; i < count; ++i) {
            step();
            if (take(semantics::detail::condition_occurs_free(condition, variables_[i], execution_))) return true;
        }
        return false;
    }
    Verdict query(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    }
    bool retain(Condition condition, Conditions &conditions) {
        for (const auto &old : conditions) {
            step();
            if (take(semantics::detail::condition_equal(old, condition, execution_, false)))
                return old.truth == condition.truth;
        }
        storage(sum(conditions.size(), 1));
        conditions.push_back(std::move(condition));
        return true;
    }
    bool premise(Condition condition, Conditions &conditions) {
        step();
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined)
            return proof.verdict() == Verdict::Proven;
        if (depends(condition, variables_.size()) ||
            take(semantics::detail::condition_free_variables(condition, execution_)).empty())
            throw Unsupported{};
        return retain(std::move(condition), conditions);
    }
    bool premise(Condition condition) {
        return premise(std::move(condition), result_.conditions);
    }
    bool premises(const std::vector<Condition> &conditions) {
        for (const auto &condition : conditions) if (!premise(condition)) return false;
        return true;
    }
    Expression normal(Expression value) {
        auto simplified = take(semantics::formal_simplify(value, context()));
        if (!premises(simplified.conditions())) throw Unsupported{};
        return simplified.expression();
    }
    bool project() {
        cleared_.reserve(equations_.size());
        for (const auto &equation : equations_) {
            step();
            if (equation.shape()->kind == ShapeKind::Proposition) {
                if (domain_ == RootDomain::Real && equation.kind() == Kind::Membership &&
                    take(equation.child(1)).number_domain() == NumberDomain::Reals &&
                    !depends(equation, variables_.size())) {
                    if (!premise({take(equation.child(0)), Property::Real})) return false;
                    continue;
                }
                storage(sum(constraints_.size(), 1));
                constraints_.push_back({equation, Property::Truth});
                continue;
            }
            if (detail::ExpressionAccess::get(equation)->has_approximation) throw Unsupported{};
            auto projected = recognized(semantics::detail::rational_form(equation, context()));
            for (auto &condition : projected.conditions) {
                if (depends(condition, variables_.size())) {
                    storage(sum(constraints_.size(), 1));
                    constraints_.push_back(std::move(condition));
                } else if (!premise(std::move(condition))) return false;
            }
            cleared_.push_back(std::move(projected.numerator));
        }
        return true;
    }
    std::vector<Expression> rational_roots(PolynomialSolutions solutions) {
        if (!premises(conditions(solutions))) throw Unsupported{};
        if (std::holds_alternative<AllPolynomialSolutions>(solutions)) throw Unsupported{};
        std::vector<Expression> result;
        if (auto *finite = std::get_if<FinitePolynomialSolutions>(&solutions)) {
            storage(finite->roots.size());
            result.reserve(finite->roots.size());
            for (auto &root : finite->roots) {
                step();
                if (variables_.size() == 1 && cleared_.size() == 1)
                    result_.orders.push_back(root);
                result.push_back(std::move(root.value));
            }
        }
        return result;
    }
    std::vector<Expression> roots(const Expression &equation, const Expression &variable,
                                 algebra::PolynomialCoefficients coefficients, bool symbolic) {
        auto &c = coefficients.coefficients;
        if (!symbolic && coefficients.conditions.empty() &&
            std::all_of(c.begin(), c.end(), [](const Expression &value) { return value.number_properties(); })) {
            algebra::polynomial_detail::PolynomialWork work(variable, algebra::CoefficientDomain::Rational, context());
            auto values = work.roots(std::move(c), domain_);
            for (const auto &root : values) work.measure_output(root.value);
            return rational_roots(FinitePolynomialSolutions{std::move(values), work.conditions()});
        }
        if (symbolic || !detail::ExpressionAccess::get(equation)->has_algebraic) {
            auto exact = take(solve::polynomial(equation, variable, domain_, context()));
            if (exact) return rational_roots(std::move(*exact));
        }
        if (c.empty() || c.size() > 3) throw Unsupported{};
        if (!symbolic) {
            // The leading coefficient survived specialization at this root.
            const auto residue = [&](Expression value) {
                if (value.number_properties()) return value;
                return recognized(detail::selected_root_residue(value, execution_));
            };
            auto constant = take(divide(take(negate(c[0], context())), c.back(), context()));
            if (c.size() == 2) return {residue(std::move(constant))};
            const auto twice = take(add(c[2], c[2], context()));
            auto half = take(divide(take(negate(c[1], context())), twice, context()));
            auto square = take(add(take(multiply(half, half, context())), constant, context()));
            auto offset = recognized(detail::selected_root_square_root(square, execution_));
            if (offset.number_properties() && offset.number_properties()->zero)
                return {residue(std::move(half))};
            return {residue(take(subtract(half, offset, context()))),
                    residue(take(add(half, offset, context())))};
        }
        if (!premises(coefficients.conditions)) throw Unsupported{};
        if (!premise({c.back(), Property::Nonzero})) throw Unsupported{};
        if (c.size() == 1) return {};
        if (c.size() == 2) {
            auto root = normal(take(divide(take(negate(c[0], context())), c[1], context())));
            if (domain_ == RootDomain::Real && !premise({root, Property::Real})) return {};
            return {std::move(root)};
        }
        // Only the symbolic degree-one/two domain needs formulas here. Higher
        // exact-Q degrees and algebraic-coefficient branches use the root owner.
        if (domain_ == RootDomain::Real)
            for (const auto &coefficient : c)
                if (!premise({coefficient, Property::Real})) throw Unsupported{};
        const auto two = take(integer(2, context()));
        const auto four = take(integer(4, context()));
        auto discriminant = normal(take(subtract(take(multiply(c[1], c[1], context())),
            take(multiply(four, take(multiply(c[2], c[0], context())), context())), context())));
        const auto denominator = take(multiply(two, c[2], context()));
        const auto negative_linear = take(negate(c[1], context()));
        const auto repeated = take(semantics::equivalent(discriminant, zero_, context()));
        if (!premises(repeated.conditions())) throw Unsupported{};
        if (repeated.verdict() == Verdict::Proven)
            return {normal(take(divide(negative_linear, denominator, context())))};
        if (domain_ == RootDomain::Real && !premise({discriminant, Property::Nonnegative})) return {};
        // The result has set semantics. An undecided repeated-root specialization
        // is excluded explicitly rather than returning two coincident points.
        if (!premise({discriminant, Property::Nonzero})) throw Unsupported{};
        const auto radical = take(apply(Function::Sqrt, discriminant, context()));
        auto negative = normal(take(divide(take(subtract(negative_linear, radical, context())), denominator, context())));
        auto positive = normal(take(divide(take(add(negative_linear, radical, context())), denominator, context())));
        return {std::move(negative), std::move(positive)};
    }
    Expression bound(const Expression &value) {
        return replacements_.empty() ? value : take(substitute(value, replacements_, context()));
    }
    bool residual(const Expression &value, Conditions &guards) {
        if (!premise({value, Property::Defined}, guards)) return false;
        auto proof = take(semantics::equivalent(value, zero_, context()));
        for (const auto &condition : proof.conditions())
            if (!premise(condition, guards)) return false;
        if (proof.verdict() == Verdict::Undetermined) throw Unsupported{};
        return proof.verdict() == Verdict::Proven;
    }
    bool domains(std::size_t remaining, std::vector<Condition> *guards = nullptr) try {
        for (const auto &condition : constraints_) {
            if (!guards && condition.property == Property::Truth) continue;
            auto bound = take(semantics::substitute(condition, replacements_, context()));
            if (depends(bound, remaining)) continue;
            if (!bound.scope && query(bound.subject, Property::Defined) == Verdict::Disproven) return false;
            const auto proof = take(semantics::query(bound, context()));
            const auto verdict = take(semantics::resolve(proof, context()));
            if (verdict == Verdict::Disproven) return false;
            // Partial bindings can prune a branch, never constrain its siblings.
            if (guards && verdict == Verdict::Undetermined && !retain(std::move(bound), *guards)) return false;
        }
        return true;
    } catch (const Failure &failure) {
        if (failure.code == ErrorCode::Domain) return false;
        throw;
    }
    bool certify_generators(const std::vector<Expression> &equations, const algebra::GroebnerBasis &basis) {
        // Membership proves vanishing for every point satisfying all the Lex rows.
        for (const auto &equation : equations) {
            auto proof = take(algebra::ideal_membership(equation, basis, context()));
            if (!proof || proof->verdict() != Verdict::Proven) return false;
        }
        return true;
    }
    void append() {
        std::vector<Condition> guards;
        if (!domains(0, &guards)) return;
        if (!certified_ && basis_ && constraints_.empty() && point_.back().kind() == Kind::AlgebraicRoot)
            certified_ = certify_generators(equations_, *basis_);
        // domains() retains the original poles. Check the numerators without
        // assuming that the remaining predicates are jointly satisfiable.
        if (!certified_.value_or(false))
            for (const auto &equation : cleared_)
                if (!residual(bound(equation), guards)) return;
        if (!guards.empty()) {
            storage(sum(result_.components.size(), 1));
            result_.components.push_back({std::move(guards), {point_}});
            return;
        }
        storage(sum(result_.values.size(), 1));
        result_.values.push_back(point_);
        for (const auto &coordinate : point_) measure(coordinate, output_nodes_);
    }
    const std::vector<Expression> &coordinate_roots(std::size_t axis) {
        auto &cached = coordinate_roots_[axis];
        if (cached) return *cached;
        const auto &source = axis + 1 == variables_.size() ? *basis_ : *source_;
        auto eliminated = take(algebra::eliminate(source, {variables_[axis]}, context()));
        for (const auto &equation : eliminated.polynomials()) {
            step();
            auto solutions = take(solve::polynomial(equation, variables_[axis], domain_, context()));
            if (!solutions || std::holds_alternative<AllPolynomialSolutions>(*solutions)) continue;
            cached = rational_roots(std::move(*solutions));
            return *cached;
        }
        throw Unsupported{};
    }
    void branch(std::size_t remaining, const std::vector<Expression> &candidates) {
        const auto axis = remaining - 1;
        for (const auto &candidate : candidates) {
            step();
            point_[axis] = candidate;
            replacements_.push_back(take(rule(variables_[axis], candidate, context())));
            search(remaining - 1);
            replacements_.pop_back();
        }
    }
    bool emit(algebra::ideals_detail::Univariate r, bool distinct) {
        const auto count = variables_.size();
        constexpr auto field = algebra::CoefficientDomain::Rational;
        algebra::polynomial_detail::PolynomialWork work(variables_.back(), field, context());
        if (distinct) {
            // The denominator is a unit. Check pairwise differences on the
            // entire support, including proper factors of a reducible P.
            for (std::size_t i = 1; i < count; ++i)
                for (std::size_t j = 0; j < i; ++j) {
                    auto difference = work.combined(work.copy(r.numerators[i]), r.numerators[j], true);
                    if (work.gcd(std::move(difference), work.copy(r.polynomial), field).size() > 1) return false;
                }
        }
        for (const auto &root : work.roots(std::move(r.polynomial), domain_, !r.derivative.empty())) {
            if (r.derivative.empty() && r.parameter == count - 1) result_.orders.push_back(root);
            storage(sum(result_.values.size(), 1));
            auto &point = result_.values.emplace_back();
            point.reserve(count);
            auto denominator = r.derivative.empty() ? work.one() : work.output(r.derivative, root.value);
            for (std::size_t i = 0; i < count; ++i) {
                if (r.parameter == i) point.push_back(root.value);
                else {
                    auto value = work.output(r.numerators[i], root.value);
                    // coprime(P,P') proves the divisor nonzero on every
                    // sheet. Retain this root instead of isolating its image.
                    if (!r.derivative.empty()) {
                        if (denominator.number_properties()) value = take(divide(value, denominator, context()));
                        else value = take(detail::make_compound(Kind::Divide,
                            {std::move(value), denominator}, 0, 0, 0, execution_));
                    }
                    point.push_back(std::move(value));
                }
                measure(point.back(), output_nodes_);
            }
        }
        return true;
    }
    bool univariate_points(bool distinct, bool chart) {
        using namespace algebra::ideals_detail;
        if (domain_ != RootDomain::Complex || !constraints_.empty() || !result_.conditions.empty()) return false;
        const auto count = variables_.size();
        const auto rows = lex_rows(*source_, context());
        if (rows == LexRows::Coupled && !chart) {
            // Specializing at rational roots stays in Q even for mixed
            // rows. Defer separation until a genuine extension is needed.
            basis_ = take(algebra::fglm_convert(*source_, algebra::MonomialOrder::Lex, context()));
            coordinate_roots_.resize(count);
            search(count, true);
            return true;
        }
        if (rows != LexRows::Triangular)
            if (auto r = rational_univariate(*source_, cleared_, context())) return emit(std::move(*r), distinct);
        basis_ = take(algebra::fglm_convert(*source_, algebra::MonomialOrder::Lex, context()));
        if (basis_->polynomials().size() != count) return false;
        // In reduced Lex shape position the tails contain only powers of
        // the last coordinate. Use these rows without another shear.
        algebra::polynomial_detail::PolynomialWork work(variables_.back(),
            algebra::CoefficientDomain::Rational, context());
        Univariate shape;
        shape.parameter = count - 1;
        shape.numerators.resize(count);
        shape.numerators.back() = {zero_, work.one()};
        for (std::size_t i = count - 1; i-- > 0;) {
            auto row = lex_coefficients(*basis_, i, i, context());
            if (!row || row->size() != 2 || !row->back().number_properties()) return false;
            shape.numerators[i] = work.input(take(negate(row->front(), context())));
        }
        auto polynomial = lex_coefficients(*basis_, count - 1, count - 1, context());
        if (!polynomial || !certify_generators(equations_, *basis_)) return false;
        shape.polynomial = std::move(*polynomial);
        return emit(std::move(shape), distinct);
    }
    std::vector<Expression> split_eliminant(std::size_t row, std::vector<Expression> &polynomial) {
        const auto axis = variables_.size() - 1;
        auto next = algebra::ideals_detail::lex_coefficients(*basis_, row - 1, axis - 1, context());
        if (!next || next->back().number_properties()) return {};
        constexpr auto field = algebra::CoefficientDomain::Rational;
        algebra::polynomial_detail::PolynomialWork work(variables_.back(), field, context());
        // Split the support, not the local multiplicities: gcd(P,lc) and
        // P/gcd(P,lc) are disjoint only after removing repeated factors.
        polynomial = work.square_free(std::move(polynomial));
        auto common = work.gcd(work.input(next->back()), work.copy(polynomial), field);
        if (common.size() < 2 || common.size() == polynomial.size()) return {};
        auto divided = work.division(std::move(polynomial), common, false, field);
        if (!divided.remainder.empty())
            throw Failure{ErrorCode::InternalInvariant, "polynomial gcd did not divide its operand"};
        polynomial = std::move(divided.quotient);
        return common;
    }
    Verdict leading_coefficient(Expression &value) {
        if (!value.number_properties()) value = bound(value);
        if (const auto number = value.number_properties())
            return number->zero ? Verdict::Disproven : Verdict::Proven;
        // A nonzero residue modulo a reducible polynomial can still vanish
        // on this sheet. Test membership in the gcd at the selected root.
        if (auto zero = take(detail::selected_root_zero(value, execution_)))
            return *zero ? Verdict::Disproven : Verdict::Proven;
        value = normal(std::move(value));
        return query(value, Property::Nonzero);
    }
    void search(std::size_t remaining, bool coupled = false) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (remaining && !domains(remaining)) return;
        const auto &rows = basis_->polynomials();
        auto end = rows.size();
        if (remaining < variables_.size()) {
            // Check all rows closed by the last binding, including those
            // not used to generate candidates. Earlier bindings are certified.
            while (end && !depends(rows[end - 1], remaining)) {
                const auto &equation = rows[--end];
                if (!take(detail::occurs_free(equation, variables_[remaining], execution_))) continue;
                auto reduced = bound(equation);
                if (auto zero = take(detail::selected_root_zero(reduced, execution_))) {
                    if (!*zero) return;
                } else if (!residual(reduced, result_.conditions)) return;
            }
        }
        if (!remaining) { append(); return; }
        const auto axis = remaining - 1;
        // Reverse Lex row order visits the lowest powers of this axis first.
        // Every extension must solve the first surviving nonconstant row.
        while (end) {
            step();
            auto row = algebra::ideals_detail::lex_coefficients(*basis_, --end, axis, context());
            if (!row) break;
            if (row->size() == 2 && row->back().number_properties()) {
                auto value = bound(normal(take(divide(take(negate(row->front(), context())),
                    row->back(), context()))));
                if (domain_ == RootDomain::Real && !premise({value, Property::Real})) return;
                branch(remaining, {value});
                return;
            }
            Verdict leading = Verdict::Undetermined;
            while (!row->empty()) {
                leading = leading_coefficient(row->back());
                if (leading != Verdict::Disproven) break;
                row->pop_back();
            }
            if (row->empty() || leading == Verdict::Undetermined) continue;
            if (row->size() == 1) return;
            for (std::size_t i = 0; i + 1 < row->size(); ++i) {
                auto &value = (*row)[i];
                if (value.number_properties()) continue;
                value = bound(value);
                if (value.number_properties()) continue;
                if (auto residue = take(detail::selected_root_residue(value, execution_)))
                    value = std::move(*residue);
                else value = normal(std::move(value));
            }
            std::vector<Expression> candidates, exceptional;
            try {
                if (remaining == variables_.size() && axis && end) {
                    auto factor = split_eliminant(end, *row);
                    if (!factor.empty())
                        exceptional = roots(rows[end], variables_[axis], {std::move(factor), {}}, false);
                }
                candidates = roots(bound(rows[end]), variables_[axis], {std::move(*row), {}}, false);
            } catch (const Unsupported &) { break; }
            if (coupled && exceptional.empty() && std::any_of(candidates.begin(), candidates.end(),
                    [](const Expression &x) { return !x.number_properties(); })) {
                if (auto r = algebra::ideals_detail::rational_univariate(*source_, cleared_, context())) {
                    emit(std::move(*r), false);
                    return;
                }
            }
            branch(remaining, candidates);
            branch(remaining, exceptional);
            return;
        }
        branch(remaining, coordinate_roots(axis));
    }
    bool distance_locus(const Expression &equation) {
        if (equation.kind() != Kind::Subtract && equation.kind() != Kind::Add) return false;
        const auto &z = variables_.front();
        const auto term = [&](Expression value) -> std::optional<std::pair<Expression, Expression>> {
            auto scale = take(integer(1, context()));
            while (value.kind() == Kind::Multiply || value.kind() == Kind::Negate) {
                step();
                if (value.kind() == Kind::Negate) {
                    scale = take(negate(scale, context()));
                    value = take(value.child(0));
                } else {
                    auto a = take(value.child(0)), b = take(value.child(1));
                    if (depends(a, 1)) std::swap(a, b);
                    if (depends(a, 1)) return {};
                    scale = take(multiply(scale, a, context()));
                    value = std::move(b);
                }
            }
            if (value.function() != Function::Abs || value.precision() || scale.precision()) return {};
            auto affine = take(algebra::coefficients(take(value.child(0)), z,
                algebra::CoefficientDomain::Symbolic, context()));
            if (!affine || !affine->conditions.empty() || affine->coefficients.size() != 2) return {};
            const auto &c = affine->coefficients;
            if (query(c[1], Property::Nonzero) != Verdict::Proven) return {};
            auto center = normal(take(divide(take(negate(c[0], context())), c[1], context())));
            scale = normal(take(multiply(scale, take(apply(Function::Abs, c[1], context())), context())));
            return std::make_pair(std::move(center), std::move(scale));
        };
        auto left = term(take(equation.child(0)));
        if (!left || query(left->second, Property::Nonzero) != Verdict::Proven) return false;
        auto right = term(take(equation.child(1)));
        if (!right) return false;
        auto ratio = take(divide(right->second, left->second, context()));
        if (equation.kind() == Kind::Add) ratio = take(negate(ratio, context()));
        if (query(ratio, Property::Nonnegative) != Verdict::Proven) return false;
        auto locus = take(analysis::distance_ratio_locus(left->first, right->first, ratio, z, context()));
        if (!premises(locus.conditions())) return false;
        storage(sum(constraints_.size(), 1));
        constraints_.push_back({locus.expression(), Property::Truth});
        return true;
    }
    void single_variable() {
        if (domain_ == RootDomain::Real) {
            for (const auto &equation : cleared_)
                for (const auto &name : take(free_variables(equation, context())))
                    if (!take(detail::structural_equal(name, variables_.front(), execution_))) {
                        components(cleared_);
                        return;
                    }
        }
        std::optional<Expression> target;
        std::optional<algebra::PolynomialCoefficients> selected;
        for (const auto &equation : cleared_) {
            auto converted = take(algebra::coefficients(equation, variables_[0],
                algebra::CoefficientDomain::Symbolic, context()));
            if (!converted) {
                if (domain_ == RootDomain::Real) {
                    components(cleared_);
                    return;
                }
                if (distance_locus(equation)) continue;
                throw Unsupported{};
            }
            auto &coefficients = *converted;
            if (coefficients.coefficients.empty()) {
                if (!premises(coefficients.conditions)) throw Unsupported{};
                continue;
            }
            if (!selected || coefficients.coefficients.size() < selected->coefficients.size()) {
                target = equation;
                selected = std::move(coefficients);
            }
        }
        if (!target) {
            // All coefficients vanish under the current hypotheses.
            components({});
            return;
        }
        auto candidates = roots(*target, variables_[0], std::move(*selected), true);
        for (const auto &candidate : candidates) {
            step();
            point_[0] = candidate;
            replacements_.push_back(take(rule(variables_[0], candidate, context())));
            append();
            replacements_.pop_back();
        }
    }
    void real_generators(const Expression &equation, std::vector<Expression> &generators) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        const auto kind = equation.kind();
        if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::NaryAdd) {
            bool positive = true, negative = true;
            for (std::size_t i = 0; i < equation.child_count() && (positive || negative); ++i) {
                auto term = take(equation.child(i));
                const bool sub = i && kind == Kind::Subtract;
                positive &= query(term, sub ? Property::Nonpositive : Property::Nonnegative) == Verdict::Proven;
                negative &= query(term, sub ? Property::Nonnegative : Property::Nonpositive) == Verdict::Proven;
            }
            // A sum of like-signed real terms vanishes exactly at their common zeros.
            if (positive || negative) {
                for (std::size_t i = 0; i < equation.child_count(); ++i)
                    real_generators(take(equation.child(i)), generators);
                return;
            }
        }
        storage(sum(generators.size(), 1));
        generators.push_back(equation);
    }
    void components(const std::vector<Expression> &basis) {
        auto solutions = recognized(parametric_detail::components(
            basis, variables_, domain_, std::move(constraints_), context()));
        for (auto &item : solutions.cases) {
            if (item.values.empty()) continue;
            if (item.conditions.empty()) {
                const auto first = std::partition(item.values.begin(), item.values.end(), [&](const auto &row) {
                    for (std::size_t i = 0; i < variables_.size(); ++i)
                        if (take(detail::structural_equal(row[i], variables_[i], execution_))) return true;
                    return false;
                });
                for (auto point = first; point != item.values.end(); ++point) {
                    storage(sum(result_.values.size(), 1));
                    for (const auto &coordinate : *point) measure(coordinate, output_nodes_);
                    result_.values.push_back(std::move(*point));
                }
                item.values.erase(first, item.values.end());
            }
            if (!item.values.empty()) {
                storage(sum(result_.components.size(), 1));
                result_.components.push_back(std::move(item));
            }
        }
    }
    std::optional<algebra::QuotientDimension> build() {
        source_ = take(algebra::groebner_basis(cleared_, variables_,
            algebra::MonomialOrder::GradedReverseLex, context(), algebra::GroebnerAlgorithm::F5));
        if (!source_) return {};
        auto dimension = take(algebra::quotient_dimension(*source_, context()));
        // Interreduce before building multiplication tables. The component
        // solver uses the original rows to split positive-dimensional families.
        if (std::holds_alternative<algebra::FiniteQuotientDimension>(dimension))
            source_ = take(algebra::reduce_basis(*source_, context()));
        return dimension;
    }
    bool chart_points(bool distinct) {
        cleared_ = equations_;
        auto dimension = build();
        if (!dimension) return false;
        const auto *finite = std::get_if<algebra::FiniteQuotientDimension>(&*dimension);
        if (!finite) return false;
        if (finite->value.number_properties()->zero) return true;
        return univariate_points(distinct, true);
    }
    bool orbit(const std::vector<Expression> &differences, const std::vector<std::size_t> &sizes,
               std::vector<std::vector<Expression>> &points) {
        const auto k = sizes.size();
        std::vector<Expression> axes(variables_.begin(), variables_.begin() + k);
        std::vector<Rule> aliases;
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t j = 1; j < sizes[i]; ++j)
                aliases.push_back(take(rule(variables_[k + aliases.size()], axes[i], context())));
        std::vector<Expression> rows;
        for (std::size_t i = 0; i < k; ++i)
            rows.push_back(take(substitute(differences[i], aliases, context())));
        SystemWork block(rows, axes, domain_, context());
        if (!block.chart_points(true)) return false;
        if (block.result_.values.empty()) return true;
        auto left = sizes;
        std::vector<std::size_t> indices(variables_.size());
        const auto lift = [&](const auto &self, std::size_t pos) -> void {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            if (pos == indices.size()) {
                for (const auto &root : block.result_.values) {
                    storage(sum(points.size(), 1));
                    auto &point = points.emplace_back();
                    point.reserve(indices.size());
                    for (auto index : indices) {
                        measure(root[index], output_nodes_);
                        point.push_back(root[index]);
                    }
                }
                return;
            }
            for (std::size_t i = 0; i < k; ++i) {
                step();
                if (!left[i]) continue;
                // Equal-sized blocks can be relabelled. Order their first
                // occurrences since the small system already includes all labels.
                if (i && sizes[i] == sizes[i - 1] && left[i - 1] == sizes[i - 1]) continue;
                indices[pos] = i;
                --left[i];
                self(self, pos + 1);
                ++left[i];
            }
        };
        lift(lift, 0);
        return true;
    }
    bool scaled_points() {
        if (domain_ != RootDomain::Complex || !constraints_.empty() || !result_.conditions.empty()) return false;
        auto rows = algebra::ideals_detail::product_chart(cleared_, variables_, context());
        if (rows.empty()) return false;
        SystemWork chart(rows, variables_, domain_, context());
        if (!chart.chart_points(false)) return false;
        if (chart.result_.values.empty()) return true;

        // The product row forces s = x_0 != 0. Each certified chart point
        // (s^n, x_1/s, ..., x_{n-1}/s) lifts to one orbit of n distinct scales.
        const auto n = variables_.size();
        algebra::polynomial_detail::PolynomialWork work(variables_.front(),
            algebra::CoefficientDomain::Rational, context());
        auto unity = work.blank(sum(n, 1));
        unity.front() = take(integer(-1, context()));
        unity.back() = work.one();
        const auto sheets = work.roots(std::move(unity), domain_);
        const auto exponent = take(divide(work.one(), take(numbers::from_unsigned(n, context())), context()));
        for (const auto &row : chart.result_.values) {
            // The chart certificate includes the product equation, so this
            // power and all its lifts are defined on the whole support.
            auto scale = take(detail::make_compound(Kind::Power, {row.front(), exponent}, 0, 0, 0, execution_));
            for (const auto &sheet : sheets) {
                storage(sum(result_.values.size(), 1));
                auto &point = result_.values.emplace_back();
                point.reserve(n);
                point.push_back(take(detail::make_compound(Kind::Multiply,
                    {scale, sheet.value}, 0, 0, 0, execution_)));
                for (std::size_t i = 1; i < n; ++i)
                    point.push_back(take(detail::make_compound(Kind::Multiply,
                        {point.front(), row[i]}, 0, 0, 0, execution_)));
                for (const auto &coordinate : point) measure(coordinate, output_nodes_);
            }
        }
        return true;
    }
    bool symmetric_points() {
        if (domain_ != RootDomain::Complex || !constraints_.empty() || !result_.conditions.empty()) return false;
        auto differences = algebra::ideals_detail::symmetric_differences(cleared_, variables_, context());
        if (differences.empty()) return false;
        // On k distinct coordinates the first k divided differences are
        // equivalent to the original rows by Newton interpolation. A nonzero
        // constant next difference excludes all larger partitions.
        std::vector<std::size_t> sizes;
        std::vector<std::vector<Expression>> points;
        const auto partitions = [&](const auto &self, std::size_t left) -> bool {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            if (!left) return orbit(differences, sizes, points);
            if (sizes.size() == differences.size()) return true;
            for (auto i = sizes.empty() ? left : std::min(left, sizes.back()); i; --i) {
                step();
                sizes.push_back(i);
                if (!self(self, left - i)) return false;
                sizes.pop_back();
            }
            return true;
        };
        if (!partitions(partitions, variables_.size())) {
            output_nodes_ = 0;
            return false;
        }
        result_.values = std::move(points);
        return true;
    }
    PolynomialSystemSolutions solve() {
        if (project()) {
            point_.assign(variables_.size(), zero_);
            replacements_.reserve(variables_.size());
            if (variables_.size() == 1) single_variable();
            else if (!symmetric_points() && !scaled_points()) {
                auto dimension = build();
                if (domain_ == RootDomain::Real && dimension && std::holds_alternative<algebra::InfiniteQuotientDimension>(*dimension)) {
                    std::vector<Expression> generators;
                    for (const auto &equation : cleared_) real_generators(equation, generators);
                    if (generators.size() != cleared_.size()) {
                        cleared_ = std::move(generators);
                        dimension = build();
                    }
                }
                if (!dimension) {
                    if (domain_ != RootDomain::Real) throw Unsupported{};
                    components(cleared_);
                } else if (std::holds_alternative<algebra::InfiniteQuotientDimension>(*dimension)) {
                    basis_ = take(algebra::eliminate(*source_, 0, context()));
                    components(basis_->polynomials());
                } else if (!take(numeric_equal(std::get<algebra::FiniteQuotientDimension>(*dimension).value, zero_, context()))) {
                    if (!univariate_points(false, false)) {
                        if (!basis_) basis_ = take(algebra::fglm_convert(*source_, algebra::MonomialOrder::Lex, context()));
                        coordinate_roots_.resize(variables_.size());
                        search(variables_.size());
                    }
                }
            }
        }
        for (const auto &condition : result_.conditions)
            take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
        for (const auto &item : result_.components) {
            for (const auto &condition : item.conditions)
                take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
            for (const auto &row : item.values)
                for (const auto &coordinate : row) measure(coordinate, output_nodes_);
        }
        return std::move(result_);
    }

    detail::Execution execution_;
    const std::vector<Expression> &equations_;
    const std::vector<Expression> &variables_;
    RootDomain domain_;
    Expression zero_;
    std::vector<Expression> cleared_;
    std::vector<Condition> constraints_;
    std::optional<algebra::GroebnerBasis> source_, basis_;
    std::optional<bool> certified_;
    std::vector<std::optional<std::vector<Expression>>> coordinate_roots_;
    std::vector<Expression> point_;
    std::vector<Rule> replacements_;
    PolynomialSystemSolutions result_;
    std::size_t output_nodes_ = 0;
};
} // namespace

Outcome<std::optional<PolynomialSystemSolutions>> polynomial_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    RootDomain domain, Context &context) {
    return algebra::polynomial_detail::recognized<PolynomialSystemSolutions>([&] {
        SystemWork work(equations, variables, domain, context);
        work.validate();
        return work.scoped();
    });
}

Outcome<SystemSolutions> system_solutions(const std::vector<Expression> &equations,
    const std::vector<Expression> &variables, NumberDomain domain,
    std::optional<std::vector<Expression>> parameters, bool piecewise, Conditions inherited, Context &context) {
    return detail::guarded([&]() -> Outcome<SystemSolutions> { try {
        detail::Execution execution(context);
        take(execution.terms(equations.size()));
        if (equations.empty() || variables.empty())
            return Failure{ErrorCode::InvalidArgument, "system requires equations and variables"};
        if ((parameters && domain != NumberDomain::Complexes) || (piecewise && !parameters) ||
            (domain != NumberDomain::Reals && domain != NumberDomain::Complexes && domain != NumberDomain::Integers))
            return Failure{ErrorCode::InvalidArgument, "invalid system domain"};
        const bool integers = domain == NumberDomain::Integers;
        const bool real = domain == NumberDomain::Reals;
        std::optional<PolynomialSystemSolutions> solved;
        if (integers) {
            solved = take(numbers::integer_system(equations, variables, inherited, context));
        } else {
            auto scalars = equations;
            for (auto &item : scalars) {
                if (item.relation_op() == RelationOp::Equal)
                    item = take(subtract(take(item.child(0)), take(item.child(1)), context));
            }
            if (parameters) {
                auto result = take(parametric_system(scalars, variables, *parameters, context));
                if (result) {
                    solved.emplace();
                    solved->components = std::move(result->cases);
                }
            } else {
                solved = take(polynomial_system(scalars, variables,
                    real ? RootDomain::Real : RootDomain::Complex, context));
            }
        }
        SystemSolutions result;
        auto constraints = take(solution_conditions(variables, real || integers, std::move(inherited), context));
        result.conditions = std::move(constraints.premises);
        if (parameters && context.assumptions()) {
            for (const auto &fact : semantics::detail::SemanticAccess::roots(*context.assumptions())) {
                const auto mentions = [&](const auto &variable) {
                    return take(semantics::detail::condition_occurs_free(fact, variable, execution));
                };
                if (std::any_of(parameters->begin(), parameters->end(), mentions) &&
                    std::none_of(variables.begin(), variables.end(), mentions))
                    take(append_conditions(result.conditions, {fact}, context));
            }
        }
        // Rebuild from the original operands, never from cleared numerators or
        // an elimination basis, so held systems retain holes and inequalities.
        const auto region = [&](std::vector<SystemFamily> families) {
            std::optional<Expression> predicate;
            for (auto term : equations) {
                if (term.shape() == Shape{})
                    term = take(relations::relation(RelationOp::Equal, std::move(term), take(integer(0, context)), context));
                if (predicate) term = take(relations::logical_and(std::move(*predicate), std::move(term), context));
                predicate = std::move(term);
            }
            auto local = take(predicate_restrictions(*predicate, constraints.restrictions, false, context));
            return take(system_region({variables, take(sets::number_domain(domain, context)), std::move(*predicate),
                parameters ? *parameters : std::vector<Expression>{}, std::move(families)}, std::move(local), context));
        };
        if (!solved) {
            result.cases.push_back({region({}), {}});
            return result;
        }
        take(append_conditions(result.conditions, std::move(solved->conditions), context));
        auto &cases = solved->components;
        if (!solved->values.empty()) cases.push_back({{}, std::move(solved->values)});
        if (!integers && !constraints.restrictions.empty())
            take(restrict_cases(cases, variables, constraints.restrictions, piecewise, context));
        if (parameters && !piecewise && context.assumptions()) {
            ParametricSystemSolutions branches{std::move(cases)};
            auto selected = take(select_parametric_cases(branches, context));
            if (selected) cases.push_back({{}, std::move(*selected)});
            else cases = std::move(branches.cases);
        }

        std::vector<SystemFamily> families;
        const auto project = [&]() -> SolutionSet {
            if (std::any_of(families.begin(), families.end(), [](const auto &f) { return !f.parameters.empty(); }))
                return region(std::move(families));
            std::unordered_multimap<std::uint64_t, const PolynomialRoot *> orders;
            for (const auto &root : solved->orders)
                orders.emplace(structural_hash(root.value), &root);
            std::vector<SolutionPoint> points;
            points.reserve(families.size());
            for (auto &family : families) {
                take(execution.step());
                std::size_t order = 0;
                if (!orders.empty()) {
                    const auto root = take(family.value.child(variables.size() - 1));
                    auto range = orders.equal_range(structural_hash(root));
                    for (auto it = range.first; it != range.second; ++it)
                        if (take(detail::structural_equal(root, it->second->value, execution))) {
                            order = it->second->multiplicity;
                            break;
                        }
                }
                points.push_back({std::move(family.value), order, std::move(family.conditions)});
            }
            auto set = take(point_set(std::move(points), context));
            return set ? std::move(*set) : region({});
        };
        for (auto &item : cases) {
            for (auto &row : item.values) {
                take(execution.terms(families.size() + 1));
                auto free = solved->parameters;
                if (!integers)
                    for (std::size_t i = 0; i < variables.size(); ++i)
                        if (take(detail::structural_equal(row[i], variables[i], execution))) free.push_back(variables[i]);
                families.push_back({take(vector(std::move(row), context)), std::move(free), item.conditions});
            }
            if (piecewise) {
                auto branch = take(solution_conditions(variables, real, item.conditions, context));
                result.cases.push_back({project(), std::move(item.conditions), std::move(branch.premises)});
                families.clear();
            }
        }
        if (!piecewise) result.cases.push_back({project(), {}});
        return result;
    } catch (const Failure &failure) { return failure; } });
}

Outcome<FiniteSystemResult> finite_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    bool polynomial_only, Conditions inherited, Context &context) {
    return detail::guarded([&]() -> Outcome<FiniteSystemResult> { try {
        auto [restrictions, premises] = take(solution_conditions(variables, false, std::move(inherited), context));
        auto polynomial = take(polynomial_system(equations, variables, RootDomain::Complex, context));
        if (polynomial) {
            if (!take(restrict_cases(polynomial->components, variables, restrictions, false, context)))
                return FiniteSystemResult{FiniteSystemIssue::ParametricComponents};
            take(append_conditions(premises, std::move(polynomial->conditions), context));
            FiniteSystemSolutions result{std::move(polynomial->components), std::move(premises)};
            if (restrictions.empty()) {
                if (!polynomial->values.empty()) result.cases.push_back({{}, std::move(polynomial->values)});
            } else {
                // Keep the root order even when only some rows need local guards.
                for (auto &row : polynomial->values) {
                    Conditions guards;
                    if (!take(constrain(variables, row, restrictions, guards, context))) continue;
                    if (!guards.empty() || result.cases.empty() || !result.cases.back().conditions.empty())
                        result.cases.push_back({std::move(guards), {}});
                    result.cases.back().values.push_back(std::move(row));
                }
            }
            return FiniteSystemResult{std::move(result)};
        }
        if (polynomial_only || !std::all_of(equations.begin(), equations.end(), [](const auto &item) {
                return item.shape() == Shape{};
            })) return FiniteSystemResult{FiniteSystemIssue::Unresolved};
        auto branches = take(parametric_system(equations, variables, {}, context));
        if (!branches) return FiniteSystemResult{FiniteSystemIssue::Unresolved};
        if (!take(restrict_cases(branches->cases, variables, restrictions, false, context)))
            return FiniteSystemResult{FiniteSystemIssue::FreeCoordinate};
        return FiniteSystemResult{FiniteSystemSolutions{std::move(branches->cases), std::move(premises)}};
    } catch (const Failure &failure) { return failure; } });
}

} // namespace lmcas::solve
