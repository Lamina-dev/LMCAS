#include <lmcas/transcendental.hpp>
#include <lmcas/transcendental_factor.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>

#include "parametric_roots.hpp"
#include "core/expression_internal.hpp"
#include "numeric/rounding_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

#include <algorithm>

namespace lmcas::solve {
namespace {
using Kind = ExpressionKind;
using Relation = InequalityRelation;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
struct Unresolved {};
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

class RealSolveWork {
public:
    RealSolveWork(Expression source, Expression variable, Context &context)
        : execution_(context), source_(std::move(source)), variable_(std::move(variable)),
          zero_(take(integer(0, context))), one_(take(integer(1, context))) {}

    RealSolutions run() {
        take(detail::measure(source_, execution_));
        take(detail::measure(variable_, execution_));
        if (variable_.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "solve variable must be a symbol"};
        detail::AssumptionScope scope(context(), variable_, BindingDomain::Real);
        const bool equality = source_.relation_op() == RelationOp::Equal;
        if (!equality && !(source_.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "solve requires a scalar or an equality"};
        if (property(source_, Property::Defined) == Verdict::Disproven) return NoRealSolutions{};
        RealSolutions result;
        try {
            exact_tree(source_);
            const auto equation = equality ?
                take(subtract(child(source_, 0), child(source_, 1), context())) : source_;
            result = solve(equation);
            finish(result, equation);
        } catch (const Unresolved &) { result = preimage(); }
        measure(result);
        return result;
    }

private:
    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    Expression child(const Expression &value, std::size_t i) { return take(value.child(i)); }
    bool same(const Expression &a, const Expression &b) {
        return take(detail::structural_equal(a, b, execution_));
    }
    bool depends(const Expression &value, const Expression &variable) {
        return take(detail::occurs_free(value, variable, execution_));
    }
    bool depends(const Expression &value) { return depends(value, variable_); }
    bool depends(const Condition &condition) {
        return take(semantics::detail::condition_occurs_free(condition, variable_, execution_));
    }
    Verdict property(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    }
    bool proven(const Expression &value, Property p) { return property(value, p) == Verdict::Proven; }
    bool on_domain(const Expression &value, Property p) {
        const std::vector<Condition> defined{{value, Property::Defined}};
        detail::AssumptionScope scope(context(), defined);
        return proven(value, p);
    }
    bool equal(const Expression &a, const Expression &b) {
        if (same(a, b)) return true;
        const auto proof = take(semantics::equivalent(a, b, context()));
        if (proof.verdict() != Verdict::Proven) return false;
        for (const auto &condition : proof.conditions())
            if (!holds(condition)) return false;
        return true;
    }
    bool holds(const Condition &condition) {
        const auto proof = take(semantics::query(condition, context()));
        return proof.verdict() == Verdict::Proven && proof.conditions().empty();
    }
    bool append(std::vector<Condition> &conditions, Condition condition) {
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined)
            return proof.verdict() == Verdict::Proven;
        for (const auto &prior : conditions) {
            step();
            if (take(semantics::detail::condition_equal(prior, condition, execution_, false)))
                return prior.truth == condition.truth;
        }
        take(execution_.terms(conditions.size() + 1));
        conditions.push_back(std::move(condition));
        return true;
    }
    Expression normal(Expression value) {
        auto result = take(semantics::simplify(value, context()));
        for (const auto &condition : result.conditions()) if (!holds(condition)) return value;
        return result.expression();
    }
    Expression arithmetic(Kind kind, const Expression &a, const Expression &b) {
        return normal(take(detail::binary(kind, a, b, execution_)));
    }
    Expression negative(const Expression &value) { return normal(take(negate(value, context()))); }
    Expression function(Function function, const Expression &value) {
        return normal(take(apply(function, value, context())));
    }
    Expression small(std::int64_t value) { return take(integer(value, context())); }
    void exact_tree(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.precision() || value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult)
            throw Unresolved{};
        for (std::size_t i = 0; i < value.child_count(); ++i) exact_tree(child(value, i));
    }
    RealSolutions preimage() {
        auto predicate = source_.relation_op() == RelationOp::Equal ? source_ :
            take(relations::relation(RelationOp::Equal, source_, zero_, context()));
        return RealPreimage{variable_, std::move(predicate)};
    }
    RealSolutions point(Expression value, std::vector<Condition> conditions = {}, std::size_t order = 1) {
        if (!append(conditions, {value, Property::Real})) return NoRealSolutions{};
        return RealSolutionFamilies{{{std::move(value), {}, std::move(conditions), order}}};
    }
    RealSolutions scale_orders(RealSolutions result, std::size_t factor) {
        if (factor == 1) return result;
        if (auto *families = std::get_if<RealSolutionFamilies>(&result)) {
            for (auto &root : families->values) {
                if (factor && root.multiplicity > std::numeric_limits<std::size_t>::max() / factor)
                    throw Failure{ErrorCode::NumericalRange, "root multiplicity overflow"};
                root.multiplicity *= factor;
            }
        }
        return result;
    }
    RealSolutions product(const Expression &a, const Expression &b) {
        auto left = guarded(solve(a), {{b, Property::Finite}});
        auto right = guarded(solve(b), {{a, Property::Finite}});
        auto *first = std::get_if<RealSolutionFamilies>(&left);
        auto *second = std::get_if<RealSolutionFamilies>(&right);
        if (first && second) {
            coalesce(*first);
            coalesce(*second);
            // Only independent factors add orders. Two inverse branches that
            // describe the same point are not two factors of the equation.
            for (auto &x : first->values) {
                if (!x.integer_parameters.empty()) continue;
                for (auto &y : second->values) {
                    step();
                    if (!y.integer_parameters.empty()) {
                        x.multiplicity = 0;
                        continue;
                    }
                    if (equal(x.value, y.value)) {
                        if (x.multiplicity > std::numeric_limits<std::size_t>::max() - y.multiplicity)
                            throw Failure{ErrorCode::NumericalRange, "root multiplicity overflow"};
                        const bool unconditional = x.conditions.empty() && y.conditions.empty();
                        x.multiplicity = y.multiplicity = unconditional && x.multiplicity && y.multiplicity ?
                            x.multiplicity + y.multiplicity : 0;
                    } else if (!proven(arithmetic(Kind::Subtract, x.value, y.value), Property::Nonzero)) {
                        x.multiplicity = y.multiplicity = 0;
                    }
                }
            }
        }
        return unite(std::move(left), std::move(right));
    }
    IntervalCase intervals(const std::vector<Inequality> &constraints) {
        auto result = take(inequalities(constraints, variable_, context()));
        if (!result) throw Unresolved{};
        return std::move(*result);
    }
    template<class T> static auto &premises(T &result) {
        if (auto *all = std::get_if<AllRealSolutions>(&result)) return all->conditions;
        if (auto *none = std::get_if<NoRealSolutions>(&result)) return none->conditions;
        return std::get<IntervalCase>(result).conditions;
    }
    RealSolutions unite(RealSolutions left, RealSolutions right) {
        if (const auto *none = std::get_if<NoRealSolutions>(&left))
            return guarded(std::move(right), none->conditions);
        if (const auto *none = std::get_if<NoRealSolutions>(&right))
            return guarded(std::move(left), none->conditions);
        if (std::holds_alternative<AllRealSolutions>(left)) return left;
        if (std::holds_alternative<AllRealSolutions>(right)) return right;
        if (std::holds_alternative<IntervalCase>(right)) std::swap(left, right);
        if (auto *a = std::get_if<IntervalCase>(&left)) {
            if (auto *b = std::get_if<IntervalCase>(&right)) {
                auto joined = take(sets::unite(a->intervals, b->intervals, context()));
                if (!joined) throw Unresolved{};
                a->intervals = std::move(*joined);
                return guarded(std::move(left), b->conditions);
            }
            if (auto *points = std::get_if<RealSolutionFamilies>(&right)) {
                for (const auto &entry : points->values) {
                    step();
                    if (!entry.integer_parameters.empty() || !entry.conditions.empty()) throw Unresolved{};
                    auto singleton = take(sets::interval(entry.value, entry.value, true, true, context()));
                    auto joined = take(sets::unite(a->intervals, std::move(singleton), context()));
                    if (!joined) throw Unresolved{};
                    a->intervals = std::move(*joined);
                }
                return left;
            }
        }
        auto *a = std::get_if<RealSolutionFamilies>(&left);
        auto *b = std::get_if<RealSolutionFamilies>(&right);
        if (!a || !b) throw Unresolved{};
        for (auto &entry : b->values) {
            step();
            take(execution_.terms(a->values.size() + 1));
            a->values.push_back(std::move(entry));
        }
        return left;
    }
    RealSolutions guarded(RealSolutions result, const std::vector<Condition> &conditions) {
        if (conditions.empty()) return result;
        auto *families = std::get_if<RealSolutionFamilies>(&result);
        if (!families) {
            std::vector<Inequality> constraints;
            auto &facts = premises(result);
            for (const auto &condition : conditions) {
                step();
                if (!depends(condition)) {
                    if (!append(facts, condition)) return NoRealSolutions{};
                    continue;
                }
                if (std::holds_alternative<NoRealSolutions>(result) || holds(condition)) continue;
                if (!condition.truth || condition.scope) throw Unresolved{};
                auto subject = condition.subject;
                Relation relation = Relation::GreaterEqual;
                switch (condition.property) {
                case Property::Nonzero:
                    subject = take(power(subject, small(2), context()));
                    relation = Relation::Greater;
                    break;
                case Property::Defined: case Property::Finite: case Property::Real:
                    // A held zero multiple retains all original rational poles.
                    subject = take(multiply(zero_, subject, context()));
                    break;
                case Property::Zero:
                    take(execution_.terms(constraints.size() + 1));
                    constraints.push_back({subject, Relation::LessEqual});
                    break;
                case Property::Nonnegative: break;
                case Property::Positive: relation = Relation::Greater; break;
                default: throw Unresolved{};
                }
                take(execution_.terms(constraints.size() + 1));
                constraints.push_back({std::move(subject), relation});
            }
            if (constraints.empty()) return result;
            auto restricted = intervals(constraints);
            if (auto *prior = std::get_if<IntervalCase>(&result)) {
                auto intersection = take(sets::intersect(prior->intervals, restricted.intervals, context()));
                if (!intersection) throw Unresolved{};
                restricted.intervals = std::move(*intersection);
            }
            for (const auto &fact : facts)
                if (!append(restricted.conditions, fact)) return NoRealSolutions{};
            return restricted;
        }
        for (auto it = families->values.begin(); it != families->values.end();) {
            bool valid = true;
            const auto replacement = take(rule(variable_, it->value, context()));
            for (const auto &condition : conditions) {
                auto bound = semantics::substitute(condition, replacement, context());
                if (!bound) {
                    if (bound.error().code != ErrorCode::Domain) throw bound.error();
                    valid = false;
                    break;
                }
                if (bound.value().property != Property::Defined &&
                    property(bound.value().subject, Property::Defined) == Verdict::Disproven) {
                    valid = false;
                    break;
                }
                // A family needs the original denominator in scope when checking
                // definedness, before its integer index has been instantiated.
                if (it->integer_parameters.empty() && (bound.value().property == Property::Nonzero ||
                    bound.value().property == Property::Zero || bound.value().property == Property::Positive))
                    bound.value().subject = normal(bound.value().subject);
                if (!append(it->conditions, std::move(bound).value())) { valid = false; break; }
            }
            if (valid) ++it; else it = families->values.erase(it);
        }
        if (families->values.empty()) return NoRealSolutions{};
        return result;
    }
    std::optional<algebra::PolynomialCoefficients> coefficients(const Expression &value,
                                                               const Expression &variable) {
        auto result = take(algebra::coefficients(value, variable, algebra::CoefficientDomain::Symbolic, context()));
        if (result) for (const auto &condition : result->conditions) if (!holds(condition)) return {};
        return result;
    }
    std::optional<std::array<Expression, 2>> affine(const Expression &value, const Expression &variable) {
        auto polynomial = coefficients(value, variable);
        if (!polynomial || polynomial->coefficients.size() > 2) return {};
        const auto &c = polynomial->coefficients;
        return std::array<Expression, 2>{c.empty() ? zero_ : c[0], c.size() < 2 ? zero_ : c[1]};
    }
    RealSolutions polynomial(const Expression &value) {
        auto exact = take(solve::polynomial(value, variable_, RootDomain::Real, context()));
        if (exact) {
            if (auto *all = std::get_if<AllPolynomialSolutions>(&*exact))
                return AllRealSolutions{std::move(all->conditions)};
            if (auto *none = std::get_if<NoPolynomialSolutions>(&*exact))
                return NoRealSolutions{std::move(none->conditions)};
            auto &finite = std::get<FinitePolynomialSolutions>(*exact);
            RealSolutionFamilies result;
            take(execution_.terms(finite.roots.size()));
            result.values.reserve(finite.roots.size());
            for (auto &root : finite.roots) {
                step();
                result.values.push_back({std::move(root.value), {}, finite.conditions, root.multiplicity});
            }
            return result;
        }
        auto converted = take(algebra::coefficients(value, variable_, algebra::CoefficientDomain::Symbolic, context()));
        if (!converted) throw Unresolved{};
        detail::AssumptionScope domain(context(), converted->conditions);
        return symbolic_polynomial(converted->coefficients, converted->conditions);
    }
    RealSolutions symbolic_polynomial(const std::vector<Expression> &c, std::vector<Condition> conditions) {
        if (c.empty()) return AllRealSolutions{std::move(conditions)};
        if (c.size() == 1) {
            const auto nonzero = property(c[0], Property::Nonzero);
            if (nonzero == Verdict::Proven) return NoRealSolutions{std::move(conditions)};
            if (nonzero == Verdict::Disproven) return AllRealSolutions{std::move(conditions)};
            throw Unresolved{};
        }
        if (c.size() == 2 && proven(c[1], Property::Nonzero))
            return point(arithmetic(Kind::Divide, negative(c[0]), c[1]), std::move(conditions));
        if (c.size() != 3) throw Unresolved{};
        auto cases = take(parametric_detail::real_quadratic(c, conditions, context()));
        if (!cases) throw Unresolved{};
        RealSolutionFamilies result;
        for (auto &item : *cases) {
            if (item.all) throw Unresolved{};
            for (auto &root : item.roots) {
                take(execution_.terms(result.values.size() + 1));
                result.values.push_back({std::move(root), {}, item.conditions, item.multiplicity});
            }
        }
        if (result.values.empty()) return NoRealSolutions{std::move(conditions)};
        return result;
    }
    RealSolutions trigonometric(Function fn, const Expression &inner, const Expression &target) {
        const auto polynomial = coefficients(inner, variable_);
        if (!polynomial || polynomial->coefficients.size() > 3) throw Unresolved{};
        const auto &c = polynomial->coefficients;
        for (const auto &coefficient : c) if (!proven(coefficient, Property::Real)) throw Unresolved{};
        if (c.size() < 2)
            return solve(arithmetic(Kind::Subtract, function(fn, c.empty() ? zero_ : c[0]), target));
        if (!proven(c.back(), Property::Nonzero)) throw Unresolved{};
        std::vector<Condition> conditions;
        if (!append(conditions, {target, Property::Real})) return NoRealSolutions{};
        if (fn != Function::Tan) {
            if (!append(conditions, {arithmetic(Kind::Add, target, one_), Property::Nonnegative}) ||
                !append(conditions, {arithmetic(Kind::Subtract, one_, target), Property::Nonnegative}))
                return NoRealSolutions{};
        }
        detail::AssumptionScope domain(context(), conditions);
        const auto parameter = take(detail::fresh_variable("k", {&source_, &variable_, &target}, execution_));
        detail::AssumptionScope integers(context(), parameter, BindingDomain::Integer);
        const auto pi = function(Function::Acos, negative(one_));
        const auto half_pi = arithmetic(Kind::Divide, pi, small(2));
        const auto k_pi = arithmetic(Kind::Multiply, parameter, pi);
        const auto period = arithmetic(Kind::Multiply, small(2), k_pi);
        std::vector<Expression> values;
        if (fn == Function::Tan) {
            const auto angle = function(Function::Atan, target);
            values.push_back(arithmetic(Kind::Add, angle, k_pi));
        } else if (equal(target, zero_)) {
            values.push_back(fn == Function::Sin ? k_pi : arithmetic(Kind::Add, half_pi, k_pi));
        } else if (equal(target, one_) || equal(target, negative(one_))) {
            const bool positive = equal(target, one_);
            const auto angle = fn == Function::Sin ? (positive ? half_pi : negative(half_pi)) :
                (positive ? zero_ : pi);
            values.push_back(arithmetic(Kind::Add, angle, period));
        } else {
            const auto angle = function(fn == Function::Sin ? Function::Asin : Function::Acos, target);
            values.push_back(arithmetic(Kind::Add, angle, period));
            values.push_back(arithmetic(Kind::Add, fn == Function::Sin ?
                arithmetic(Kind::Subtract, pi, angle) : negative(angle), period));
        }
        RealSolutionFamilies result;
        if (c.size() == 2) {
            take(execution_.terms(values.size()));
            for (const auto &value : values)
                result.values.push_back({arithmetic(Kind::Divide,
                    arithmetic(Kind::Subtract, value, c[0]), c[1]), {parameter}, conditions});
            return result;
        }
        const auto center = arithmetic(Kind::Divide, negative(c[1]), arithmetic(Kind::Multiply, small(2), c[2]));
        const auto square = arithmetic(Kind::Multiply, center, center);
        for (const auto &value : values) {
            const auto radicand = arithmetic(Kind::Add, square, arithmetic(Kind::Divide,
                arithmetic(Kind::Subtract, value, c[0]), c[2]));
            const auto &sign = same(radicand, k_pi) ? parameter : radicand;
            auto branch = conditions;
            if (!append(branch, {sign, Property::Nonnegative})) continue;
            const auto root = function(Function::Sqrt, radicand);
            take(execution_.terms(result.values.size() + 1));
            result.values.push_back({arithmetic(Kind::Add, center, root), {parameter}, std::move(branch)});
            // The vertex belongs only to the first branch.
            branch = conditions;
            if (!append(branch, {sign, Property::Positive})) continue;
            take(execution_.terms(result.values.size() + 1));
            result.values.push_back({arithmetic(Kind::Subtract, center, root), {parameter}, std::move(branch)});
        }
        if (result.values.empty()) return NoRealSolutions{};
        return result;
    }
    RealSolutions invert(const Expression &left, const Expression &right) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (same(left, variable_)) return point(right);
        if (!depends(left)) return solve(arithmetic(Kind::Subtract, left, right));
        if (left.kind() == Kind::Negate) return invert(child(left, 0), negative(right));
        if (left.kind() == Kind::Add || left.kind() == Kind::Subtract) {
            const auto a = child(left, 0), b = child(left, 1);
            if (!depends(b)) return invert(a, arithmetic(left.kind() == Kind::Add ? Kind::Subtract : Kind::Add, right, b));
            if (!depends(a)) return invert(b, left.kind() == Kind::Add ?
                arithmetic(Kind::Subtract, right, a) : arithmetic(Kind::Subtract, a, right));
            if (left.kind() == Kind::Add && same(right, zero_)) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto exponential = child(left, i), other = child(left, 1 - i);
                    if (exponential.function() == Function::Exp && equal(child(exponential, 0), other) &&
                        proven(other, Property::Real))
                        return invert(other, negative(function(Function::LambertW, one_)));
                }
            }
        }
        if (left.kind() == Kind::Multiply) {
            auto a = child(left, 0), b = child(left, 1);
            if (depends(a)) std::swap(a, b);
            if (!depends(a) && proven(a, Property::Finite) && proven(a, Property::Nonzero))
                return invert(b, arithmetic(Kind::Divide, right, a));
            if (auto result = lambert(left, right)) return std::move(*result);
        }
        if (left.kind() == Kind::Divide && !depends(child(left, 1)) &&
            proven(child(left, 1), Property::Finite) && proven(child(left, 1), Property::Nonzero))
            return invert(child(left, 0), arithmetic(Kind::Multiply, right, child(left, 1)));
        if (left.kind() == Kind::Power && proven(child(left, 1), Property::Divergent)) {
            if (equal(right, one_)) return scale_orders(invert(child(left, 0), one_), 0);
            if (proven(right, Property::Finite) && proven(right, Property::Nonzero) &&
                proven(arithmetic(Kind::Subtract, right, one_), Property::Nonzero)) return NoRealSolutions{};
            throw Unresolved{};
        }
        if (left.kind() == Kind::Power && !depends(child(left, 0)) && proven(child(left, 0), Property::Real) &&
            proven(child(left, 0), Property::Positive) &&
            proven(arithmetic(Kind::Subtract, child(left, 0), one_), Property::Nonzero) &&
            proven(child(left, 1), Property::Real)) {
            std::vector<Condition> conditions;
            if (!append(conditions, {right, Property::Positive})) return NoRealSolutions{};
            auto result = [&] {
                detail::AssumptionScope scope(context(), conditions);
                return invert(child(left, 1), arithmetic(Kind::Divide,
                    function(Function::Ln, right), function(Function::Ln, child(left, 0))));
            }();
            return guarded(std::move(result), conditions);
        }
        if ((left.function() == Function::Log || left.function() == Function::Log10) &&
            proven(right, Property::Real)) {
            const auto base = left.function() == Function::Log ? child(left, 1) : small(10);
            if (!depends(base) && proven(base, Property::Positive) &&
                proven(arithmetic(Kind::Subtract, base, one_), Property::Nonzero))
                return invert(child(left, 0), arithmetic(Kind::Power, base, right));
        }
        if (left.child_count() == 1 && left.function()) {
            const auto fn = *left.function();
            const auto inner = child(left, 0);
            if (fn == Function::Abs || fn == Function::Sqrt)
                return radical(fn, inner, right);
            if (fn == Function::Sin || fn == Function::Cos || fn == Function::Tan)
                return trigonometric(fn, inner, right);
            if (fn == Function::Exp && proven(inner, Property::Real)) {
                std::vector<Condition> conditions;
                if (!append(conditions, {right, Property::Positive})) return NoRealSolutions{};
                auto result = [&] {
                    detail::AssumptionScope scope(context(), conditions);
                    return invert(inner, function(Function::Ln, right));
                }();
                return guarded(std::move(result), conditions);
            }
            if (fn == Function::Ln && proven(right, Property::Real))
                return invert(inner, function(Function::Exp, right));
        }
        return polynomial(arithmetic(Kind::Subtract, left, right));
    }
    RealSolutions radical(Function fn, const Expression &inner, const Expression &target) {
        if (fn == Function::Abs && !on_domain(inner, Property::Real)) throw Unresolved{};
        std::vector<Condition> conditions;
        if (!append(conditions, {target, Property::Finite})) return NoRealSolutions{};
        if (fn == Function::Abs || on_domain(target, Property::Real)) {
            if (!append(conditions, {target, Property::Nonnegative})) return NoRealSolutions{};
        } else {
            // Principal square roots can also be non-real.
            const auto principal = function(Function::Sqrt, arithmetic(Kind::Power, target, small(2)));
            if (!append(conditions, {arithmetic(Kind::Subtract, principal, target), Property::Zero}))
                return NoRealSolutions{};
        }
        const auto rhs = fn == Function::Sqrt ? arithmetic(Kind::Power, target, small(2)) : target;
        auto result = solve(arithmetic(Kind::Subtract, inner, rhs));
        if (fn == Function::Abs && !equal(target, zero_))
            result = unite(std::move(result), solve(arithmetic(Kind::Add, inner, target)));
        // Squaring a radical equation or splitting an absolute value preserves
        // local order only off the branch point.
        if (auto *families = std::get_if<RealSolutionFamilies>(&result)) {
            for (auto &entry : families->values) {
                if (!entry.multiplicity) continue;
                const auto at = take(substitute(target, take(rule(variable_, entry.value, context())), context()));
                if (!proven(at, Property::Nonzero)) entry.multiplicity = 0;
            }
        }
        return guarded(std::move(result), conditions);
    }
    std::optional<RealSolutions> isolate(const Expression &value, const Expression &target) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.function() == Function::Sqrt || value.function() == Function::Abs)
            return radical(*value.function(), child(value, 0), target);
        if (value.kind() == Kind::Negate) return isolate(child(value, 0), negative(target));
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
            const auto a = child(value, 0), b = child(value, 1);
            if (depends(a)) {
                auto result = isolate(a, arithmetic(value.kind() == Kind::Add ? Kind::Subtract : Kind::Add, target, b));
                if (result) return result;
            }
            if (depends(b)) return isolate(b, value.kind() == Kind::Add ?
                arithmetic(Kind::Subtract, target, a) : arithmetic(Kind::Subtract, a, target));
        }
        if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
            auto a = child(value, 0), b = child(value, 1);
            if (value.kind() == Kind::Divide && depends(b) && on_domain(b, Property::Finite)) {
                auto result = isolate(a, arithmetic(Kind::Multiply, target, b));
                if (result) return guarded(std::move(*result), {{b, Property::Nonzero}});
                return {};
            }
            if (value.kind() == Kind::Multiply && depends(b)) std::swap(a, b);
            if (!depends(b) && proven(b, Property::Finite) && proven(b, Property::Nonzero))
                return isolate(a, arithmetic(value.kind() == Kind::Multiply ? Kind::Divide : Kind::Multiply, target, b));
        }
        return {};
    }
    std::optional<RealSolutions> lambert(const Expression &product, Expression target) {
        for (std::size_t i = 0; i < 2; ++i) {
            const auto exponential = child(product, i);
            if (exponential.function() != Function::Exp) continue;
            auto inner = child(product, 1 - i);
            const auto exponent = child(exponential, 0);
            if (!proven(inner, Property::Real) || !proven(target, Property::Real)) continue;
            if (!equal(exponent, inner)) {
                // For u = ax+b and v = cx+d, put t = (c/a)u so v-t is constant.
                const auto u = affine(inner, variable_), v = affine(exponent, variable_);
                if (!u || !v || !proven(exponent, Property::Real) ||
                    !proven((*u)[1], Property::Nonzero) || !proven((*v)[1], Property::Nonzero)) continue;
                const auto scale = arithmetic(Kind::Divide, (*v)[1], (*u)[1]);
                const auto shift = arithmetic(Kind::Multiply, scale, (*u)[0]);
                const auto adjust = function(Function::Exp, arithmetic(Kind::Subtract, shift, (*v)[0]));
                target = arithmetic(Kind::Multiply, arithmetic(Kind::Multiply, scale, target), adjust);
                inner = arithmetic(Kind::Add, arithmetic(Kind::Multiply, (*v)[1], variable_), shift);
            }
            const auto principal = function(Function::LambertW, target);
            const auto minus_one = negative(one_);
            // The two real inverse branches meet at the unique critical point
            // of t*exp(t). Its second derivative there is nonzero.
            if (same(principal, minus_one))
                return scale_orders(invert(inner, minus_one), 2);
            const auto offset = arithmetic(Kind::Add, principal, one_);
            std::size_t order = proven(offset, Property::Positive) ? 1 : 0;
            std::vector<Condition> conditions;
            if (!order) {
                if (property(principal, Property::Real) == Verdict::Disproven) return RealSolutions{NoRealSolutions{}};
                const auto boundary = arithmetic(Kind::Add, target, function(Function::Exp, minus_one));
                if (equal(boundary, zero_)) return scale_orders(invert(inner, minus_one), 2);
                if (proven(boundary, Property::Positive)) order = 1;
                if (!append(conditions, {boundary, Property::Nonnegative})) return RealSolutions{NoRealSolutions{}};
            }
            RealSolutions result = NoRealSolutions{};
            {
                detail::AssumptionScope scope(context(), conditions);
                result = invert(inner, principal);
            }
            result = guarded(std::move(result), conditions);
            if (append(conditions, {target, Property::Nonnegative, false})) {
                auto second = [&] {
                    detail::AssumptionScope scope(context(), conditions);
                    return invert(inner, function(Function::LambertWMinusOne, target));
                }();
                result = unite(std::move(result), guarded(std::move(second), conditions));
            }
            return scale_orders(std::move(result), order);
        }
        return {};
    }
    RealSolutions quotient(const Expression &numerator, const Expression &denominator) {
        if (proven(denominator, Property::Divergent))
            return guarded(AllRealSolutions{}, {{numerator, Property::Real}});
        if (denominator.kind() == Kind::Power && proven(child(denominator, 1), Property::Divergent)) {
            const auto base = child(denominator, 0), exponent = child(denominator, 1);
            const bool positive = proven(exponent, Property::Positive);
            if (!positive && !proven(exponent, Property::Negative)) throw Unresolved{};
            const auto offset = arithmetic(Kind::Subtract, base, one_);
            // The divisor is infinite on one region and equals one at base = 1.
            std::vector<Inequality> region;
            if (positive) region.push_back({offset, Relation::Greater});
            else region = {{base, Relation::Greater}, {offset, Relation::Less}};
            auto infinite = intervals(region);
            auto unit = intervals({{offset, Relation::GreaterEqual}, {offset, Relation::LessEqual},
                                   {numerator, Relation::GreaterEqual}, {numerator, Relation::LessEqual}});
            return unite(guarded(std::move(infinite), {{numerator, Property::Real}}), std::move(unit));
        }
        if (!on_domain(denominator, Property::Finite)) throw Unresolved{};
        return guarded(solve(numerator), {{denominator, Property::Nonzero}});
    }
    std::optional<RealSolutions> power_zeros(const Expression &base, const Expression &exponent) {
        if (proven(exponent, Property::Zero)) return NoRealSolutions{};
        if (proven(exponent, Property::Divergent)) {
            const auto offset = arithmetic(Kind::Subtract, base, one_);
            if (proven(exponent, Property::Positive))
                return intervals({{base, Relation::GreaterEqual}, {offset, Relation::Less}});
            if (proven(exponent, Property::Negative)) return intervals({{offset, Relation::Greater}});
            throw Unresolved{};
        }
        if (!on_domain(exponent, Property::Finite)) throw Unresolved{};
        if (proven(exponent, Property::Positive)) {
            std::size_t order = 0;
            if (proven(exponent, Property::Integer)) {
                const auto integer = take(numbers::to_uint64(exponent, context()));
                if (integer && *integer <= std::numeric_limits<std::size_t>::max()) order = *integer;
            }
            return scale_orders(solve(base), order);
        }
        if (proven(base, Property::Divergent)) {
            if (proven(base, Property::Positive)) return intervals({{exponent, Relation::Less}});
            if (!proven(base, Property::Negative)) throw Unresolved{};
            const auto linear = affine(exponent, variable_);
            if (!linear || !proven((*linear)[0], Property::Real) || !proven((*linear)[1], Property::Real) ||
                !proven((*linear)[1], Property::Nonzero)) throw Unresolved{};
            const auto k = take(detail::fresh_variable("k", {&source_, &variable_}, execution_));
            const auto value = arithmetic(Kind::Divide, arithmetic(Kind::Subtract, k, (*linear)[0]), (*linear)[1]);
            return RealSolutionFamilies{{{value, {k}, {{k, Property::Negative}}}}};
        }
        if (!on_domain(base, Property::Finite)) return {};
        if (proven(base, Property::Nonzero)) return NoRealSolutions{};
        if (on_domain(exponent, Property::Real))
            return guarded(scale_orders(solve(base), 0), {{exponent, Property::Positive}});
        return {};
    }
    struct Term { Expression coefficient, atom; };

    bool collect(const Expression &value, const Expression &scale, std::vector<Term> &terms, Expression &constant) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        const auto kind = value.kind();
        if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::NaryAdd) {
            for (std::size_t i = 0; i < value.child_count(); ++i)
                if (!collect(child(value, i), i && kind == Kind::Subtract ? negative(scale) : scale,
                             terms, constant)) return false;
            return true;
        }
        if (kind == Kind::Negate) return collect(child(value, 0), negative(scale), terms, constant);
        if (!depends(value)) {
            constant = arithmetic(Kind::Add, constant, arithmetic(Kind::Multiply, scale, value));
            return true;
        }
        if (kind == Kind::NaryMultiply) {
            auto factor = scale;
            std::optional<Expression> other;
            for (std::size_t i = 0; i < value.child_count(); ++i) {
                auto item = child(value, i);
                if (const auto n = item.number_properties(); n && n->finite && !n->zero)
                    factor = arithmetic(Kind::Multiply, factor, item);
                else if (!other) other = std::move(item);
                else return false;
            }
            return other && collect(*other, factor, terms, constant);
        }
        if (kind == Kind::Multiply || kind == Kind::Divide) {
            auto factor = child(value, 1), other = child(value, 0);
            if (kind == Kind::Multiply && !factor.number_properties()) std::swap(factor, other);
            const auto n = factor.number_properties();
            if (!n || !n->finite || n->zero) return false;
            return collect(other, arithmetic(kind, scale, factor), terms, constant);
        }
        if (kind != Kind::Call && kind != Kind::Power) return false;
        take(execution_.terms(terms.size() + 1));
        terms.push_back({scale, value});
        return true;
    }

    std::optional<RealSolutions> paired(const Term &a, const Term &b) {
        const auto fn = a.atom.function(), other = b.atom.function();
        if (!fn || !other) return {};
        const bool sum = same(a.coefficient, b.coefficient);
        if (!sum && !same(a.coefficient, negative(b.coefficient))) return {};
        const auto u = child(a.atom, 0);
        auto v = child(b.atom, 0);
        if (*fn == Function::Tan && fn == other && proven(u, Property::Real) && proven(v, Property::Real)) {
            auto phase = arithmetic(sum ? Kind::Add : Kind::Subtract, u, v);
            return guarded(trigonometric(Function::Sin, phase, zero_), {
                {function(Function::Cos, u), Property::Nonzero}, {function(Function::Cos, v), Property::Nonzero}});
        }
        if ((*fn != Function::Sin && *fn != Function::Cos) ||
            (*other != Function::Sin && *other != Function::Cos)) return {};
        if (!proven(u, Property::Real) || !proven(v, Property::Real)) return {};
        if (fn != other) {
            const auto half_pi = arithmetic(Kind::Divide, function(Function::Acos, negative(one_)), small(2));
            v = arithmetic(Kind::Subtract, half_pi, v);
        }
        const auto half_sum = arithmetic(Kind::Divide, arithmetic(Kind::Add, u, v), small(2));
        const auto half_difference = arithmetic(Kind::Divide, arithmetic(Kind::Subtract, u, v), small(2));
        const auto first = sum ? *fn : *fn == Function::Sin ? Function::Cos : Function::Sin;
        const auto second = sum ? Function::Cos : Function::Sin;
        return unite(trigonometric(first, half_sum, zero_), trigonometric(second, half_difference, zero_));
    }

    RealSolutions steps(const Expression &value) {
        if (auto cells = take(floor_partition(value, variable_, context()))) {
            if (cells->size() == 1)
                return cells->front().value.number_properties()->zero ?
                    RealSolutions{AllRealSolutions{}} : RealSolutions{NoRealSolutions{}};
            const auto parameter = take(detail::fresh_variable("k", {&source_, &variable_}, execution_));
            const auto offset = arithmetic(Kind::Multiply, cells->back().upper, parameter);
            RealSolutionFamilies roots;
            for (const auto &cell : *cells) {
                if (!cell.value.number_properties()->zero) continue;
                if (!same(cell.lower, cell.upper)) throw Unresolved{};
                roots.values.push_back({arithmetic(Kind::Add, offset, cell.lower), {parameter}, {}, 0});
            }
            if (roots.values.empty()) return NoRealSolutions{};
            return roots;
        }
        auto region = intervals({{value, Relation::GreaterEqual}, {value, Relation::LessEqual}});
        RealSolutionFamilies roots;
        for (std::size_t i = 0; i < region.intervals.child_count(); ++i) {
            const auto span = child(region.intervals, i);
            if (!same(child(span, 0), child(span, 1))) return region;
            roots.values.push_back({child(span, 0), {}, region.conditions, 0});
        }
        if (roots.values.empty()) return NoRealSolutions{std::move(region.conditions)};
        return roots;
    }

    std::optional<RealSolutions> logarithms(const std::vector<Term> &terms, const Expression &constant) {
        if (!proven(constant, Property::Real)) return {};
        const bool natural = terms.front().atom.function() == Function::Ln;
        const auto base = [&](const Expression &call) {
            return call.function() == Function::Log ? child(call, 1) : small(10);
        };
        const auto radix = natural ? one_ : base(terms.front().atom);
        if (!natural && (depends(radix) || !proven(radix, Property::Positive) ||
            !proven(arithmetic(Kind::Subtract, radix, one_), Property::Nonzero))) return {};
        auto numerator = zero_, denominator = one_;
        const bool negative_sum = terms.front().coefficient.number_properties()->signbit;
        bool mixed = false;
        for (const auto &term : terms) {
            const auto fn = term.atom.function();
            if (natural ? fn != Function::Ln : ((fn != Function::Log && fn != Function::Log10) ||
                !same(radix, base(term.atom)))) return {};
            if (!on_domain(child(term.atom, 0), Property::Real)) return {};
            mixed |= term.coefficient.number_properties()->signbit != negative_sum;
            const auto parts = take(numbers::rational_parts(term.coefficient, context()));
            numerator = take(numbers::gcd(numerator, parts.numerator, context()));
            denominator = take(numbers::lcm(denominator, parts.denominator, context()));
        }
        auto unit = arithmetic(Kind::Divide, numerator, denominator);
        if (negative_sum) unit = negative(unit);
        auto lhs = one_, rhs = one_, phase = zero_;
        std::vector<Condition> domain;
        for (const auto &term : terms) {
            const auto argument = child(term.atom, 0);
            const auto weight = arithmetic(Kind::Divide, term.coefficient, unit);
            domain.push_back({argument, mixed ? Property::Nonzero : Property::Positive});
            // Principal logs of negative reals contribute i*pi. Exponentiating
            // alone would accept every even multiple of that phase.
            if (mixed) {
                auto twice = arithmetic(Kind::Subtract, one_, function(Function::Sign, argument));
                phase = arithmetic(Kind::Add, phase, arithmetic(Kind::Multiply, weight, twice));
            }
            const bool divisor = weight.number_properties()->signbit;
            auto &side = divisor ? rhs : lhs;
            const auto degree = divisor ? negative(weight) : weight;
            side = arithmetic(Kind::Multiply, side, same(degree, one_) ? argument :
                arithmetic(Kind::Power, argument, degree));
        }
        if (mixed) domain.push_back({phase, Property::Zero});
        const auto exponent = arithmetic(Kind::Divide, negative(constant), unit);
        const auto factor = natural ? function(Function::Exp, exponent) : arithmetic(Kind::Power, radix, exponent);
        rhs = arithmetic(Kind::Multiply, rhs, factor);
        return guarded(solve(arithmetic(Kind::Subtract, lhs, rhs)), domain);
    }

    std::optional<RealSolutions> exponential_sum(std::vector<Term> &terms, const Expression &constant) {
        const bool natural = terms.front().atom.function() == Function::Exp;
        const auto base = natural ? function(Function::Exp, one_) : child(terms.front().atom, 0);
        if (!natural && (depends(base) || !proven(base, Property::Real) || !proven(base, Property::Positive) ||
            !proven(arithmetic(Kind::Subtract, base, one_), Property::Nonzero))) return {};
        auto numerator = zero_, denominator = one_, lowest = zero_;
        for (auto &term : terms) {
            if (natural ? term.atom.function() != Function::Exp :
                term.atom.kind() != Kind::Power || !same(child(term.atom, 0), base)) return {};
            auto phase = affine(child(term.atom, natural ? 0 : 1), variable_);
            if (!phase) return {};
            const auto offset = normal((*phase)[0]), slope = normal((*phase)[1]);
            if (!slope.number_properties() || !slope.number_properties()->finite || !proven(offset, Property::Real))
                return {};
            if (!same(offset, zero_))
                term.coefficient = arithmetic(Kind::Multiply, term.coefficient, arithmetic(Kind::Power, base, offset));
            const auto ratio = take(numbers::rational_parts(slope, context()));
            numerator = take(numbers::gcd(numerator, ratio.numerator, context()));
            denominator = take(numbers::lcm(denominator, ratio.denominator, context()));
            if (take(numeric_compare(slope, lowest, context())) < 0) lowest = slope;
            term.atom = slope;
        }
        if (same(numerator, zero_)) return {};
        // t = base^(step*x) is strictly positive. Clearing negative powers
        // shifts every exponent, including that of the constant term.
        const auto step = arithmetic(Kind::Divide, numerator, denominator);
        const auto t = take(detail::fresh_variable("t", {&source_, &variable_}, execution_));
        const auto monomial = [&](const Expression &coefficient, const Expression &slope) {
            if (same(slope, lowest)) return coefficient;
            const auto degree = arithmetic(Kind::Divide, arithmetic(Kind::Subtract, slope, lowest), step);
            return take(multiply(coefficient, take(power(t, degree, context())), context()));
        };
        auto polynomial = monomial(constant, zero_);
        for (const auto &term : terms)
            polynomial = take(add(polynomial, monomial(term.coefficient, term.atom), context()));
        auto roots = take(solve::polynomial(polynomial, t, RootDomain::Real, context()));
        if (!roots) return {};
        RealSolutions result = NoRealSolutions{};
        if (auto *finite = std::get_if<FinitePolynomialSolutions>(&*roots)) {
            for (const auto &root : finite->roots) {
                if (!proven(root.value, Property::Positive)) {
                    if (proven(root.value, Property::Nonpositive)) continue;
                    return {};
                }
                auto log = natural ? std::optional<Expression>{function(Function::Ln, root.value)} :
                    take(detail::exact_log_image(root.value, &base, execution_));
                if (!log) log = arithmetic(Kind::Divide, function(Function::Ln, root.value), function(Function::Ln, base));
                result = unite(std::move(result), point(arithmetic(Kind::Divide, *log, step), {}, root.multiplicity));
            }
        } else if (std::holds_alternative<AllPolynomialSolutions>(*roots)) result = AllRealSolutions{};
        return guarded(std::move(result), solve::conditions(*roots));
    }

    std::optional<RealSolutions> circular_sum(const std::vector<Term> &terms, const Expression &constant) {
        const auto t = take(detail::fresh_variable("t", {&source_, &variable_}, execution_));
        const auto complement = take(subtract(one_, take(power(t, small(2), context())), context()));
        for (const auto fn : {Function::Sin, Function::Cos}) {
            auto polynomial = constant;
            std::optional<Expression> phase;
            bool mixed = false, direct = false;
            for (const auto &term : terms) {
                const bool raised = term.atom.kind() == Kind::Power;
                const auto call = raised ? child(term.atom, 0) : term.atom;
                if (call.function() != Function::Sin && call.function() != Function::Cos) return {};
                if (!phase) phase = child(call, 0);
                else if (!same(*phase, child(call, 0))) return {};
                auto exponent = raised ? child(term.atom, 1) : one_;
                if (!proven(exponent, Property::PositiveInteger) || depends(exponent)) return {};
                if (call.function() != fn) {
                    exponent = arithmetic(Kind::Divide, exponent, small(2));
                    if (!proven(exponent, Property::Integer)) { mixed = false; break; }
                    mixed = true;
                } else direct = true;
                const auto factor = take(power(call.function() == fn ? t : complement, exponent, context()));
                polynomial = take(add(polynomial, take(multiply(term.coefficient, factor, context())), context()));
            }
            if (!mixed || !direct || !proven(*phase, Property::Real)) continue;
            auto roots = take(solve::polynomial(polynomial, t, RootDomain::Real, context()));
            if (!roots) return {};
            RealSolutions result = NoRealSolutions{};
            if (auto *finite = std::get_if<FinitePolynomialSolutions>(&*roots)) {
                const auto linear = affine(*phase, variable_);
                for (const auto &root : finite->roots) {
                    auto inverse = trigonometric(fn, *phase, root.value);
                    if (linear && proven((*linear)[1], Property::Nonzero)) {
                        if (auto *families = std::get_if<RealSolutionFamilies>(&inverse)) {
                            const bool extremum = equal(root.value, one_) || equal(root.value, negative(one_));
                            for (auto &branch : families->values) branch.multiplicity = extremum ? 2 : 1;
                        }
                    }
                    result = unite(std::move(result), scale_orders(std::move(inverse), root.multiplicity));
                }
            } else if (std::holds_alternative<AllPolynomialSolutions>(*roots)) result = AllRealSolutions{};
            return guarded(std::move(result), solve::conditions(*roots));
        }
        return {};
    }

    std::optional<RealSolutions> solve_sum(const Expression &value) {
        std::vector<Term> terms;
        auto constant = zero_;
        if (!collect(value, one_, terms, constant) || terms.empty()) return {};
        const auto &first = terms.front().atom;
        if (first.function() == Function::Floor || first.function() == Function::Ceil) return steps(value);
        if (terms.size() < 2) return {};
        if (terms.size() == 2 && same(constant, zero_))
            if (auto result = paired(terms[0], terms[1])) return result;
        if (first.function() == Function::Ln || first.function() == Function::Log ||
            first.function() == Function::Log10) return logarithms(terms, constant);
        if (first.function() == Function::Exp || (first.kind() == Kind::Power && !depends(child(first, 0))))
            return exponential_sum(terms, constant);
        return circular_sum(terms, constant);
    }

    RealSolutions solve(Expression value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        const auto original = value;
        value = normal(std::move(value));
        if (!depends(value)) {
            if (depends(original) && !proven(original, Property::Defined)) {
                if (auto result = solve_sum(original)) return std::move(*result);
            }
            if (!proven(value, Property::Defined)) return polynomial(value);
            const auto nonzero = property(value, Property::Nonzero);
            if (nonzero == Verdict::Proven) return NoRealSolutions{};
            if (nonzero == Verdict::Disproven) return AllRealSolutions{};
            throw Unresolved{};
        }
        if (value.function() == Function::Floor || value.function() == Function::Ceil)
            return steps(value);
        if (value.kind() == Kind::Divide) return quotient(child(value, 0), child(value, 1));
        if (value.kind() == Kind::Negate) return solve(child(value, 0));
        if (value.kind() == Kind::Multiply) {
            const auto a = child(value, 0), b = child(value, 1);
            if (!depends(a) || !depends(b)) {
                try { return polynomial(value); } catch (const Unresolved &) {}
            }
            return product(a, b);
        }
        if (value.kind() == Kind::Power)
            if (auto result = power_zeros(child(value, 0), child(value, 1))) return std::move(*result);
        try { return polynomial(value); } catch (const Unresolved &) {}
        try { return invert(value, zero_); } catch (const Unresolved &) {}
        if (auto result = isolate(value, zero_)) return std::move(*result);
        if (original.kind() == Kind::Add || original.kind() == Kind::Subtract || original.kind() == Kind::NaryAdd) {
            try {
                if (auto result = solve_sum(original)) return std::move(*result);
            } catch (const Unresolved &) {}
        }
        auto substitution = take(algebra::substitution_polynomial(value, variable_, context()));
        if (!substitution || same(substitution->atom, value))
            return intervals({{value, Relation::GreaterEqual}, {value, Relation::LessEqual}});
        auto roots = take(solve::polynomial(substitution->polynomial, substitution->variable,
            RootDomain::Complex, context()));
        if (!roots) throw Unresolved{};
        RealSolutions result = NoRealSolutions{};
        if (const auto *finite = std::get_if<FinitePolynomialSolutions>(&*roots)) {
            for (const auto &root : finite->roots)
                result = unite(std::move(result), scale_orders(invert(substitution->atom, root.value), root.multiplicity));
        } else if (std::holds_alternative<AllPolynomialSolutions>(*roots)) result = AllRealSolutions{};
        result = guarded(std::move(result), solve::conditions(*roots));
        return guarded(std::move(result), substitution->conditions);
    }
    void coalesce(RealSolutionFamilies &families) {
        for (std::size_t i = 0; i < families.values.size(); ++i) {
            auto &a = families.values[i];
            for (std::size_t j = i + 1; j < families.values.size();) {
                auto &b = families.values[j];
                step();
                bool merged = false;
                if (a.integer_parameters.empty() && b.integer_parameters.empty()) {
                    merged = std::equal(a.conditions.begin(), a.conditions.end(), b.conditions.begin(), b.conditions.end(),
                        [](const auto &x, const auto &y) { return semantics::same_structure(x, y); }) &&
                        equal(a.value, b.value);
                } else if (a.conditions.empty() && b.conditions.empty()) {
                    if (a.integer_parameters.size() == 1 && b.integer_parameters.size() == 1) {
                        auto first = affine(a.value, a.integer_parameters[0]);
                        auto second = affine(b.value, b.integer_parameters[0]);
                        if (first && second && equal((*first)[1], (*second)[1])) {
                            const auto half = arithmetic(Kind::Divide, (*first)[1], small(2));
                            if (equal((*first)[0], (*second)[0])) merged = true;
                            else if (equal(arithmetic(Kind::Add, (*first)[0], half), (*second)[0]) ||
                                     equal(arithmetic(Kind::Add, (*second)[0], half), (*first)[0])) {
                                const auto &offset = equal(arithmetic(Kind::Add, (*first)[0], half), (*second)[0]) ?
                                    (*second)[0] : (*first)[0];
                                a.value = arithmetic(Kind::Add, offset,
                                    arithmetic(Kind::Multiply, half, a.integer_parameters[0]));
                                merged = true;
                            }
                        }
                    }
                }
                if (merged) {
                    if (a.multiplicity != b.multiplicity) a.multiplicity = 0;
                    families.values.erase(families.values.begin() + j);
                    j = i + 1;
                }
                else ++j;
            }
        }
    }
    void finish(RealSolutions &result, const Expression &equation) {
        if (auto *all = std::get_if<AllRealSolutions>(&result)) {
            detail::AssumptionScope scope(context(), all->conditions);
            if (!proven(equation, Property::Defined)) throw Unresolved{};
            return;
        }
        if (auto *region = std::get_if<IntervalCase>(&result)) {
            if (!region->intervals.child_count()) result = NoRealSolutions{std::move(region->conditions)};
            else if (take(sets::is_entire_line(region->intervals, context())).verdict() == Verdict::Proven)
                result = AllRealSolutions{std::move(region->conditions)};
            return;
        }
        auto *families = std::get_if<RealSolutionFamilies>(&result);
        if (!families) return;
        for (auto it = families->values.begin(); it != families->values.end();) {
            std::vector<Condition> facts = it->conditions;
            for (const auto &parameter : it->integer_parameters) facts.push_back({parameter, Property::Integer});
            detail::AssumptionScope scope(context(), facts);
            bool valid;
            auto bound = substitute(equation, take(rule(variable_, it->value, context())), context());
            if (!bound) {
                if (bound.error().code != ErrorCode::Domain) throw bound.error();
                valid = false;
            } else valid = append(it->conditions, {bound.value(), Property::Defined});
            if (valid) ++it; else it = families->values.erase(it);
        }
        coalesce(*families);
        if (families->values.empty()) result = NoRealSolutions{};
    }
    void measure_expression(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (output_nodes_ == std::numeric_limits<std::size_t>::max())
            throw Failure{ErrorCode::ResourceLimit, "solution output size overflow"};
        take(execution_.nodes(++output_nodes_));
        if (const auto *variable = detail::binding_variable(value)) measure_expression(*variable);
        for (std::size_t i = 0; i < value.child_count(); ++i) measure_expression(child(value, i));
    }
    void measure(const RealSolutions &result) {
        if (const auto *families = std::get_if<RealSolutionFamilies>(&result)) {
            for (const auto &family : families->values) {
                measure_expression(family.value);
                for (const auto &parameter : family.integer_parameters) measure_expression(parameter);
                for (const auto &condition : family.conditions)
                    take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
            }
        } else if (const auto *preimage = std::get_if<RealPreimage>(&result)) {
            measure_expression(preimage->variable);
            measure_expression(preimage->predicate);
        } else {
            if (const auto *region = std::get_if<IntervalCase>(&result)) measure_expression(region->intervals);
            for (const auto &condition : premises(result))
                take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
        }
    }

    detail::Execution execution_;
    Expression source_, variable_, zero_, one_;
    std::size_t output_nodes_ = 0;
};
} // namespace

Outcome<RealSolutions> transcendental(Expression expression, Expression variable, Context &context) {
    return detail::guarded([&]() -> Outcome<RealSolutions> {
        try { return RealSolveWork(std::move(expression), std::move(variable), context).run(); }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::solve
