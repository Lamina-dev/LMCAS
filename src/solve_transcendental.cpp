#include <lmcas/transcendental.hpp>
#include <lmcas/transcendental_factor.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>

#include "expression_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"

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
                arithmetic(Kind::Subtract, child(source_, 0), child(source_, 1)) : source_;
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
    RealSolutions point(Expression value, std::vector<Condition> conditions = {}) {
        if (!append(conditions, {value, Property::Real})) return NoRealSolutions{};
        return RealSolutionFamilies{{{std::move(value), {}, std::move(conditions)}}};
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
                result.values.push_back({std::move(root.value), {}, finite.conditions});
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
        if (c.size() > 3 || !proven(c.back(), Property::Nonzero)) throw Unresolved{};
        if (c.size() == 2) return point(arithmetic(Kind::Divide, negative(c[0]), c[1]), std::move(conditions));
        for (const auto &coefficient : c) if (!proven(coefficient, Property::Real)) throw Unresolved{};
        const auto discriminant = arithmetic(Kind::Subtract, arithmetic(Kind::Multiply, c[1], c[1]),
            arithmetic(Kind::Multiply, small(4), arithmetic(Kind::Multiply, c[2], c[0])));
        if (!append(conditions, {discriminant, Property::Nonnegative}))
            return NoRealSolutions{std::move(conditions)};
        detail::AssumptionScope scope(context(), conditions);
        const auto root = function(Function::Sqrt, discriminant);
        const auto denominator = arithmetic(Kind::Multiply, small(2), c[2]);
        auto first = point(arithmetic(Kind::Divide, arithmetic(Kind::Add, negative(c[1]), root), denominator), conditions);
        if (equal(root, zero_)) return first;
        return unite(std::move(first), point(arithmetic(Kind::Divide,
            arithmetic(Kind::Subtract, negative(c[1]), root), denominator), conditions));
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
        }
        if (left.kind() == Kind::Multiply) {
            auto a = child(left, 0), b = child(left, 1);
            if (depends(a)) std::swap(a, b);
            if (!depends(a) && proven(a, Property::Finite) && proven(a, Property::Nonzero))
                return invert(b, arithmetic(Kind::Divide, right, a));
        }
        if (left.kind() == Kind::Divide && !depends(child(left, 1)) &&
            proven(child(left, 1), Property::Finite) && proven(child(left, 1), Property::Nonzero))
            return invert(child(left, 0), arithmetic(Kind::Multiply, right, child(left, 1)));
        if (left.kind() == Kind::Power && proven(child(left, 1), Property::Divergent)) {
            if (equal(right, one_)) return invert(child(left, 0), one_);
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
    std::optional<RealSolutions> lambert(const Expression &value) {
        if (value.kind() == Kind::Add) {
            for (std::size_t i = 0; i < 2; ++i) {
                const auto exponential = child(value, i), other = child(value, 1 - i);
                if (exponential.function() == Function::Exp && equal(child(exponential, 0), other) &&
                    proven(other, Property::Real))
                    return invert(other, negative(function(Function::LambertW, one_)));
            }
        }
        Expression product = value, target = zero_;
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
            const auto a = child(value, 0), b = child(value, 1);
            if (!depends(b)) { product = a; target = value.kind() == Kind::Add ? negative(b) : b; }
            else if (!depends(a)) { product = b; target = value.kind() == Kind::Add ? negative(a) : a; }
        }
        if (product.kind() != Kind::Multiply) return {};
        for (std::size_t i = 0; i < 2; ++i) {
            const auto exponential = child(product, i), inner = child(product, 1 - i);
            if (exponential.function() != Function::Exp || !equal(child(exponential, 0), inner) ||
                !proven(inner, Property::Real) || !proven(target, Property::Real)) continue;
            std::vector<Condition> conditions;
            const auto boundary = arithmetic(Kind::Add, target, function(Function::Exp, negative(one_)));
            if (!append(conditions, {boundary, Property::Nonnegative})) return RealSolutions{NoRealSolutions{}};
            RealSolutions result = NoRealSolutions{};
            {
                detail::AssumptionScope scope(context(), conditions);
                result = invert(inner, function(Function::LambertW, target));
            }
            result = guarded(std::move(result), conditions);
            if (append(conditions, {target, Property::Nonnegative, false})) {
                auto second = [&] {
                    detail::AssumptionScope scope(context(), conditions);
                    return invert(inner, function(Function::LambertWMinusOne, target));
                }();
                result = unite(std::move(result), guarded(std::move(second), conditions));
            }
            return result;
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
        if (proven(exponent, Property::Positive)) return solve(base);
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
            return guarded(solve(base), {{exponent, Property::Positive}});
        return {};
    }
    RealSolutions solve(Expression value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        value = normal(std::move(value));
        if (!depends(value)) {
            if (!proven(value, Property::Defined)) return polynomial(value);
            const auto nonzero = property(value, Property::Nonzero);
            if (nonzero == Verdict::Proven) return NoRealSolutions{};
            if (nonzero == Verdict::Disproven) return AllRealSolutions{};
            throw Unresolved{};
        }
        if (value.kind() == Kind::Divide) return quotient(child(value, 0), child(value, 1));
        if (value.kind() == Kind::Negate) return solve(child(value, 0));
        if (value.kind() == Kind::Multiply) {
            const auto a = child(value, 0), b = child(value, 1);
            if (!depends(a) || !depends(b)) {
                try { return polynomial(value); } catch (const Unresolved &) {}
            }
            return unite(guarded(solve(a), {{b, Property::Finite}}), guarded(solve(b), {{a, Property::Finite}}));
        }
        if (value.kind() == Kind::Power)
            if (auto result = power_zeros(child(value, 0), child(value, 1))) return std::move(*result);
        try { return polynomial(value); } catch (const Unresolved &) {}
        if (auto result = lambert(value)) return std::move(*result);
        try { return invert(value, zero_); } catch (const Unresolved &) {}
        if (auto result = isolate(value, zero_)) return std::move(*result);
        auto substitution = take(algebra::substitution_polynomial(value, variable_, context()));
        if (!substitution || same(substitution->atom, value))
            return intervals({{value, Relation::GreaterEqual}, {value, Relation::LessEqual}});
        auto roots = take(solve::polynomial(substitution->polynomial, substitution->variable,
            RootDomain::Complex, context()));
        if (!roots) throw Unresolved{};
        RealSolutions result = NoRealSolutions{};
        if (const auto *finite = std::get_if<FinitePolynomialSolutions>(&*roots)) {
            for (const auto &root : finite->roots)
                result = unite(std::move(result), invert(substitution->atom, root.value));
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
                if (a.conditions.empty() && b.conditions.empty()) {
                    if (a.integer_parameters.empty() && b.integer_parameters.empty()) merged = equal(a.value, b.value);
                    else if (a.integer_parameters.size() == 1 && b.integer_parameters.size() == 1) {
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
                if (merged) { families.values.erase(families.values.begin() + j); j = i + 1; }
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
