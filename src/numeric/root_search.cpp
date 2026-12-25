#include <lmcas/numeric_root.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/complex_analysis.hpp>

#include "calculus/differentiation_internal.hpp"
#include "core/expression_internal.hpp"
#include "calculus/integration/integral_internal.hpp"
#include "semantics/real_order.hpp"
#include "core/profile.hpp"
#include "rounding_internal.hpp"
#include "semantics/scope.hpp"

#include <algorithm>

namespace lmcas::numeric {
namespace {
using semantics::Verdict;
using Bounds = std::array<Expression, 2>;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

class Search {
public:
    Search(Expression expression, Expression variable, Expression lower, Expression upper,
        const IsolationControls &controls, std::int64_t precision, Context &context)
        : execution_(context), expression_(std::move(expression)), variable_(std::move(variable)),
          lower_(std::move(lower)), upper_(std::move(upper)), controls_(controls), precision_(precision),
          zero_(take(integer(0, context))), two_(take(integer(2, context))) {
        take(execution_.decimal_context(precision));
        for (const auto *value : {&expression_, &variable_}) take(detail::measure(*value, execution_));
        if (variable_.kind() != ExpressionKind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "root variable must be a Symbol"};
        if (const auto shape = expression_.shape(); shape && shape->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "root expression must be scalar"};
        lower_ = finite(lower_);
        upper_ = finite(upper_);
        width_ = finite(controls.minimum_width);
        const auto order = compare(lower_, upper_);
        const auto width_sign = compare(*width_, zero_);
        target_ = expression_;
        if (!order || *order > 0 || !width_sign || *width_sign <= 0)
            throw Failure{ErrorCode::InvalidArgument, "root bounds must be ordered and minimum width positive"};
    }

    void validate(const RootControls &controls) {
        for (const auto *value : {&controls.residual_tolerance, &controls.absolute_step_tolerance,
                 &controls.relative_step_tolerance, &controls.minimum_derivative}) {
            auto input = finite(*value);
            auto sign = compare(input, zero_);
            if (!sign || *sign < 0)
                throw Failure{ErrorCode::InvalidArgument, "root tolerances must be nonnegative"};
        }
        if (controls.minimum_step) {
            auto step = finite(*controls.minimum_step);
            auto sign = compare(step, zero_);
            if (!sign || *sign < 0)
                throw Failure{ErrorCode::InvalidArgument, "root minimum step must be nonnegative"};
        }
        if (controls.step_tolerance != RootStepTolerance::Maximum &&
            controls.step_tolerance != RootStepTolerance::SumWithUnitScale)
            throw Failure{ErrorCode::InvalidArgument, "unknown root step tolerance policy"};
        if (controls.derivative_step) {
            auto step = finite(*controls.derivative_step);
            auto sign = compare(step, zero_);
            if (!sign || *sign <= 0)
                throw Failure{ErrorCode::InvalidArgument, "root derivative step must be positive"};
        }
    }

    RootIsolation isolate() {
        if (controls_.maximum_intervals && *controls_.maximum_intervals == 0)
            return whole_interval();
        auto exact = take(solve::polynomial(expression_, variable_, solve::RootDomain::Real, context()));
        if (!exact) {
            target_ = reduce(expression_);
            if (!same_structure(expression_, *target_))
                exact = take(solve::polynomial(*target_, variable_, solve::RootDomain::Real, context()));
        }
        if (exact) {
            RootIsolation result{{}, true, solve::conditions(std::move(*exact))};
            if (std::holds_alternative<solve::AllPolynomialSolutions>(*exact)) {
                if (!same(lower_, upper_)) return whole_interval();
                append(result, {lower_, upper_, true});
                return result;
            }
            if (const auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*exact)) {
                for (const auto &root : finite->roots) {
                    take(execution_.step());
                    const auto left = compare(root.value, lower_), right = compare(root.value, upper_);
                    if (!left || !right) return whole_interval();
                    if (*left >= 0 && *right <= 0) append(result, {root.value, root.value, true});
                }
                sort(result.intervals);
            }
            return result;
        }
        const auto dependent = take(detail::occurs_free(*target_, variable_, execution_));
        if (dependent) {
            detail::AssumptionScope scope(context(), variable_);
            auto derivative = detail::differentiate_with_conditions(*target_, variable_, context());
            if (derivative) {
                if (derivative.value().kind() != semantics::ResultKind::Unevaluated)
                    derivative_ = std::move(derivative).value();
            } else if (derivative.error().code != ErrorCode::Domain &&
                       derivative.error().code != ErrorCode::Nonconvergence) throw derivative.error();
        }
        struct Cell {
            Expression lower, upper;
            std::size_t depth;
            std::optional<int> left = std::nullopt, right = std::nullopt;
        };
        std::vector<Cell> pending;
        pending.push_back({lower_, upper_, 0});
        RootIsolation result{{}, true};
        std::size_t examined = 0;
        while (!pending.empty()) {
            take(execution_.step());
            auto cell = std::move(pending.back());
            pending.pop_back();
            if (controls_.maximum_intervals && examined == *controls_.maximum_intervals) {
                append(result, {std::move(cell.lower), std::move(cell.upper), false});
                for (auto &rest : pending) append(result, {std::move(rest.lower), std::move(rest.upper), false});
                break;
            }
            ++examined;
            LMCAS_PROFILE_COUNT(RootInterval);
            const auto range = enclose(*target_, cell.lower, cell.upper);
            const auto range_sign = range ? sign(*range) : std::nullopt;
            if (range_sign && *range_sign != 0) continue;
            if (range_sign == std::optional<int>{0}) {
                // A zero range on a nondegenerate interval represents a continuum.
                append(result, {cell.lower, cell.upper, same(cell.lower, cell.upper)});
                continue;
            }
            const auto left = cell.left ? cell.left : point_sign(*target_, cell.lower);
            const auto right = same(cell.lower, cell.upper) ? left :
                cell.right ? cell.right : point_sign(*target_, cell.upper);
            if (range && monotone(cell.lower, cell.upper)) {
                if (left && *left == 0) { append(result, {cell.lower, cell.lower, true}); continue; }
                if (right && *right == 0) { append(result, {cell.upper, cell.upper, true}); continue; }
                if (left && right) {
                    if (*left != *right) append(result, {cell.lower, cell.upper, true});
                    continue;
                }
            }
            if (left && *left == 0) append(result, {cell.lower, cell.lower, true});
            if (right && *right == 0) append(result, {cell.upper, cell.upper, true});
            const auto span = take(subtract(cell.upper, cell.lower, context()));
            const auto small = compare(span, *width_);
            if (!dependent || cell.depth >= controls_.maximum_depth || !small || *small <= 0) {
                append(result, {std::move(cell.lower), std::move(cell.upper), false});
                continue;
            }
            const auto middle = take(divide(take(add(cell.lower, cell.upper, context())), two_, context()));
            if (same(middle, cell.lower) || same(middle, cell.upper)) {
                append(result, {std::move(cell.lower), std::move(cell.upper), false});
                continue;
            }
            take(execution_.terms(pending.size() + 2));
            pending.push_back({middle, std::move(cell.upper), cell.depth + 1, std::nullopt, right});
            pending.push_back({std::move(cell.lower), middle, cell.depth + 1, left, std::nullopt});
        }
        sort(result.intervals);
        // Adjacent cells share their exact endpoints. Only proved identical
        // singleton roots are merged; distance tolerances cannot establish identity.
        result.intervals.erase(std::unique(result.intervals.begin(), result.intervals.end(),
            [&](const RootInterval &a, const RootInterval &b) {
                return a.unique && b.unique && same(a.lower, a.upper) && same(b.lower, b.upper) && same(a.lower, b.lower);
            }), result.intervals.end());
        return result;
    }

    BoundedRoots search(const RootControls &controls, std::optional<std::size_t> maximum_roots) {
        validate(controls);
        if (maximum_roots && *maximum_roots == 0) {
            BoundedRoots result{{}, {}, false};
            unresolved(result, {lower_, upper_, false});
            return result;
        }
        auto isolated = isolate();
        BoundedRoots result{{}, {}, isolated.complete, std::move(isolated.conditions)};
        if (!result.conditions.empty()) {
            detail::AssumptionScope scope(context(), result.conditions);
            auto reduced = take(semantics::simplify(expression_, context()));
            if (reduced.conditions().empty()) expression_ = *target_ = reduced.expression();
        }
        const auto function = take(scalar_function(expression_, variable_, context()));
        const auto target_function = same_structure(expression_, *target_) ? function :
            take(scalar_function(*target_, variable_, context()));
        for (const auto &interval : isolated.intervals) {
            take(execution_.step());
            if (maximum_roots && result.roots.size() == *maximum_roots) {
                unresolved(result, interval);
                continue;
            }
            std::optional<RootPoint> point;
            if (interval.unique && same(interval.lower, interval.upper)) {
                point = sample(function, interval.lower);
            } else if (enclose(*target_, interval.lower, interval.upper)) {
                auto a = sample(target_function, interval.lower), b = sample(target_function, interval.upper);
                if (a && b) {
                    const int sa = take(numeric_compare(a->function_value, zero_, context()));
                    const int sb = take(numeric_compare(b->function_value, zero_, context()));
                    // Only a certified continuous domain licenses a bracket. A
                    // jump over a pole never reaches the local bisection solver.
                    if (sa != 0 && sb != 0 && sa != sb &&
                        !same(a->value, b->value) && enclose(*target_, a->value, b->value)) {
                        RootProblem request{RootMethod::Bisection, controls, target_function, {},
                            std::nullopt, std::nullopt, a->value, b->value};
                        auto estimate = root(request, precision_, context());
                        if (!estimate) {
                            if (estimate.error().code != ErrorCode::Domain &&
                                estimate.error().code != ErrorCode::Nonconvergence) throw estimate.error();
                        } else if (estimate.value().point) {
                            auto candidate = std::move(*estimate.value().point);
                            const auto left = compare(candidate.value, interval.lower);
                            const auto right = compare(candidate.value, interval.upper);
                            if (left && right && *left >= 0 && *right <= 0)
                                point = same_structure(expression_, *target_) ? std::optional<RootPoint>{std::move(candidate)} :
                                    sample(function, candidate.value);
                        }
                    }
                }
            }
            bool accepted = point && take(numeric_compare(point->absolute_residual, controls.residual_tolerance, context())) <= 0;
            if (accepted) {
                take(execution_.terms(result.roots.size() + 1));
                count(point->value, search_nodes_);
                count(point->function_value, search_nodes_);
                count(point->absolute_residual, search_nodes_);
                result.roots.push_back(std::move(*point));
            }
            if (!accepted || !interval.unique) unresolved(result, interval);
        }
        std::sort(result.roots.begin(), result.roots.end(), [&](const RootPoint &a, const RootPoint &b) {
            return take(numeric_compare(a.value, b.value, context())) < 0;
        });
        return result;
    }

private:
    Context &context() { return execution_.context(); }
    std::optional<Bounds> enclose(const Expression &value, const Expression &lower, const Expression &upper) {
        LMCAS_PROFILE_SCOPE(RootEvaluation);
        return take(detail::enclose_real_interval(value, variable_, lower, upper, precision_, execution_));
    }
    std::optional<int> compare(const Expression &left, const Expression &right) {
        auto exact = take(detail::compare_real_values(left, right, execution_));
        if (exact) return exact;
        auto bounds = enclose(take(subtract(left, right, context())), zero_, zero_);
        return bounds ? sign(*bounds) : std::nullopt;
    }
    bool same(const Expression &left, const Expression &right) { return compare(left, right) == std::optional<int>{0}; }
    std::optional<int> sign(const Bounds &bounds) {
        const auto lower = take(numeric_compare(bounds[0], zero_, context()));
        const auto upper = take(numeric_compare(bounds[1], zero_, context()));
        if (lower > 0) return 1;
        if (upper < 0) return -1;
        if (lower == 0 && upper == 0) return 0;
        return std::nullopt;
    }
    std::optional<int> point_sign(const Expression &value, const Expression &point) {
        auto bounds = enclose(value, point, point);
        if (bounds) {
            auto result = sign(*bounds);
            if (result) return result;
        }
        try {
            auto closed = take(substitute(value, take(rule(variable_, point, context())), context()));
            auto simplified = take(semantics::simplify(closed, context()));
            if (!simplified.conditions().empty()) return std::nullopt;
            bounds = enclose(simplified.expression(), zero_, zero_);
            return bounds ? sign(*bounds) : std::nullopt;
        } catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain || failure.code == ErrorCode::Nonconvergence) return std::nullopt;
            throw;
        }
    }
    Expression finite(Expression value) {
        take(detail::measure(value, execution_));
        if (take(detail::occurs_free(value, variable_, execution_)) || !enclose(value, zero_, zero_))
            throw Failure{ErrorCode::InvalidArgument, "root controls require closed finite real values"};
        if (const auto *number = detail::number(value); number && number->precision())
            return take(detail::make_number(number->exact_value(execution_), execution_));
        return value;
    }
    bool premise(const semantics::Condition &condition, const Expression &lower, const Expression &upper) {
        if (condition.scope) {
            const auto proof = take(semantics::query(condition, context()));
            return proof.verdict() == Verdict::Proven && proof.conditions().empty();
        }
        if (const auto bounds = enclose(condition.subject, lower, upper)) {
            const int a = take(numeric_compare((*bounds)[0], zero_, context()));
            const int b = take(numeric_compare((*bounds)[1], zero_, context()));
            std::optional<bool> truth;
            switch (condition.property) {
            case semantics::Property::Defined: case semantics::Property::Real:
            case semantics::Property::Finite: case semantics::Property::ExtendedReal: truth = true; break;
            case semantics::Property::Nonzero:
                if (a > 0 || b < 0) truth = true;
                else if (a == 0 && b == 0) truth = false;
                break;
            case semantics::Property::Positive:
                if (a > 0) truth = true;
                else if (b <= 0) truth = false;
                break;
            case semantics::Property::Nonnegative:
                if (a >= 0) truth = true;
                else if (b < 0) truth = false;
                break;
            default: break;
            }
            if (truth) return *truth == condition.truth;
        }
        auto proof = calculus::integral_detail::condition_on_interval(condition, {variable_, lower, upper}, context());
        if (!proof) {
            if (proof.error().code == ErrorCode::Domain || proof.error().code == ErrorCode::Nonconvergence) return false;
            throw proof.error();
        }
        if (proof.value().verdict() != Verdict::Proven) return false;
        for (const auto &required : proof.value().conditions()) {
            auto global = take(semantics::query(required, context()));
            if (!global.conditions().empty() || global.verdict() != Verdict::Proven)
                return false;
        }
        return true;
    }
    bool monotone(const Expression &lower, const Expression &upper) {
        if (!derivative_) return false;
        for (const auto &condition : derivative_->conditions())
            if (!premise(condition, lower, upper)) return false;
        auto range = enclose(derivative_->expression(), lower, upper);
        if (!range) return false;
        const auto direction = sign(*range);
        if (direction && *direction != 0) return true;
        if (take(numeric_compare((*range)[0], zero_, context())) < 0 &&
            take(numeric_compare((*range)[1], zero_, context())) > 0) return false;
        if (!analytic_) analytic_ = take(analysis::is_analytic(*target_, variable_, context()));
        if (analytic_->verdict() != Verdict::Proven) return false;
        for (const auto &condition : analytic_->conditions())
            if (!premise(condition, lower, upper)) return false;
        // A real analytic derivative with one strict sign value has isolated
        // zeros. Its one-sided enclosure therefore proves strict monotonicity.
        for (const auto *point : {&lower, &upper}) {
            const auto value = point_sign(derivative_->expression(), *point);
            if (value && *value != 0) return true;
        }
        return false;
    }
    Expression reduce(Expression value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        // These zero-set reductions require the original real domain throughout
        // the search interval; in particular, denominators are never cancelled
        // across a source pole.
        if (!enclose(value, lower_, upper_)) return value;
        {
            detail::AssumptionScope scope(context(), variable_);
            const auto simplified = take(semantics::simplify(value, context()));
            const auto properties = simplified.expression().number_properties();
            if (simplified.conditions().empty() && properties && properties->zero) return simplified.expression();
        }
        for (;;) {
            take(execution_.step());
            if (value.kind() == ExpressionKind::Negate) { value = take(value.child(0)); continue; }
            if (value.kind() == ExpressionKind::Power) {
                const auto exponent = take(value.child(1));
                const auto properties = exponent.number_properties();
                if (properties && properties->integer && !properties->zero && !properties->signbit) {
                    value = take(value.child(0));
                    continue;
                }
            }
            if (value.kind() == ExpressionKind::Multiply || value.kind() == ExpressionKind::Divide) {
                const auto a = take(value.child(0)), b = take(value.child(1));
                auto right = enclose(b, lower_, upper_);
                const auto right_sign = right ? sign(*right) : std::nullopt;
                if (right_sign && *right_sign != 0) { value = a; continue; }
                if (value.kind() == ExpressionKind::Multiply) {
                    auto left = enclose(a, lower_, upper_);
                    const auto left_sign = left ? sign(*left) : std::nullopt;
                    if (left_sign && *left_sign != 0) { value = b; continue; }
                    if (same_structure(a, b)) return reduce(a);
                    if (auto identity = take(detail::circular_product(a, b, execution_))) {
                        detail::AssumptionScope scope(context(), variable_);
                        const auto simplified = take(semantics::simplify(*identity, context()));
                        if (simplified.conditions().empty()) return reduce(simplified.expression());
                    }
                    auto reduced_a = reduce(a), reduced_b = reduce(b);
                    if (!same_structure(a, reduced_a) || !same_structure(b, reduced_b))
                        return reduce(take(multiply(std::move(reduced_a), std::move(reduced_b), context())));
                }
            }
            return value;
        }
    }
    std::optional<RootPoint> sample(const Callback &function, Expression value) {
        value = take(approximate(std::move(value), precision_, context()));
        auto sampled = function(value, context());
        if (!sampled) {
            if (sampled.error().code == ErrorCode::Domain || sampled.error().code == ErrorCode::Nonconvergence) return std::nullopt;
            throw sampled.error();
        }
        auto function_value = std::move(sampled).value();
        const auto *number = detail::number(function_value);
        if (!number || !number->is_finite()) return std::nullopt;
        auto residual = number->is_negative() ? take(negate(function_value, context())) : function_value;
        return RootPoint{std::move(value), std::move(function_value), std::move(residual)};
    }
    void count(const Expression &value, std::size_t &nodes) {
        const auto occurrences = detail::ExpressionAccess::get(value)->occurrences;
        if (occurrences > execution_.limits().max_output_nodes - nodes)
            throw Failure{ErrorCode::ResourceLimit, "root search output occurrence budget exhausted"};
        nodes += occurrences;
    }
    RootIsolation whole_interval() {
        RootIsolation result{{}, false};
        isolation_nodes_ = 0;
        append(result, {lower_, upper_, false});
        return result;
    }
    void append(RootIsolation &result, RootInterval interval) {
        take(execution_.terms(result.intervals.size() + 1));
        count(interval.lower, isolation_nodes_);
        count(interval.upper, isolation_nodes_);
        result.complete = result.complete && interval.unique;
        result.intervals.push_back(std::move(interval));
    }
    void unresolved(BoundedRoots &result, const RootInterval &interval) {
        take(execution_.terms(result.unresolved.size() + 1));
        count(interval.lower, search_nodes_);
        count(interval.upper, search_nodes_);
        result.unresolved.push_back(interval);
        result.complete = false;
    }
    void sort(std::vector<RootInterval> &intervals) {
        std::sort(intervals.begin(), intervals.end(), [&](const RootInterval &a, const RootInterval &b) {
            const auto order = compare(a.lower, b.lower);
            if (order && *order != 0) return *order < 0;
            const auto end = compare(a.upper, b.upper);
            return end && *end < 0;
        });
    }

    detail::Execution execution_;
    Expression expression_, variable_, lower_, upper_;
    const IsolationControls &controls_;
    std::int64_t precision_;
    Expression zero_, two_;
    std::optional<Expression> width_, target_;
    std::optional<semantics::Result> derivative_;
    std::optional<semantics::Proof> analytic_;
    std::size_t isolation_nodes_ = 0, search_nodes_ = 0;
};
} // namespace

Outcome<RootIsolation> isolate_roots(Expression expression, Expression variable,
    Expression lower, Expression upper, const IsolationControls &controls,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<RootIsolation> {
        try {
            return Search(std::move(expression), std::move(variable), std::move(lower), std::move(upper),
                controls, precision, context).isolate();
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<BoundedRoots> search_roots(Expression expression, Expression variable,
    Expression lower, Expression upper, const IsolationControls &isolation,
    const RootControls &refinement, std::optional<std::size_t> maximum_roots,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<BoundedRoots> {
        try {
            return Search(std::move(expression), std::move(variable), std::move(lower), std::move(upper),
                isolation, precision, context).search(refinement, maximum_roots);
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::numeric
