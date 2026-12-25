#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/scalar_tasks.hpp>

#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
#include "calculus/limits/internal.hpp"
#include "calculus/power_log.hpp"
#include "algebra/rational_projection.hpp"
#include "semantics/real_order.hpp"
#include "integral_internal.hpp"
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>

namespace lmcas::calculus {
namespace {
using detail::Execution;
using detail::Number;
using detail::Recursion;
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

using Unresolved = algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;

struct Term {
    Expression exponent;
    Expression coefficient;
};
using Polynomial = std::vector<Term>;

class Integration {
public:
    Integration(Context &context, const Expression &variable)
        : execution_(context), variable_(variable), zero_(take(integer(0, context))),
          one_(take(integer(1, context))), minus_one_(take(integer(-1, context))) {}

    Result run(const Expression &input) {
        auto body = take(input.child(0));
        auto lower = simplified(take(input.child(1)));
        auto upper = simplified(take(input.child(2)));
        bound(lower);
        bound(upper);
        if (same(lower, upper) || (detail::number(lower) && detail::number(upper) && compare(lower, upper) == 0)) {
            if (infinite(lower)) throw Unresolved{};
            return singleton(body, lower);
        }
        {
            detail::AssumptionScope scope(context(), variable_);
            if (body.kind() == Kind::Integral && take(body.child(0)).kind() == Kind::Piecewise) {
                const IntegrationDomain domain{variable_, lower, upper};
                if (auto related = take(integral_detail::integrate_by_relations(body, domain, context())))
                    return oriented(*related, lower, upper);
            }
            body = prepare_integrand(body, lower, upper);
            const auto premise_count = conditions_.size();
            if (auto chart = moment(body, lower, upper)) {
                if (auto value = integrate_moment(*chart)) return result(std::move(*value));
            }
            conditions_.erase(conditions_.begin() + premise_count, conditions_.end());
            if (auto value = mellin(body, lower, upper)) return result(std::move(*value));
            conditions_.erase(conditions_.begin() + premise_count, conditions_.end());
            if (auto value = complete_elliptic(body, lower, upper)) return result(std::move(*value));
        }
        if (const auto *choice = first_piecewise(body)) {
            const auto premise_count = conditions_.size();
            try {
                return continuous_primitive(body, lower, upper);
            } catch (const Unresolved &) {
                conditions_.erase(conditions_.begin() + premise_count, conditions_.end());
            }
            const auto order = ordering(lower, upper);
            if (!order) throw Unresolved{};
            if (*order > 0) std::swap(lower, upper);
            if (take(detail::occurs_free(lower, variable_, execution_)) ||
                take(detail::occurs_free(upper, variable_, execution_))) {
                auto local = take(detail::fresh_variable(variable_.symbol_name(), {&body, &lower, &upper}, execution_));
                body = take(substitute(body, take(rule(variable_, local, context())), context()));
                variable_ = std::move(local);
                choice = first_piecewise(body);
            }
            detail::AssumptionScope scope(context(), variable_);
            auto value = piecewise_segment(body, *choice, 0, lower, upper);
            if (*order > 0) value = take(negate(std::move(value), context()));
            return result(std::move(value));
        }

        Polynomial terms;
        Polynomial primitive;
        bool real_coefficients = true;
        bool defined_everywhere = true;
        {
            detail::AssumptionScope scope(context(), variable_);
            const auto premise_count = conditions_.size();
            try {
                terms = collect(body);
            } catch (const Unresolved &) {
                conditions_.erase(conditions_.begin() + premise_count, conditions_.end());
                return continuous_primitive(body, lower, upper);
            }
            primitive.reserve(terms.size());
            for (const auto &term : terms) {
                take(execution_.step());
                const auto real = proof(term.coefficient, Property::Real);
                if (real == Verdict::Disproven) throw Unresolved{};
                if (real == Verdict::Undetermined) {
                    real_coefficients = false;
                    condition(term.coefficient, Property::Real);
                }
                auto exponent = arithmetic(Kind::Add, term.exponent, one_);
                auto coefficient = is_zero(exponent) ? term.coefficient :
                    arithmetic(Kind::Divide, term.coefficient, exponent);
                primitive.push_back({std::move(exponent), std::move(coefficient)});
            }
            if (variable_holes_) defined_everywhere = proof(body, Property::Defined) == Verdict::Proven;
        }

        // A polynomial primitive is valid for either orientation without an
        // ordering hypothesis. Original holes still govern singleton intervals.
        bool polynomial = true;
        for (const auto &term : terms) {
            const auto &exponent = *detail::number(term.exponent);
            if (!exponent.is_integer() || exponent.is_negative()) polynomial = false;
        }
        if (polynomial && !infinite(lower) && !infinite(upper)) {
            if (!defined_everywhere) {
                const auto order = ordering(lower, upper);
                if (!order) throw Unresolved{};
                if (*order == 0) return singleton(body, lower);
            }
            return result(arithmetic(Kind::Subtract, finite_value(primitive, upper), finite_value(primitive, lower)));
        }

        auto order = ordering(lower, upper);
        if (!order) throw Unresolved{};
        if (*order == 0) return singleton(body, lower);
        const bool reversed = *order > 0;
        if (reversed) std::swap(lower, upper);
        const auto low_sign = sign(lower), high_sign = sign(upper);
        if (!low_sign || !high_sign) throw Unresolved{};
        if (*low_sign < 0) {
            for (const auto &term : terms) {
                if (detail::number(term.exponent)->is_integer()) continue;
                if (!real_coefficients) throw Unresolved{};
                if (proof(term.coefficient, Property::Nonzero) == Verdict::Proven)
                    throw Failure{ErrorCode::Domain, "integrand is not real on a negative interval"};
                throw Unresolved{};
            }
        }

        Expression value = zero_;
        if (*low_sign < 0 && *high_sign > 0) {
            const auto left = segment(primitive, lower, zero_, -1);
            const auto right = segment(primitive, zero_, upper, 1);
            value = arithmetic(Kind::Add, left, right);
        } else {
            value = segment(primitive, lower, upper, *low_sign < 0 ? -1 : 1);
        }
        if (reversed) value = take(negate(std::move(value), context()));
        return result(std::move(value));
    }

    Result principal_value(const Expression &input) {
        const auto lower = simplified(take(input.child(1))), upper = simplified(take(input.child(2)));
        if (!detail::number(lower) || !detail::number(upper) || infinite(lower) || infinite(upper) ||
            lower.precision() || upper.precision()) throw Unresolved{};
        const auto order = compare(lower, upper);
        if (!order) return run(input);
        detail::AssumptionScope scope(context(), variable_);
        using algebra::polynomial_detail::Coefficients;
        constexpr auto field = algebra::CoefficientDomain::Rational;
        algebra::polynomial_detail::RationalProjection projection(variable_, context());
        auto fraction = projection.input(take(input.child(0)));
        auto &work = projection.work();
        for (const auto &premise : work.premises()) condition(premise);
        auto &n = fraction.numerator, &d = fraction.denominator;
        if (n.empty()) return result(zero_);
        const auto quotient = [&](Coefficients p, const Coefficients &factor) {
            auto division = work.division(std::move(p), factor, false, field);
            if (!division.remainder.empty())
                throw Failure{ErrorCode::InternalInvariant, "inexact principal part division"};
            return std::move(division.quotient);
        };
        work.cancel_common(n, d, field);
        auto value = zero_;
        for (const auto &pole : work.roots(work.copy(d), solve::RootDomain::Real)) {
            const auto &r = pole.value;
            const auto left = endpoint_order(lower, r), right = endpoint_order(upper, r);
            if (!left || !right) throw Failure{ErrorCode::Domain, "principal value has an endpoint pole"};
            if (left == right) continue;
            if (!detail::number(r)) throw Unresolved{};
            const Coefficients factor{take(negate(r, context())), one_};
            for (std::size_t k = 0; k < pole.multiplicity; ++k) d = quotient(std::move(d), factor);
            const auto divisor = work.evaluated(d, r);
            const auto a = take(subtract(lower, r, context())), b = take(subtract(upper, r, context()));
            // Strip the Laurent coefficients at this pole only. A nonzero
            // even inverse power cannot cancel against a different cut.
            for (auto k = pole.multiplicity; k; --k) {
                const auto c = take(divide(work.evaluated(n, r), divisor, context()));
                if (!is_zero(c)) {
                    if (!(k & 1U))
                        throw Failure{ErrorCode::Domain, "even principal part prevents a Cauchy principal value"};
                    n = work.combined(std::move(n), work.convolution({c}, d), true);
                    Expression span = zero_;
                    if (k == 1) {
                        const auto ratio = take(negate(take(divide(b, a, context())), context()));
                        span = simplified(take(apply(Function::Ln, ratio, context())));
                    } else {
                        const auto power = take(negate(take(numbers::from_unsigned(k - 1, context())), context()));
                        span = arithmetic(Kind::Divide, arithmetic(Kind::Subtract,
                            arithmetic(Kind::Power, b, power), arithmetic(Kind::Power, a, power)), power);
                    }
                    value = arithmetic(Kind::Add, value, arithmetic(Kind::Multiply, c, span));
                }
                n = quotient(std::move(n), factor);
            }
        }
        if (!n.empty()) {
            const auto body = take(divide(work.output(n), work.output(d), context()));
            auto residual = take(calculus::integrate(take(integral(body, {variable_, lower, upper}, context())), context()));
            if (residual.kind() == ResultKind::Unevaluated) throw Unresolved{};
            for (const auto &premise : residual.conditions()) condition(premise);
            value = arithmetic(Kind::Add, value, residual.expression());
        }
        return result(value);
    }

    solve::SolutionRegion convergence(const Expression &input, const Expression &parameter,
                                      solve::Conditions &premises) {
        if (parameter.kind() != Kind::Symbol || same(parameter, variable_))
            throw Failure{ErrorCode::InvalidArgument, "integral parameter must be a distinct symbol"};
        std::vector<solve::Inequality> tests;
        std::optional<Expression> exceptional;
        {
            detail::AssumptionScope real(context(), parameter);
            const auto lower = simplified(take(input.child(1))), upper = simplified(take(input.child(2)));
            const auto body = take(input.child(0));
            if (lower.precision() || upper.precision() || detail::ExpressionAccess::get(body)->has_approximation)
                throw Unresolved{};
            bound(lower);
            bound(upper);
            const auto premise_count = conditions_.size();
            const auto chart = [&] {
                detail::AssumptionScope coordinate(context(), variable_);
                return moment(body, lower, upper);
            }();
            if (chart) {
                chart_endpoints(*chart, [&](const detail::PowerLog &term, bool tail, bool) {
                    test_order({term.coefficient, {moment_rate(term.power, tail),
                        arithmetic(Kind::Subtract, minus_one_, term.log_power)}}, parameter, tests, exceptional);
                });
            } else {
                conditions_.erase(conditions_.begin() + premise_count, conditions_.end());
                const auto orders = integral_detail::endpoint_orders(body, {variable_, lower, upper}, conditions_, context());
                for (const auto &order : orders) test_order(order, parameter, tests, exceptional);
            }
        }
        take(solve::append_conditions(premises, std::move(conditions_), context()));
        auto region = take(solve::inequality_region(tests, parameter, nullptr, premises, context()));
        if (exceptional) {
            auto common = take(sets::intersect(region.domain, *exceptional, context()));
            if (!common) throw Unresolved{};
            region.domain = std::move(*common);
        }
        return region;
    }

private:
    Context &context() { return execution_.context(); }

    // With distance exp(-t), or radius exp(t) on a tail, the density is
    // asymptotic to c*t^b*exp(-rate*t). At zero rate b must be below -1.
    Expression moment_rate(const Expression &power, bool tail) {
        auto rate = arithmetic(Kind::Add, power, one_);
        return tail ? take(negate(std::move(rate), context())) : rate;
    }

    void test_order(const detail::IntegralOrder &term, const Expression &parameter,
                    std::vector<solve::Inequality> &tests, std::optional<Expression> &exceptional) {
        using Relation = solve::InequalityRelation;
        const auto nonzero = proof(term.coefficient, Property::Nonzero);
        if (nonzero == Verdict::Disproven) return;
        std::vector<solve::Inequality> prefix;
        std::optional<Expression> allowed;
        const auto include = [&](const std::vector<solve::Inequality> &branch) {
            auto answer = take(solve::inequalities(branch, parameter, context()));
            if (!answer || !answer->conditions.empty()) throw Unresolved{};
            if (!allowed) allowed = std::move(answer->intervals);
            else {
                auto combined = take(sets::unite(*allowed, std::move(answer->intervals), context()));
                if (!combined) throw Unresolved{};
                allowed = std::move(*combined);
            }
        };
        // Only the zero locus of a rate reaches the next slower scale.
        for (std::size_t i = 0; i < term.rates.size(); ++i) {
            const auto &rate = term.rates[i];
            if (proof(rate, Property::Positive) == Verdict::Proven) {
                if (prefix.empty()) return;
                include(prefix);
                break;
            }
            const bool last = i + 1 == term.rates.size();
            const auto next = last ? Verdict::Disproven : proof(term.rates[i + 1], Property::Positive);
            const bool decided = last || next == Verdict::Proven ||
                (next == Verdict::Disproven && (i + 2 == term.rates.size() ||
                    proof(term.rates[i + 1], Property::Negative) == Verdict::Proven));
            const auto relation = next == Verdict::Proven ? Relation::GreaterEqual : Relation::Greater;
            if (decided && prefix.empty() && nonzero == Verdict::Proven) {
                take(execution_.terms(tests.size() + 1));
                tests.push_back({rate, relation});
                return;
            }
            take(execution_.terms(prefix.size() + 1));
            prefix.push_back({rate, relation});
            include(prefix);
            if (decided) break;
            prefix.back().relation = Relation::GreaterEqual;
            take(execution_.terms(prefix.size() + 1));
            prefix.push_back({rate, Relation::LessEqual});
        }
        if (nonzero == Verdict::Undetermined)
            include({{term.coefficient, Relation::GreaterEqual}, {term.coefficient, Relation::LessEqual}});
        if (exceptional) {
            auto common = take(sets::intersect(*exceptional, *allowed, context()));
            if (!common) throw Unresolved{};
            allowed = std::move(*common);
        }
        exceptional = std::move(allowed);
    }

    std::optional<detail::PowerLog> weight(const Expression &value, const Expression *coordinate = nullptr) {
        auto term = detail::power_log(value, variable_, execution_, zero_, one_, false, coordinate);
        if (!term) return {};
        term->log_power = simplified(term->log_power);
        const auto *n = detail::number(term->log_power);
        if (!n || !n->is_finite() || !n->is_integer()) return {};
        term->coefficient = simplified(term->coefficient);
        if (proof(term->coefficient, Property::Real) != Verdict::Proven ||
            (!coordinate && proof(term->coefficient, Property::Nonzero) != Verdict::Proven)) return {};
        const auto real = proof(term->power, Property::Real);
        if (real == Verdict::Disproven) return {};
        if (real == Verdict::Undetermined) condition(term->power, Property::Real);
        term->power = simplified(term->power);
        return term;
    }

    struct Moment { detail::PowerLog term; Expression lower, upper; };

    template<class F>
    void chart_endpoints(const Moment &chart, F visit) {
        if (is_zero(chart.lower)) visit(chart.term, false, true);
        if (infinite(chart.upper)) visit(chart.term, true, false);
        if (!detail::number(chart.term.log_power)->is_negative()) return;
        const auto lo = ordering(chart.lower, one_), hi = ordering(chart.upper, one_);
        if (!lo || !hi) throw Unresolved{};
        // ln(u) has a simple zero at one; an interior pole has two
        // independent sides, not a symmetric exclusion.
        const detail::PowerLog pole{chart.term.coefficient, chart.term.log_power, zero_};
        if (*lo < 0 && *hi >= 0) visit(pole, false, true);
        if (*lo <= 0 && *hi > 0) visit(pole, false, false);
    }

    std::optional<Expression> moment_axis(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!take(detail::occurs_free(value, variable_, execution_))) return {};
        if (value.kind() == Kind::Multiply || value.kind() == Kind::NaryMultiply ||
            value.kind() == Kind::Divide || value.kind() == Kind::Negate) {
            for (std::size_t i = 0; i < value.child_count(); ++i)
                if (auto axis = moment_axis(take(value.child(i)))) return axis;
            return {};
        }
        const auto base = value.kind() == Kind::Power ? take(value.child(0)) : value;
        if (base.function() == Function::Ln || base.function() == Function::Sqrt) return take(base.child(0));
        if (value.kind() == Kind::Power || same(value, variable_)) return base;
        return {};
    }

    std::optional<Moment> moment(const Expression &body, const Expression &lower, const Expression &upper) {
        if (body.precision() || lower.precision() || upper.precision() ||
            take(detail::occurs_free(lower, variable_, execution_)) ||
            take(detail::occurs_free(upper, variable_, execution_))) return {};
        const auto axis = moment_axis(body);
        if (!axis) return {};
        auto term = weight(body, &*axis);
        if (!term) return {};
        auto a = lower, b = upper;
        if (!same(*axis, variable_)) {
            auto affine = take(algebra::coefficients(*axis, variable_, algebra::CoefficientDomain::Symbolic, context()));
            if (!affine || !affine->conditions.empty() || affine->coefficients.size() != 2) return {};
            const auto &offset = affine->coefficients[0], &slope = affine->coefficients[1];
            const auto direction = sign(slope);
            if (!direction || !*direction || proof(offset, Property::Real) != Verdict::Proven) return {};
            const auto image = [&](const Expression &x) {
                if (infinite(x)) return *direction > 0 ? x : take(negate(x, context()));
                return arithmetic(Kind::Add, offset, arithmetic(Kind::Multiply, slope, x));
            };
            a = image(lower);
            b = image(upper);
            term->coefficient = arithmetic(Kind::Divide, term->coefficient, slope);
        }
        const auto order = ordering(a, b);
        if (!order || !*order) return {};
        if (*order > 0) {
            std::swap(a, b);
            term->coefficient = take(negate(term->coefficient, context()));
        }
        if (!is_zero(a) && sign(a) != 1) return {};
        return Moment{std::move(*term), std::move(a), std::move(b)};
    }

    std::optional<Expression> integrate_moment(const Moment &chart) {
        const auto &term = chart.term;
        if (is_zero(term.log_power) && detail::number(term.power)) return {};
        const auto r = moment_rate(term.power, false);
        const auto order = arithmetic(Kind::Add, term.log_power, one_);
        const bool negative = detail::number(term.log_power)->is_negative();
        const bool origin = is_zero(chart.lower), tail = infinite(chart.upper);
        if (is_zero(term.coefficient)) return zero_;
        std::optional<Expression> divergence;
        bool unknown = false;
        chart_endpoints(chart, [&](const detail::PowerLog &local, bool at_infinity, bool below_one) {
            const auto rate = moment_rate(local.power, at_infinity);
            const auto property = compare(local.log_power, minus_one_) < 0 ? Property::Nonnegative : Property::Positive;
            const auto verdict = proof(rate, property);
            if (verdict == Verdict::Proven) return;
            if (verdict == Verdict::Undetermined) {
                unknown = true;
                if (!negative && !(origin && tail)) condition(rate, property);
                return;
            }
            const auto direction = sign(term.coefficient);
            if (!direction || !*direction) throw Unresolved{};
            const bool odd = !is_zero(term.log_power) && !take(numbers::trailing_zeros(
                negative ? take(negate(term.log_power, context())) : term.log_power, context()));
            const auto limit = take(infinity((*direction < 0) != (below_one && odd) ?
                InfinitySign::Negative : InfinitySign::Positive, context()));
            divergence = divergence ? arithmetic(Kind::Add, *divergence, limit) : limit;
        });
        if (unknown && (negative || (origin && tail))) return {};
        if (divergence) return divergence;
        if (negative && !is_zero(r)) return {};
        const auto primitive = [&](const Expression &x, bool logarithmic) {
            if (infinite(x) || is_zero(x)) return zero_;
            const auto log = simplified(take(apply(Function::Ln, x, context())));
            if (logarithmic) {
                if (is_zero(order))
                    return simplified(take(apply(Function::Ln, take(apply(Function::Abs, log, context())), context())));
                return arithmetic(Kind::Divide, arithmetic(Kind::Power, log, order), order);
            }
            // Horner form of repeated integration by parts, with the
            // factorial closed form when only the constant term survives.
            if (is_zero(log)) {
                auto n = take(numbers::factorial(term.log_power, context()));
                if (!is_zero(term.log_power) && !take(numbers::trailing_zeros(term.log_power, context())))
                    n = take(negate(n, context()));
                return arithmetic(Kind::Divide, n, arithmetic(Kind::Power, r, order));
            }
            const auto n = take(numbers::to_uint64(term.log_power, context()));
            if (!n || *n >= Budget::unlimited)
                throw Failure{ErrorCode::ResourceLimit, "logarithmic moment order overflow"};
            take(execution_.terms(static_cast<std::size_t>(*n) + 1));
            auto sum = one_, coefficient = one_;
            for (auto k = term.log_power; !is_zero(k); k = arithmetic(Kind::Subtract, k, one_)) {
                take(execution_.step());
                coefficient = arithmetic(Kind::Divide,
                    take(negate(arithmetic(Kind::Multiply, k, coefficient), context())), r);
                sum = arithmetic(Kind::Add, arithmetic(Kind::Multiply, sum, log), coefficient);
            }
            return arithmetic(Kind::Multiply, arithmetic(Kind::Divide, arithmetic(Kind::Power, x, r), r), sum);
        };
        const auto span = [&](bool logarithmic) {
            return arithmetic(Kind::Multiply, term.coefficient,
                arithmetic(Kind::Subtract, primitive(chart.upper, logarithmic), primitive(chart.lower, logarithmic)));
        };
        if (origin || tail) return span(is_zero(r));
        const auto nonzero = proof(r, Property::Nonzero);
        if (nonzero == Verdict::Disproven) return span(true);
        if (nonzero == Verdict::Proven) return span(false);
        const auto critical = take(relations::relation(RelationOp::Equal, r, zero_, context()));
        return take(piecewise({{span(true), critical}}, span(false), context()));
    }

    std::optional<Expression> mellin(const Expression &body, const Expression &lower, const Expression &upper) {
        if (body.precision() || lower.precision() || upper.precision()) return {};
        const bool reversed = is_zero(upper) || infinite(lower);
        const auto &a = reversed ? upper : lower, &b = reversed ? lower : upper;
        const bool tail = infinite(b) && !detail::number(b)->is_negative();
        const auto finish = [&](Expression value) {
            return reversed ? take(negate(std::move(value), context())) : value;
        };
        const auto divergent = [&](const Expression &coefficient) {
            const auto direction = sign(coefficient);
            if (!direction || !*direction) throw Unresolved{};
            return finish(take(infinity(*direction < 0 ? InfinitySign::Negative : InfinitySign::Positive, context())));
        };
        if (!is_zero(a) || !tail) return {};
        const bool reciprocal = body.kind() == Kind::Power && same(take(body.child(1)), minus_one_);
        if (!reciprocal && body.kind() != Kind::Divide) return {};
        const auto denominator = take(body.child(reciprocal ? 0 : 1));
        if (denominator.kind() != Kind::Add) return {};
        auto numerator = weight(reciprocal ? one_ : take(body.child(0)));
        auto low = weight(take(denominator.child(0))), high = weight(take(denominator.child(1)));
        if (!numerator || !low || !high || !is_zero(numerator->log_power) ||
            !is_zero(low->log_power) || !is_zero(high->log_power)) return {};
        const auto order = ordering(low->power, high->power);
        if (!order || !*order || sign(low->coefficient) != 1 || sign(high->coefficient) != 1) return {};
        if (*order > 0) std::swap(low, high);
        // For A+B*x^q, substitution t=B*x^q/A gives Euler's beta integral
        // B(s/q,1-s/q). The two endpoints require 0 < s < q independently.
        const auto q = arithmetic(Kind::Subtract, high->power, low->power);
        const auto s = arithmetic(Kind::Add, arithmetic(Kind::Subtract, numerator->power, low->power), one_);
        const auto gap = arithmetic(Kind::Subtract, q, s);
        const auto left = proof(s, Property::Positive), right = proof(gap, Property::Positive);
        if (left == Verdict::Disproven || right == Verdict::Disproven) return divergent(numerator->coefficient);
        if (left == Verdict::Undetermined) condition(s, Property::Positive);
        if (right == Verdict::Undetermined) condition(gap, Property::Positive);
        const auto z = arithmetic(Kind::Divide, s, q), pi = take(scalar::pi(context()));
        const auto sine = simplified(take(apply(Function::Sin, arithmetic(Kind::Multiply, pi, z), context())));
        auto scale = arithmetic(Kind::Multiply, numerator->coefficient,
            arithmetic(Kind::Power, low->coefficient, arithmetic(Kind::Subtract, z, one_)));
        scale = arithmetic(Kind::Divide, scale, arithmetic(Kind::Power, high->coefficient, z));
        return finish(arithmetic(Kind::Divide, arithmetic(Kind::Multiply, scale, pi),
            arithmetic(Kind::Multiply, q, sine)));
    }
    const Expression *circular_factor(const Expression &value) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.function() == Function::Sin || value.function() == Function::Cos)
            return take(detail::occurs_free(value, variable_, execution_)) ? &value : nullptr;
        if (value.binding_scope()) return nullptr;
        const auto *data = detail::compound(*detail::ExpressionAccess::get(value));
        if (data) for (const auto &child : data->children)
            if (const auto *factor = circular_factor(child)) return factor;
        return nullptr;
    }

    std::optional<Expression> complete_elliptic(const Expression &body, const Expression &lower,
                                               const Expression &upper) {
        if (body.precision() || infinite(lower) || infinite(upper)) return {};
        const bool reciprocal = body.kind() == Kind::Divide && same(take(body.child(0)), one_);
        const auto root = reciprocal ? take(body.child(1)) : body;
        if (root.function() != Function::Sqrt) return {};
        const auto radicand = take(root.child(0));
        const auto *wave = circular_factor(radicand);
        if (!wave) return {};
        const auto angle = take(wave->child(0));
        auto phase = take(algebra::coefficients(angle, variable_, algebra::CoefficientDomain::Rational, context()));
        if (!phase || phase->coefficients.size() != 2 || !phase->conditions.empty()) return {};
        const auto &frequency = phase->coefficients[1];
        if (!detail::number(frequency) || is_zero(frequency)) return {};
        // Each aligned quarter wave contributes E(m) or K(m); a full pair
        // is independent of its starting phase, also for reversed intervals.
        auto length = take(subtract(upper, lower, context()));
        auto quarters = detail::half_pi_multiple(take(multiply(frequency, length, context())), execution_);
        if (!quarters || !quarters->is_integer() || quarters->is_zero()) return {};
        if (take(quarters->trailing_zeros(execution_)) == 0) {
            const auto start = take(substitute(angle, take(rule(variable_, lower, context())), context()));
            auto position = detail::half_pi_multiple(simplified(start), execution_);
            if (!position || !position->is_integer()) return {};
        }
        const auto u = take(detail::fresh_variable("u", {&radicand}, execution_));
        const auto reduced = take(substitute(radicand, take(rule(*wave, u, context())), context()));
        if (take(detail::occurs_free(reduced, variable_, execution_))) return {};
        auto quadratic = take(algebra::coefficients(reduced, u, algebra::CoefficientDomain::Symbolic, context()));
        if (!quadratic || !quadratic->conditions.empty() || quadratic->coefficients.size() != 3) return {};
        const auto &q = quadratic->coefficients;
        if (!is_zero(q[1])) return {};
        const auto known = [&](const Expression &value, Property property) {
            auto answer = take(semantics::query(value, property, context()));
            return answer.verdict() == Verdict::Proven && answer.conditions().empty();
        };
        if (!known(q[0], Property::Positive) || !known(q[2], Property::Real) ||
            !known(arithmetic(Kind::Add, q[0], q[2]), reciprocal ? Property::Positive : Property::Nonnegative))
            return {};
        auto parameter = arithmetic(Kind::Divide, take(negate(q[2], context())), q[0]);
        auto complete = take(apply(reciprocal ? Function::EllipticK : Function::EllipticE, parameter, context()));
        auto scale = arithmetic(Kind::Divide, take(detail::make_number(std::move(*quarters), execution_)), frequency);
        scale = arithmetic(reciprocal ? Kind::Divide : Kind::Multiply, scale, take(apply(Function::Sqrt, q[0], context())));
        return arithmetic(Kind::Multiply, scale, complete);
    }

    Result oriented(const Result &answer, const Expression &lower, const Expression &upper) {
        for (const auto &premise : answer.conditions()) condition(premise);
        const auto order = ordering(lower, upper);
        if (!order) throw Unresolved{};
        return result(*order > 0 ? take(negate(answer.expression(), context())) : answer.expression());
    }
    Result continuous_primitive(const Expression &body, const Expression &lower, const Expression &upper) {
        const IntegrationDomain domain{variable_, lower, upper};
        auto value = zero_;
        if (const auto related = take(integral_detail::integrate_by_relations(body, domain, context())))
            return oriented(*related, lower, upper);
        const auto segments = take(integral_detail::partition_real_integrand(body, domain, context()));
        if (!segments) throw Unresolved{};
        for (const auto &segment : *segments) {
            const IntegrationDomain local{variable_, segment.lower, segment.upper};
            auto integrated = take(integral_detail::integrate_real_segment(body, local, context()));
            if (!integrated && segments->size() > 1)
                integrated = take(integral_detail::integrate_by_relations(body, local, context()));
            if (!integrated) throw Unresolved{};
            for (const auto &premise : integrated->conditions()) condition(premise);
            value = arithmetic(Kind::Add, value, integrated->expression());
        }
        const auto order = ordering(lower, upper);
        if (!order) throw Unresolved{};
        if (*order > 0) value = take(negate(value, context()));
        return result(value);
    }
    void interval_premise(const Condition &premise, const Expression &lower, const Expression &upper) {
        if (take(semantics::detail::condition_occurs_free(premise, variable_, execution_))) {
            const auto proof = take(integral_detail::condition_on_interval(premise, {variable_, lower, upper}, context()));
            if (proof.verdict() != Verdict::Proven) throw Unresolved{};
            for (const auto &outer : proof.conditions()) condition(outer);
        } else {
            condition(premise);
        }
    }
    Result singleton(const Expression &body, const Expression &endpoint) {
        const auto at = take(substitute(body, take(rule(variable_, endpoint, context())), context()));
        require(at, Property::Defined);
        require(at, Property::Real);
        return result(zero_);
    }
    bool same(const Expression &a, const Expression &b) {
        return take(detail::structural_equal(a, b, execution_));
    }
    int compare(const Expression &a, const Expression &b) {
        return take(detail::number(a)->compare(*detail::number(b), execution_));
    }
    bool is_zero(const Expression &value) const {
        const auto *number = detail::number(value);
        return number && number->is_zero();
    }
    bool infinite(const Expression &value) const {
        const auto *number = detail::number(value);
        return number && !number->is_finite();
    }
    Verdict proof(const Expression &value, Property property) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::query(value, property, context()));
        }();
        for (const auto &premise : result.conditions()) condition(premise);
        return result.verdict();
    }
    void require(const Expression &value, Property property) {
        const auto verdict = proof(value, property);
        if (verdict == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "integral domain condition is false"};
        if (verdict == Verdict::Undetermined) condition(value, property);
    }
    void condition(const Expression &value, Property property) {
        condition({value, property, true});
    }
    void condition(const Condition &premise) {
        for (const auto &condition : conditions_) {
            take(execution_.step());
            if (!take(semantics::detail::condition_equal(condition, premise, execution_, false))) continue;
            if (condition.truth != premise.truth) throw Unresolved{};
            return;
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(premise);
    }
    void bound(const Expression &value) {
        if (!infinite(value)) require(value, Property::Real);
    }
    Expression simplified(const Expression &value) {
        const auto result = take(semantics::simplify(value, context()));
        return result.kind() == ResultKind::Value ? result.expression() : value;
    }
    Expression arithmetic(Kind kind, const Expression &a, const Expression &b) {
        if ((kind == Kind::Add || kind == Kind::Subtract) && infinite(a) && infinite(b) &&
            (detail::number(a)->is_negative() == detail::number(b)->is_negative()) == (kind == Kind::Subtract))
            throw Failure{ErrorCode::Domain, "improper integral diverges with opposing one-sided limits"};
        return simplified(take(detail::binary(kind, a, b, execution_)));
    }
    Result result(Expression value) {
        take(detail::measure(value, execution_));
        auto count = detail::ExpressionAccess::get(value)->occurrences;
        for (const auto &condition : conditions_) {
            take(execution_.step());
            take(semantics::detail::measure_condition(condition, execution_, count));
        }
        const auto kind = conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return Access::result(kind, std::move(value), std::move(conditions_));
    }
    std::optional<int> sign(const Expression &value) {
        if (const auto *number = detail::number(value))
            return number->is_zero() ? 0 : number->is_negative() ? -1 : 1;
        if (proof(value, Property::Positive) == Verdict::Proven) return 1;
        if (proof(value, Property::Nonnegative) == Verdict::Disproven) return -1;
        if (proof(value, Property::Nonzero) == Verdict::Disproven) return 0;
        return std::nullopt;
    }
    std::optional<int> ordering(const Expression &a, const Expression &b) {
        if (detail::number(a) && detail::number(b)) return compare(a, b);
        if (infinite(a)) return detail::number(a)->is_negative() ? -1 : 1;
        if (infinite(b)) return detail::number(b)->is_negative() ? 1 : -1;
        auto difference = arithmetic(Kind::Subtract, a, b);
        if (const auto order = sign(difference)) return order;
        const auto expanded = take(algebra::expand(std::move(difference), context()));
        if (expanded.kind() == ResultKind::Value) return sign(expanded.expression());
        return std::nullopt;
    }

    Expression prepare_integrand(const Expression &value, const Expression &lower, const Expression &upper) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.precision() != 0 || value.kind() == Kind::Piecewise) return value;
        if (value.kind() == Kind::Integral) {
            detail::AssumptionScope scope(context(), conditions_);
            const auto integrated = take(calculus::integrate(value, context()));
            if (integrated.kind() == ResultKind::Unevaluated) throw Unresolved{};
            for (const auto &premise : integrated.conditions()) interval_premise(premise, lower, upper);
            return prepare_integrand(integrated.expression(), lower, upper);
        }
        if (value.binding_scope()) return value;
        if (value.function() == Function::Abs && take(detail::occurs_free(value, variable_, execution_))) {
            const auto argument = take(value.child(0));
            const auto real = take(semantics::query(argument, Property::Real, context()));
            if (real.verdict() == Verdict::Proven && real.conditions().empty()) {
                const auto negative = take(relations::relation(RelationOp::Less, argument, zero_, context()));
                return take(piecewise({{take(negate(argument, context())), negative}}, argument, context()));
            }
        }
        const auto *data = detail::compound(*detail::ExpressionAccess::get(value));
        if (!data) return value;
        for (std::size_t i = 0; i < data->children.size(); ++i) {
            auto child = prepare_integrand(data->children[i], lower, upper);
            if (detail::ExpressionAccess::get(child) == detail::ExpressionAccess::get(data->children[i])) continue;
            if (data->children.size() == 1)
                return take(detail::rebuild_structure(value, detail::Children(std::move(child)), execution_));
            if (data->children.size() == 2)
                return take(detail::rebuild_structure(value, i == 0 ?
                    detail::Children(std::move(child), prepare_integrand(data->children[1], lower, upper)) :
                    detail::Children(data->children[0], std::move(child)), execution_));
            std::vector<Expression> children;
            children.reserve(data->children.size());
            for (std::size_t j = 0; j < i; ++j) children.push_back(data->children[j]);
            children.push_back(std::move(child));
            for (++i; i < data->children.size(); ++i)
                children.push_back(prepare_integrand(data->children[i], lower, upper));
            return take(detail::rebuild_structure(value, std::move(children), execution_));
        }
        return value;
    }

    const Expression *first_piecewise(const Expression &value) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.kind() == Kind::Piecewise) return &value;
        if (value.binding_scope()) return nullptr;
        const auto *data = detail::compound(*detail::ExpressionAccess::get(value));
        if (data)
            for (const auto &child : data->children)
                if (const auto *found = first_piecewise(child)) return found;
        return nullptr;
    }

    int endpoint_order(const Expression &left, const Expression &right) {
        const auto order = take(detail::compare_real_values(left, right, execution_));
        if (!order) throw Unresolved{};
        return *order;
    }

    Verdict predicate_near(const Expression &predicate, const Expression &lower) {
        const auto truth = take(detail::predicate_near(predicate,
            {variable_, lower, BindingDomain::Real, LimitDirection::FromAbove}, context()));
        if (truth == Verdict::Undetermined) throw Unresolved{};
        return truth;
    }

    void order_points(std::vector<Expression> &points) {
        std::sort(points.begin(), points.end(), [&](const Expression &a, const Expression &b) {
            return endpoint_order(a, b) < 0;
        });
        points.erase(std::unique(points.begin(), points.end(), [&](const Expression &a, const Expression &b) {
            return endpoint_order(a, b) == 0;
        }), points.end());
    }

    void predicate_roots(const Expression &predicate, const Expression &lower,
        const Expression &upper, std::vector<Expression> &points) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (predicate.kind() == Kind::LogicalNot) {
            predicate_roots(take(predicate.child(0)), lower, upper, points);
            return;
        }
        if (predicate.kind() == Kind::LogicalAnd || predicate.kind() == Kind::LogicalOr ||
            predicate.kind() == Kind::LogicalImplies) {
            const auto left = take(predicate.child(0));
            std::vector<Expression> cuts;
            predicate_roots(left, lower, upper, cuts);
            order_points(cuts);
            // Only after all left-side cuts are known does punctured truth
            // certify reachability throughout each open segment.
            const auto visit = [&](const Expression &start, const Expression &end) {
                const auto truth = predicate_near(left, start);
                const bool reached = predicate.kind() == Kind::LogicalOr ?
                    truth == Verdict::Disproven : truth == Verdict::Proven;
                if (reached) predicate_roots(take(predicate.child(1)), start, end, points);
            };
            const Expression *start = &lower;
            for (const auto &end : cuts) {
                visit(*start, end);
                start = &end;
            }
            visit(*start, upper);
            for (auto &cut : cuts) {
                take(execution_.terms(points.size() + 1));
                points.push_back(std::move(cut));
            }
            return;
        }
        if (!take(detail::occurs_free(predicate, variable_, execution_))) return;
        if (predicate.kind() != Kind::Relation) {
            predicate_near(predicate, lower);
            throw Unresolved{};
        }
        const auto difference = take(detail::make_compound(Kind::Subtract,
            {take(predicate.child(0)), take(predicate.child(1))}, 0, 0, 0, execution_));
        try {
            struct Projection : algebra::polynomial_detail::RationalProjection {
                using RationalProjection::RationalProjection;
                using RationalProjection::holes_;
                using RationalProjection::identical;
            };
            Projection projection(variable_, context());
            auto fraction = projection.input(difference);
            for (const auto &premise : projection.work().premises()) condition(premise);
            const auto append_roots = [&](algebra::polynomial_detail::Coefficients &coefficients) {
                if (coefficients.size() < 2) return;
                auto roots = take(detail::AlgebraicRoot::create_batch(
                    projection.work().square_free(std::move(coefficients)), true, execution_));
                for (auto &root : roots) {
                    if (endpoint_order(lower, root) < 0 && endpoint_order(root, upper) < 0) {
                        take(execution_.terms(points.size() + 1));
                        points.push_back(std::move(root));
                    }
                }
            };
            // Original divisors can disappear from the projected denominator.
            for (auto &hole : projection.holes_)
                if (!projection.identical(hole, fraction.numerator) &&
                    !projection.identical(hole, fraction.denominator))
                    append_roots(hole);
            append_roots(fraction.numerator);
            append_roots(fraction.denominator);
        } catch (const algebra::polynomial_detail::Unsupported &) {
            // A germ can diagnose a reached domain error, but cannot certify
            // the absence of further cuts in an unsupported predicate.
            predicate_near(predicate, lower);
            throw Unresolved{};
        }
    }

    Expression selected_segment(const Expression &body, const Expression &choice,
        std::size_t branch, const Expression &lower, const Expression &upper) {
        if (branch + 1 < choice.child_count() &&
            predicate_near(take(choice.child(branch + 1)), lower) == Verdict::Disproven)
            return piecewise_segment(body, choice, branch + 2, lower, upper);
        const auto replacement = take(choice.child(branch));
        const auto integrand = same(body, choice) ? replacement :
            take(substitute(body, take(rule(choice, replacement, context())), context()));
        auto input = take(integral(integrand, {variable_, lower, upper}, context()));
        const auto integrated = take(integrate(std::move(input), context()));
        if (integrated.kind() == ResultKind::Unevaluated) throw Unresolved{};
        for (const auto &premise : integrated.conditions()) condition(premise);
        return integrated.expression();
    }

    Expression piecewise_segment(const Expression &body, const Expression &choice,
        std::size_t branch, const Expression &lower, const Expression &upper) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (branch >= choice.child_count())
            throw Failure{ErrorCode::Domain, "piecewise has no value on an integration segment"};
        if (branch + 1 == choice.child_count())
            return selected_segment(body, choice, branch, lower, upper);
        std::vector<Expression> points;
        predicate_roots(take(choice.child(branch + 1)), lower, upper, points);
        if (points.empty()) return selected_segment(body, choice, branch, lower, upper);
        order_points(points);
        auto start = lower;
        auto value = zero_;
        for (const auto &end : points) {
            value = arithmetic(Kind::Add, value, selected_segment(body, choice, branch, start, end));
            start = end;
        }
        return arithmetic(Kind::Add, value, selected_segment(body, choice, branch, start, upper));
    }

    void append(Polynomial &terms, Expression exponent, Expression coefficient) {
        coefficient = simplified(coefficient);
        if (is_zero(coefficient)) return;
        for (auto it = terms.begin(); it != terms.end(); ++it) {
            take(execution_.step());
            if (compare(it->exponent, exponent) != 0) continue;
            it->coefficient = arithmetic(Kind::Add, it->coefficient, coefficient);
            if (is_zero(it->coefficient)) terms.erase(it);
            return;
        }
        take(execution_.terms(terms.size() + 1));
        terms.push_back({std::move(exponent), std::move(coefficient)});
    }
    Polynomial product(const Polynomial &a, const Polynomial &b) {
        Polynomial result;
        if (a.empty() || b.empty()) return result;
        if (a.size() > execution_.limits().max_expansion_terms / b.size())
            throw Failure{ErrorCode::ResourceLimit, "integral expansion term budget exhausted"};
        take(execution_.terms(a.size() * b.size()));
        for (const auto &left : a) {
            for (const auto &right : b) {
                take(execution_.step());
                append(result, arithmetic(Kind::Add, left.exponent, right.exponent),
                       arithmetic(Kind::Multiply, left.coefficient, right.coefficient));
            }
        }
        return result;
    }
    Polynomial integer_power(Polynomial base, const Expression &exponent) {
        const auto &number = *detail::number(exponent);
        if (base.empty()) {
            if (number.is_negative() || number.is_zero())
                throw Failure{ErrorCode::Domain, "zero to a nonpositive power in integrand"};
            return {};
        }
        if (base.size() == 1) {
            auto &term = base.front();
            if (number.is_negative() || number.is_zero()) {
                require(term.coefficient, Property::Nonzero);
                variable_holes_ |= !is_zero(term.exponent);
            }
            term.coefficient = arithmetic(Kind::Power, term.coefficient, exponent);
            term.exponent = arithmetic(Kind::Multiply, term.exponent, exponent);
            return base;
        }
        if (number.is_negative()) throw Unresolved{};
        if (number.is_zero()) {
            variable_holes_ = true;
            // A parameterized polynomial may vanish identically. A nonzero
            // coefficient proves that its remaining zeros are isolated.
            auto witness = base.begin();
            for (auto it = base.begin(); it != base.end(); ++it) {
                if (proof(it->coefficient, Property::Nonzero) == Verdict::Proven) {
                    witness = it;
                    break;
                }
            }
            require(witness->coefficient, Property::Nonzero);
            return {{zero_, one_}};
        }
        Polynomial result{{zero_, one_}};
        auto remaining = exponent;
        const auto two = take(integer(2, context()));
        while (!is_zero(remaining)) {
            take(execution_.step());
            auto half = arithmetic(Kind::Divide, remaining, two);
            if (!detail::number(half)->is_integer()) {
                result = product(result, base);
                half = arithmetic(Kind::Divide, arithmetic(Kind::Subtract, remaining, one_), two);
            }
            remaining = std::move(half);
            if (!is_zero(remaining)) base = product(base, base);
        }
        return result;
    }
    Polynomial collect(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.precision() != 0) throw Unresolved{};
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            auto coefficient = simplified(value);
            require(coefficient, Property::Finite);
            if (is_zero(coefficient)) return {};
            return {{zero_, std::move(coefficient)}};
        }
        if (same(value, variable_)) return {{one_, one_}};
        if (value.kind() == Kind::Negate) {
            auto terms = collect(take(value.child(0)));
            for (auto &term : terms) term.coefficient = take(negate(term.coefficient, context()));
            return terms;
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
            auto left = collect(take(value.child(0)));
            auto right = collect(take(value.child(1)));
            for (auto &term : right) {
                if (value.kind() == Kind::Subtract) term.coefficient = take(negate(term.coefficient, context()));
                append(left, std::move(term.exponent), std::move(term.coefficient));
            }
            return left;
        }
        if (value.kind() == Kind::Multiply) {
            auto left = collect(take(value.child(0)));
            auto right = collect(take(value.child(1)));
            return product(left, right);
        }
        if (value.kind() == Kind::Divide) {
            auto left = collect(take(value.child(0)));
            auto right = collect(take(value.child(1)));
            if (right.empty()) throw Failure{ErrorCode::Domain, "zero denominator in integrand"};
            if (right.size() != 1) throw Unresolved{};
            require(right.front().coefficient, Property::Nonzero);
            variable_holes_ |= !is_zero(right.front().exponent);
            for (auto &term : left) {
                term.exponent = arithmetic(Kind::Subtract, term.exponent, right.front().exponent);
                term.coefficient = arithmetic(Kind::Divide, term.coefficient, right.front().coefficient);
            }
            return left;
        }
        if (value.kind() == Kind::Power) {
            const auto base = take(value.child(0));
            const auto exponent = simplified(take(value.child(1)));
            const auto *number = detail::number(exponent);
            if (!number || number->is_approximate() || !number->is_finite()) throw Unresolved{};
            if (same(base, variable_)) {
                variable_holes_ |= number->is_negative() || number->is_zero();
                return {{exponent, one_}};
            }
            // Only integer outer powers distribute over principal powers.
            if (!number->is_integer()) throw Unresolved{};
            return integer_power(collect(base), exponent);
        }
        const auto reduced = simplified(value);
        if (!same(reduced, value)) return collect(reduced);
        throw Unresolved{};
    }

    Expression finite_value(const Polynomial &primitive, const Expression &endpoint) {
        Expression result = zero_;
        for (const auto &term : primitive) {
            take(execution_.step());
            Expression factor = one_;
            if (is_zero(term.exponent)) {
                factor = simplified(take(apply(Function::Ln,
                    take(apply(Function::Abs, endpoint, context())), context())));
            } else {
                factor = arithmetic(Kind::Power, endpoint, term.exponent);
            }
            result = arithmetic(Kind::Add, result, arithmetic(Kind::Multiply, term.coefficient, factor));
        }
        return result;
    }
    Expression endpoint(const Polynomial &primitive, const Expression &value, int side) {
        const bool at_infinity = infinite(value);
        if (!at_infinity && !is_zero(value)) return finite_value(primitive, value);
        const Term *dominant = nullptr;
        for (const auto &term : primitive) {
            take(execution_.step());
            const auto exponent_sign = compare(term.exponent, zero_);
            if (at_infinity ? exponent_sign < 0 : exponent_sign > 0) continue;
            if (!dominant || (at_infinity ? compare(term.exponent, dominant->exponent) > 0 :
                                           compare(term.exponent, dominant->exponent) < 0))
                dominant = &term;
        }
        if (!dominant) return zero_;
        auto coefficient = dominant->coefficient;
        if (is_zero(dominant->exponent)) {
            if (!at_infinity) coefficient = take(negate(coefficient, context()));
        } else if (side < 0) {
            coefficient = arithmetic(Kind::Multiply, coefficient,
                arithmetic(Kind::Power, minus_one_, dominant->exponent));
        }
        const auto direction = sign(coefficient);
        if (!direction || *direction == 0) throw Unresolved{};
        return take(infinity(*direction < 0 ? InfinitySign::Negative : InfinitySign::Positive, context()));
    }
    Expression segment(const Polynomial &primitive, const Expression &lower, const Expression &upper, int side) {
        const auto a = endpoint(primitive, lower, side);
        const auto b = endpoint(primitive, upper, side);
        // Each endpoint is an independent one-sided limit. Opposing improper
        // divergences are Domain, never a Cauchy principal-value cancellation.
        return arithmetic(Kind::Subtract, b, a);
    }

    Execution execution_;
    Expression variable_;
    Expression zero_, one_, minus_one_;
    std::vector<Condition> conditions_;
    bool variable_holes_ = false;
};
const Expression &coordinate(const Expression &input, Execution &execution) {
    take(detail::measure(input, execution));
    if (input.kind() != Kind::Integral)
        throw Failure{ErrorCode::InvalidArgument, "integration requires an Integral expression"};
    const auto *variable = detail::binding_variable(input);
    if (!variable || input.child_count() != 3)
        throw Failure{ErrorCode::InvalidArgument, "invalid Integral expression"};
    return *variable;
}
} // namespace

Outcome<std::optional<Result>> principal_value(Expression input, Context &context) {
    return algebra::polynomial_detail::recognized<Result>([&] {
        Execution execution(context);
        const auto &variable = coordinate(input, execution);
        Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        return Integration(context, variable).principal_value(input);
    });
}

Outcome<std::optional<solve::SolutionRegion>> integral_convergence(
    Expression input, Expression parameter, solve::Conditions &premises, Context &context) {
    return algebra::polynomial_detail::recognized<solve::SolutionRegion>([&] {
        Execution execution(context);
        const auto &variable = coordinate(input, execution);
        take(detail::measure(parameter, execution));
        return Integration(context, variable).convergence(input, parameter, premises);
    });
}

Outcome<Result> integrate(Expression input, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> {
        try {
            Execution execution(context);
            const auto &variable = coordinate(input, execution);
            Recursion recursion(execution);
            if (!recursion) return recursion.error();
            return Integration(context, variable).run(input);
        } catch (const Unresolved &) {
            return Access::result(ResultKind::Unevaluated, std::move(input), {});
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace lmcas::calculus
