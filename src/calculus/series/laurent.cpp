#include <lmcas/expansions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/summation.hpp>

#include "calculus/differentiation_internal.hpp"
#include "calculus/power_log.hpp"
#include "algebra/rational_projection.hpp"
 #include "semantics/real_order.hpp"
#include "internal.hpp"

#include <algorithm>

namespace lmcas::analysis {
namespace {
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::Fraction;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;

class Projection : public algebra::polynomial_detail::RationalProjection {
public:
    Projection(Expression variable, Context &context)
        : RationalProjection(std::move(variable), context, algebra::CoefficientDomain::Symbolic) {}
    Fraction input(const Expression &value) {
        auto result = RationalProjection::input(value);
        if (!work_.conditions().empty()) throw Unsupported{};
        for (const auto &hole : holes_) {
            bool nonzero = false;
            for (const auto &coefficient : hole) {
                work_.step();
                if (!nonzero) {
                    const auto proof = take(semantics::query(coefficient, Property::Nonzero, work_.context()));
                    nonzero = proof.verdict() == Verdict::Proven && proof.conditions().empty();
                }
            }
            if (!nonzero) throw Unsupported{};
        }
        return result;
    }
    bool defined_at_zero() {
        for (const auto &hole : holes_) {
            work_.step();
            if (hole.empty()) return false;
            const auto proof = take(semantics::query(hole.front(), Property::Nonzero, work_.context()));
            if (!proof.conditions().empty() || proof.verdict() == Verdict::Undetermined) throw Unsupported{};
            if (proof.verdict() == Verdict::Disproven) return false;
        }
        return true;
    }
};

struct Regular {
    Expression value;
    bool defined_at_point;
};
struct Meromorphic {
    Expression numerator;
    Expression denominator;
    bool defined_at_point;
};
struct SparseSeries {
    Function function;
    series_detail::Monomial factor;
    series_detail::Monomial argument;
    bool square_root;
};

// x^p log(x)^k L2^j ... exp(phase), L2 = log(-log x), Ln+1 = log(Ln).
// The phase contains only divergent terms of strictly lower exponential height.
struct ScaledTerm;
using Phase = std::shared_ptr<const std::vector<ScaledTerm>>;
struct Scale {
    Expression power;
    std::int64_t logs;
    std::vector<std::int64_t> higher{};
    Phase phase{};
    bool degree_tail = false;
};
struct ScaledTerm {
    Scale scale;
    Expression coefficient;
};
struct LocalSeries {
    std::vector<ScaledTerm> terms;
    // No tail denotes an exact finite sum.
    std::optional<Scale> tail;

    const Scale *leading() const {
        if (!terms.empty()) return &terms.front().scale;
        return tail ? &*tail : nullptr;
    }
};
struct MoreTerms { std::optional<Expression> order; };
struct UnresolvedPhase : Unsupported {};
struct DistinctScales : Unsupported {};

class Expansion {
public:
    Expansion(Expression variable, Expression center, Context &context)
        : execution_(context), variable_(std::move(variable)), center_(std::move(center)),
          polynomial_(variable_, algebra::CoefficientDomain::Symbolic, context),
          zero_(take(integer(0, context))), one_(take(integer(1, context))) {
        take(detail::measure(center_, execution_));
        if (!(center_.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series center must be a scalar"};
        if (take(detail::occurs_free(center_, variable_, execution_)))
            throw Failure{ErrorCode::InvalidArgument, "series center depends on its variable"};
        if (const auto p = center_.number_properties(); p && !p->finite)
            throw Failure{ErrorCode::InvalidArgument, "series center must be finite"};
        polynomial_.exact_tree(center_);
        center_ = normal(center_);
        const auto finite = query(center_, Property::Finite);
        if (finite == Verdict::Disproven)
            throw Failure{ErrorCode::InvalidArgument, "series center must be finite"};
        if (finite == Verdict::Undetermined) {
            polynomial_.storage(1);
            conditions_.push_back({center_, Property::Finite});
        }
    }

    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    std::size_t next(std::size_t n) { return polynomial_.sum(n, 1); }
    Expression index(std::size_t n) { return take(numbers::from_unsigned(n, context())); }
    Expression normal(Expression value) {
        if (value.number_properties()) return value;
        auto result = take(semantics::formal_simplify(value, context()));
        return result.conditions().empty() ? result.expression() : value;
    }
    Expression plus(Expression a, Expression b) { return normal(take(add(std::move(a), std::move(b), context()))); }
    Expression minus(Expression a, Expression b) { return normal(take(subtract(std::move(a), std::move(b), context()))); }
    Expression times(Expression a, Expression b) { return normal(take(multiply(std::move(a), std::move(b), context()))); }
    Expression over(Expression a, Expression b) { return normal(take(divide(std::move(a), std::move(b), context()))); }
    Expression raised(Expression a, Expression b) { return normal(take(power(std::move(a), std::move(b), context()))); }
    Verdict query(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    }
    bool zero(const Expression &value) { return query(value, Property::Nonzero) == Verdict::Disproven; }
    Expression at_zero(const Expression &value) {
        return normal(take(substitute(value, take(rule(variable_, zero_, context())), context())));
    }
    std::size_t valuation(const Coefficients &values, std::size_t required = std::numeric_limits<std::size_t>::max()) {
        std::size_t n = 0;
        while (n < values.size()) {
            step();
            const auto proof = query(values[n], Property::Nonzero);
            if (proof == Verdict::Undetermined) {
                if (n >= required) break;
                throw Unsupported{};
            }
            if (proof == Verdict::Proven) break;
            ++n;
        }
        return n;
    }

    semantics::Result coefficient(Expression value, Expression degree) {
        take(detail::measure(degree, execution_));
        if (!(degree.shape() == Shape{}) || take(detail::occurs_free(degree, variable_, execution_)))
            throw Failure{ErrorCode::InvalidArgument, "invalid series index"};
        polynomial_.exact_tree(degree);
        degree = normal(degree);
        std::size_t negative = 0, positive = 0;
        if (const auto p = degree.number_properties()) {
            if (!p->integer) throw Failure{ErrorCode::InvalidArgument, "series index must be an integer"};
            if (p->signbit && !p->zero) negative = polynomial_.exponent_size(minus(zero_, degree));
            else positive = polynomial_.exponent_size(degree);
        } else {
            if (degree.kind() != Kind::Symbol) throw Unsupported{};
            for (const auto property : {Property::Integer, Property::Nonnegative}) {
                const auto proof = query(degree, property);
                if (proof == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "symbolic series index must be a nonnegative integer"};
                if (proof == Verdict::Undetermined) {
                    polynomial_.storage(next(conditions_.size()));
                    conditions_.push_back({degree, property});
                }
            }
        }
        requested_ = std::move(degree);
        auto result = run(std::move(value), negative, positive, false);
        const auto kind = result.conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(result.value), std::move(result.conditions));
    }

    semantics::Result principal(Expression value) {
        negative_only_ = true;
        auto result = run(std::move(value), 0, 0, true);
        if (result.singularity != LaurentSingularity::Pole) result.value = zero_;
        const auto kind = result.conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(result.value), std::move(result.conditions));
    }

    LaurentExpansion run(Expression value, std::size_t negative_order,
        std::size_t positive_order, bool principal_part) {
        detail::AssumptionScope premises(context(), conditions_);
        take(detail::measure(value, execution_));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series input must be a scalar"};
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            const auto defined = query(value, Property::Defined);
            if (defined == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "undefined series constant"};
            if (defined != Verdict::Proven) throw Unsupported{};
            const auto finite = query(value, Property::Finite);
            if (finite == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "series constant must be finite"};
            if (finite != Verdict::Proven) throw Unsupported{};
            if (requested_) {
                if (!requested_->number_properties()) throw Unsupported{};
                if (negative_order || positive_order) value = zero_;
            }
            return measured({std::move(value), LaurentSingularity::Regular, 0, zero_, {}});
        }
        polynomial_.exact_tree(value);
        const auto distance = minus(variable_, center_);
        // Extract sparse coefficients before projecting powers onto dense
        // polynomials. The multiplier translates the requested window.
        if (requested_ || !principal_part) {
            try {
                const auto local = zero(center_) ? value : centered(value, distance);
                series_detail::Work work(context());
                if (const auto sequence = sparse(local, work)) {
                    if (requested_) return measured({term(*sequence, *requested_),
                        LaurentSingularity::Regular, 0, zero_, {}});
                    if (sequence->argument.exponent.number_properties()->signbit)
                        return measured(essential(*sequence, distance, negative_order, positive_order));
                }
            } catch (const Unsupported &) {}
            if (requested_ && !requested_->number_properties()) {
                const auto local = zero(center_) ? value : centered(value, distance);
                return measured({geometric_coefficient(local, *requested_), LaurentSingularity::Regular, 0, zero_, {}});
            }
        }
        // Structural substitution preserves excluded points in the original graph.
        auto shifted = take(substitute(value,
            take(rule(variable_, plus(variable_, center_), context())), context()));
        try {
            Projection projection(variable_, context());
            auto fraction = projection.input(shifted);
            auto result = rational(std::move(fraction), projection.defined_at_zero(),
                distance, negative_order, positive_order, principal_part);
            return measured(std::move(result));
        } catch (const Unsupported &) {
            // Entire functions are handled only after the complete rational germ.
        }
        // Non-rational regular germs can have no negative coefficients.
        try {
            auto regular = holomorphic(shifted);
            if (requested_) {
                auto result = zero_;
                if (!negative_order) {
                    for (std::size_t k = 0; k < positive_order && !zero(regular.value); ++k) {
                        step();
                        regular.value = differentiated(regular.value);
                    }
                    if (!zero(regular.value))
                        result = over(at_zero(regular.value), take(numbers::factorial(*requested_, context())));
                }
                return measured({std::move(result), LaurentSingularity::Regular, 0, zero_, {}});
            }
            const auto coefficients = taylor(std::move(regular.value), positive_order);
            auto result = polynomial_.evaluated(coefficients, distance);
            return measured({std::move(result), regular.defined_at_point ?
                LaurentSingularity::Regular : LaurentSingularity::Removable, 0, zero_, {}});
        } catch (const Unsupported &) {
            try {
                return measured(meromorphic_series(meromorphic(shifted), distance,
                    negative_order, positive_order, principal_part));
            } catch (const Unsupported &) {
                if (principal_part && !negative_only_) throw;
                if (!negative_only_) {
                    try {
                        return measured(exponential_laurent(shifted, distance, negative_order, positive_order));
                    } catch (const Unsupported &) {}
                }
                disk_ = true;
                return measured(local_laurent(shifted, distance, negative_order, positive_order));
            }
        }
    }

    SeriesExpansion truncated(Expression value, std::size_t order) {
        take(detail::measure(value, execution_));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series input must be a scalar"};
        const bool depends = take(detail::occurs_free(value, variable_, execution_));
        try {
            if (depends && (value.function() == Function::Sqrt || value.function() == Function::Atan ||
                value.kind() == Kind::Power)) {
                polynomial_.exact_tree(value);
                auto base = take(value.child(0));
                if (value.function() == Function::Atan) return arctangent(base, order);
                auto exponent = value.function() == Function::Sqrt ? over(one_, index(2)) : normal(take(value.child(1)));
                if (const auto p = exponent.number_properties(); p && !p->integer)
                    return fractional_power(std::move(base), exponent, order);
            }
            auto germ = run(value, 0, order, true);
            auto tail = raised(variable_, index(next(order)));
            polynomial_.measure_output(tail);
            return {std::move(germ.value), std::move(tail), std::move(germ.conditions)};
        } catch (const Unsupported &) {
            if (!depends) throw;
            polynomial_.exact_tree(value);
            return composite(value, order);
        }
    }

    SeriesExpansion calculus(const Expression &value, std::size_t order, bool integrate) {
        check_germ(value);
        const auto target = index(order);
        auto needed = integrate ? target : plus(target, one_);
        for (;;) {
            auto input = expanded(value, needed);
            LocalSeries result;
            if (integrate) {
                result = primitive(std::move(input), target);
            } else {
                for (const auto &term : input.terms) {
                    auto multiplier = log_derivative(term.scale);
                    auto scale = term.scale;
                    scale.power = minus(scale.power, one_);
                    for (const auto &part : multiplier.terms)
                        insert(result, combined(scale, part.scale), times(part.coefficient, term.coefficient));
                }
                if (input.tail) {
                    auto multiplier = log_derivative(*input.tail);
                    Scale bound{minus(zero_, one_), 0};
                    if (multiplier.leading() && dominance(*multiplier.leading(), {zero_, 0}) < 0)
                        bound = combined(bound, *multiplier.leading());
                    omit(result, combined(*input.tail, bound));
                    if (compare(result.tail->power, target) <= 0 &&
                        compare(input.tail->power, needed) > 0) {
                        needed = plus(needed, minus(plus(target, one_), result.tail->power));
                        continue;
                    }
                }
            }
            auto [sum, tail] = render(std::move(result), order);
            return truncated(std::move(sum), std::move(tail));
        }
    }

    SeriesExpansion inverse(const Expression &value, std::size_t order) {
        check_germ(value);
        auto input = expanded(value, index(next(order)));
        if (input.terms.empty() && input.tail) input = leading(value, false);
        if (!input.leading()) throw Failure{ErrorCode::Domain, "zero series has no inverse"};
        if (input.terms.empty() || !plain(*input.leading())) throw Unsupported{};
        const auto valuation = input.leading()->power;
        if (compare(valuation, zero_) <= 0)
            throw Failure{ErrorCode::Domain, "inverse series requires a vanishing germ"};
        const auto target = times(valuation, index(next(order)));
        if (input.tail && compare(input.tail->power, target) <= 0) input = expanded(value, target);
        auto q = one_;
        for (const auto &term : input.terms) {
            if (!plain(term.scale)) throw Unsupported{};
            const auto parts = take(numbers::rational_parts(term.scale.power, context()));
            q = take(numbers::lcm(q, parts.denominator, context()));
        }
        const auto p = times(valuation, q);
        if (compare(p, one_) || compare(q, one_)) {
            const auto &leading = input.terms.front().coefficient;
            if (query(leading, Property::Positive) == Verdict::Disproven) throw Unsupported{};
            polynomial_.require(leading, Property::Positive);
        }
        // f(t^q)^(1/p) has a linear unit. Revert it in t, then undo
        // both ramifications by raising to q and substituting x^(1/p).
        const auto last = polynomial_.exponent_size(times(p, index(order)));
        const auto count = next(std::max(last, std::size_t{1}));
        auto f = polynomial_.blank(count);
        for (auto &term : input.terms) term.scale.power = times(q, term.scale.power);
        if (input.tail) input.tail->power = times(q, input.tail->power);
        auto linear = local_power(std::move(input), over(one_, p), index(count));
        if (linear.tail && compare(linear.tail->power, index(last)) <= 0) throw Unsupported{};
        for (const auto &term : linear.terms) {
            if (compare(term.scale.power, index(count)) >= 0) break;
            f[polynomial_.exponent_size(term.scale.power)] = term.coefficient;
        }
        auto inverse = take(revert_series(f, count, context()));
        for (auto &condition : inverse.conditions) polynomial_.append(std::move(condition));
        LocalSeries local_inverse;
        for (std::size_t j = 1; j < inverse.coefficients.size(); ++j)
            insert(local_inverse, {index(j), 0}, std::move(inverse.coefficients[j]));
        auto result = local_power(std::move(local_inverse), q, index(last));
        auto sum = zero_;
        for (const auto &term : result.terms) {
            if (compare(term.scale.power, index(last)) > 0) break;
            sum = plus(sum, times(term.coefficient, raised(variable_, over(term.scale.power, p))));
        }
        return truncated(std::move(sum), raised(variable_, over(index(next(last)), p)));
    }

    semantics::Result comparison(const Expression &left, const Expression &right) {
        check_germ(left);
        check_germ(right);
        const auto [a, b, powers] = heads(left, right);
        if (!b.leading()) throw Failure{ErrorCode::Domain, "cannot compare against the zero germ"};
        if (b.terms.empty()) throw Unsupported{};
        polynomial_.require(b.terms.front().coefficient, Property::Nonzero);
        if (!a.leading()) return scalar(minus(zero_, one_));
        const auto cmp = powers ? powers : dominance(magnitude(*a.leading()), magnitude(*b.leading()));
        if (cmp <= 0) {
            if (a.terms.empty()) throw Unsupported{};
            polynomial_.require(a.terms.front().coefficient, Property::Nonzero);
        }
        return scalar(take(integer(-cmp, context())));
    }

    semantics::Result limit(const Expression &value) {
        check_germ(value);
        const auto [result, unit, powers] = heads(value, one_, true);
        if (!result.leading()) return scalar(zero_);
        const auto cmp = powers ? powers : dominance(*result.leading(), *unit.leading());
        if (cmp > 0) return scalar(zero_);
        if (result.terms.empty()) throw Unsupported{};
        const auto &first = result.terms.front();
        if (cmp == 0) return scalar(first.coefficient);
        if (!real_phase(first.scale.phase)) throw Unsupported{};
        return scalar(take(infinity(sign(first) > 0 ? InfinitySign::Positive : InfinitySign::Negative, context())));
    }

    std::vector<detail::IntegralOrder> orders(const Expression &density) {
        check_germ(density);
        const auto head = heads(density, one_, false, true);
        if (!polynomial_.premises().empty()) throw Unsupported{};
        if (head.powers > 0) return {};
        if (head.powers < 0) {
            if (head.left.terms.empty() ||
                query(head.left.terms.front().coefficient, Property::Nonzero) != Verdict::Proven)
                throw Unsupported{};
            return {{one_, {minus(zero_, one_)}}};
        }
        std::vector<detail::IntegralOrder> result;
        for (const auto &term : head.left.terms) {
            auto rates = integral_rates(term.scale);
            if (query(rates.front(), Property::Positive) == Verdict::Proven) break;
            take(execution_.terms(next(result.size())));
            result.push_back({term.coefficient, std::move(rates)});
            if (query(term.coefficient, Property::Nonzero) == Verdict::Proven) break;
        }
        return result;
    }

private:
    void check_germ(const Expression &value) {
        take(detail::measure(value, execution_));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series input must be a scalar"};
        polynomial_.exact_tree(value);
    }
    semantics::Result scalar(Expression result) {
        polynomial_.measure_output(result);
        auto conditions = polynomial_.conditions();
        const auto kind = conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(result), std::move(conditions));
    }

    LaurentExpansion measured(LaurentExpansion result) {
        polynomial_.measure_output(result.value);
        if (!requested_) polynomial_.measure_output(result.residue);
        for (const auto &condition : conditions_) polynomial_.measure_output(condition);
        auto conditions = polynomial_.conditions();
        for (auto &condition : conditions) {
            polynomial_.storage(next(conditions_.size()));
            conditions_.push_back(std::move(condition));
        }
        result.conditions = std::move(conditions_);
        return result;
    }

    SeriesExpansion truncated(Expression value, Expression remainder) {
        polynomial_.measure_output(value);
        polynomial_.measure_output(remainder);
        auto conditions = polynomial_.conditions();
        return {std::move(value), std::move(remainder), std::move(conditions)};
    }

    std::size_t floor_order(const Expression &nonnegative) {
        const auto parts = take(numbers::rational_parts(nonnegative, context()));
        const auto divided = take(numbers::divmod(parts.numerator, parts.denominator, context()));
        return polynomial_.exponent_size(divided.quotient);
    }

    SeriesExpansion fractional_power(Expression base, const Expression &power, std::size_t order) {
        auto unit = holomorphic(base).value;
        std::size_t v = 0;
        for (;;) {
            step();
            const auto leading = at_zero(unit);
            if (query(leading, Property::PrincipalLogInterior) == Verdict::Proven ||
                (query(leading, Property::Negative) == Verdict::Proven && real_path(base))) break;
            if (!zero(leading)) throw Unsupported{};
            if (zero(unit)) {
                if (power.number_properties()->signbit)
                    throw Failure{ErrorCode::Domain, "zero series divisor"};
                return truncated(zero_, raised(variable_, index(next(order))));
            }
            unit = differentiated(unit);
            v = next(v);
        }
        // With f=t^v*u, expand the selected branch by u*y'=p*u'*y.
        const auto start = times(index(v), power);
        const auto span = minus(index(order), start);
        if (span.number_properties()->signbit && !zero(span)) return truncated(zero_, raised(variable_, start));
        const auto last = floor_order(span);
        const auto u = taylor(std::move(unit), last, v);
        auto y = polynomial_.blank(next(last));
        y.front() = raised(u.front(), power);
        const auto factor = plus(one_, power);
        for (std::size_t n = 1; n <= last; ++n) {
            const auto degree = index(n);
            auto sum = zero_;
            for (std::size_t k = 1; k <= n && k < u.size(); ++k) {
                step();
                if (zero(u[k]) || zero(y[n - k])) continue;
                const auto weight = minus(times(factor, index(k)), degree);
                sum = plus(sum, times(weight, times(u[k], y[n - k])));
            }
            y[n] = over(sum, times(degree, u.front()));
        }
        auto value = polynomial_.evaluated(y, variable_);
        if (!zero(start)) value = times(raised(variable_, start), value);
        return truncated(std::move(value), raised(variable_, plus(start, index(next(last)))));
    }

     int compare(const Expression &a, const Expression &b) {
         if (a.number_properties() && b.number_properties()) return take(numeric_compare(a, b, context()));
         if (const auto order = take(detail::compare_real_values(a, b, execution_))) return *order;
         throw DistinctScales{};
     }

    std::int64_t log_degree(std::int64_t degree, std::size_t n) {
        const auto size = polynomial_.product(static_cast<std::size_t>(degree < 0 ? -degree : degree), n);
        if (size > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()))
            throw Failure{ErrorCode::ResourceLimit, "series logarithm degree overflow"};
        const auto result = static_cast<std::int64_t>(size);
        return degree < 0 ? -result : result;
    }

    std::int64_t log_sum(std::int64_t a, std::int64_t b) {
        constexpr auto max = std::numeric_limits<std::int64_t>::max();
        if ((b > 0 && a > max - b) || (b < 0 && a < -max - b))
            throw Failure{ErrorCode::ResourceLimit, "series logarithm degree overflow"};
        return a + b;
    }

    static bool plain(const Scale &s) { return !s.phase && !s.logs && s.higher.empty(); }
    static std::int64_t log_at(const Scale &s, std::size_t level) {
        return !level ? s.logs : level <= s.higher.size() ? s.higher[level - 1] : 0;
    }
    void add_log(Scale &s, std::size_t level, std::int64_t change) {
        if (!level) {
            s.logs = log_sum(s.logs, change);
            return;
        }
        if (level > s.higher.size()) {
            polynomial_.storage(level);
            s.higher.resize(level);
        }
        auto &degree = s.higher[level - 1];
        degree = log_sum(degree, change);
        while (!s.higher.empty() && !s.higher.back()) s.higher.pop_back();
    }

    void add_phase(LocalSeries &sum, const Phase &phase, const Expression &factor) {
        if (phase)
            for (const auto &term : *phase) insert(sum, term.scale, times(factor, term.coefficient));
    }
    Phase phase_of(LocalSeries phase) {
        if (phase.terms.empty()) return {};
        take(execution_.nodes(1));
        return std::make_shared<const std::vector<ScaledTerm>>(std::move(phase.terms));
    }
    Scale combined(const Scale &x, const Scale &y, bool divide = false) {
        Scale result = x;
        result.degree_tail = x.degree_tail || y.degree_tail;
        result.power = divide ? minus(x.power, y.power) : plus(x.power, y.power);
        for (std::size_t j = 0; j <= y.higher.size(); ++j)
            add_log(result, j, divide ? -log_at(y, j) : log_at(y, j));
        if (y.phase) {
            if (!x.phase && !divide) result.phase = y.phase;
            else if (x.phase == y.phase && divide) result.phase.reset();
            else {
                LocalSeries phase;
                add_phase(phase, x.phase, one_);
                add_phase(phase, y.phase, divide ? minus(zero_, one_) : one_);
                result.phase = phase_of(std::move(phase));
            }
        }
        return result;
    }
    void add_log_scale(LocalSeries &sum, const Scale &s, const Expression &factor) {
        add_phase(sum, s.phase, factor);
        if (!zero(s.power)) insert(sum, {zero_, 1}, times(s.power, factor));
        for (std::size_t j = 0; j <= s.higher.size(); ++j) {
            if (!log_at(s, j)) continue;
            Scale next_log{zero_, 0};
            add_log(next_log, next(j), 1);
            insert(sum, std::move(next_log), times(take(integer(log_at(s, j), context())), factor));
        }
    }
    // At a critical exponent substitute u = -ln(t), then ln(u), etc.
    // Each Jacobian adds the next logarithm to log |density|. Stop once
    // the Jacobian is slower than every remaining term of that logarithm.
    std::vector<Expression> integral_rates(const Scale &scale) {
        if (!real_phase(scale.phase)) throw Unsupported{};
        LocalSeries log;
        add_log_scale(log, scale, one_);
        for (std::size_t level = 0;; level = next(level)) {
            Scale jacobian{zero_, 0};
            add_log(jacobian, level, 1);
            const bool last = log.terms.empty() || dominance(jacobian, log.terms.back().scale) > 0;
            insert(log, std::move(jacobian), one_);
            if (last) break;
        }
        std::vector<Expression> rates;
        for (const auto &term : log.terms) {
            auto rate = term.scale.logs % 2 ? term.coefficient : minus(zero_, term.coefficient);
            if (query(rate, Property::Real) != Verdict::Proven) throw Unsupported{};
            rates.push_back(std::move(rate));
            if (query(rates.back(), Property::Nonzero) == Verdict::Proven) break;
        }
        return rates;
    }

    int sign(const ScaledTerm &term) {
        const auto parity = term.scale.logs % 2 ? -1 : 1;
        if (query(term.coefficient, Property::Positive) == Verdict::Proven) return parity;
        if (query(term.coefficient, Property::Negative) == Verdict::Proven) return -parity;
         if (query(term.coefficient, Property::Real) == Verdict::Proven) {
             const int order = compare(term.coefficient, zero_);
             if (order) return parity * order;
         }
        throw DistinctScales{};
    }

    // Negative means a comes first (dominates b). For different exponential
    // heights compare log |a/b|; exact cancellation descends to the next term.
    int dominance(const Scale &a, const Scale &b) {
        if (a.phase == b.phase) {
            if (const int cmp = compare(a.power, b.power)) return cmp;
            for (std::size_t j = 0; j <= std::max(a.higher.size(), b.higher.size()); ++j) {
                const auto p = log_at(a, j), q = log_at(b, j);
                if (p != q) return p > q ? -1 : 1;
            }
            return 0;
        }
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        LocalSeries difference;
        add_log_scale(difference, a, one_);
        add_log_scale(difference, b, minus(zero_, one_));
        if (difference.terms.empty()) return 0;
        const auto &lead = difference.terms.front();
        if (!real_phase(lead.scale.phase)) throw DistinctScales{};
        return -sign(lead);
    }
    bool real_phase(const Phase &phase) {
        if (phase) for (const auto &term : *phase) {
            step();
            if (query(term.coefficient, Property::Real) != Verdict::Proven || !real_phase(term.scale.phase))
                return false;
        }
        return true;
    }
    // Euler logarithmic derivative x*s'/s. A phase contributes x*phase',
    // recursively, without taking a principal logarithm of exp(phase).
    LocalSeries log_derivative(const Scale &s) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        auto result = constant(s.power);
        if (s.logs || !s.higher.empty()) {
            Scale reciprocal{zero_, 0};
            for (std::size_t level = 0; level <= s.higher.size(); ++level) {
                add_log(reciprocal, level, -1);
                if (const auto k = log_at(s, level)) insert(result, reciprocal, take(integer(k, context())));
            }
        }
        if (s.phase) for (const auto &term : *s.phase) {
            auto multiplier = log_derivative(term.scale);
            for (const auto &part : multiplier.terms)
                insert(result, combined(term.scale, part.scale), times(part.coefficient, term.coefficient));
        }
        return result;
    }

    Scale magnitude(Scale s) {
        if (real_phase(s.phase)) return s;
        LocalSeries phase;
        for (const auto &term : *s.phase) {
            if (!real_phase(term.scale.phase)) throw Unsupported{};
            insert(phase, term.scale, call(Function::RealPart, term.coefficient));
        }
        s.phase = phase_of(std::move(phase));
        return s;
    }

    // Invert x*d/dx on a leading monomial. At resonance the first
    // non-reciprocal log determines the next primitive in the log tower.
    ScaledTerm primitive_lead(Scale s) {
        s.power = plus(s.power, one_);
        auto multiplier = log_derivative(s);
        if (multiplier.leading() && dominance(*multiplier.leading(), {zero_, 0}) <= 0) {
            const auto &lead = multiplier.terms.front();
            polynomial_.require(lead.coefficient, Property::Nonzero);
            return {combined(s, lead.scale, true), over(one_, lead.coefficient)};
        }
        if (s.phase) {
            if (!multiplier.leading()) throw Unsupported{};
            auto candidate = combined(s, *multiplier.leading(), true);
            auto derivative = log_derivative(candidate);
            if (!derivative.leading() || dominance(*derivative.leading(), *multiplier.leading()))
                throw Unsupported{};
            const auto &coefficient = derivative.terms.front().coefficient;
            polynomial_.require(coefficient, Property::Nonzero);
            return {std::move(candidate), over(one_, coefficient)};
        }
        for (std::size_t level = 0;; level = next(level)) {
            add_log(s, level, 1);
            if (const auto exponent = log_at(s, level))
                return {std::move(s), over(one_, take(integer(exponent, context())))};
        }
    }

    LocalSeries primitive(LocalSeries input, const Expression &target) {
        LocalSeries result;
        if (input.tail) omit(result, primitive_lead(*input.tail).scale);
        const auto depth = floor_order(target);
        while (!input.terms.empty()) {
            step();
            const auto term = input.terms.front();
            auto lead = primitive_lead(term.scale);
            if (compare(lead.scale.power, target) > 0) {
                omit(result, std::move(lead.scale));
                break;
            }
            if (result.tail && dominance(lead.scale, *result.tail) >= 0) break;
            if (!result.terms.empty() && result.terms.size() > depth &&
                !compare(lead.scale.power, result.terms.back().scale.power) &&
                (lead.scale.logs < 0 || !lead.scale.higher.empty() ||
                    combined(lead.scale, result.terms.back().scale, true).phase)) {
                omit(result, std::move(lead.scale));
                break;
            }
            lead.coefficient = times(lead.coefficient, term.coefficient);
            auto derivative = log_derivative(lead.scale);
            insert(result, lead.scale, lead.coefficient);
            lead.scale.power = minus(lead.scale.power, one_);
            // Cancel the leading derivative structurally, not by simplifying
            // symbolic ratios. The rest is the integration-by-parts residual.
            if (!derivative.leading() ||
                dominance(combined(lead.scale, *derivative.leading()), term.scale)) throw Unsupported{};
            input.terms.erase(input.terms.begin());
            for (std::size_t j = 1; j < derivative.terms.size(); ++j) {
                const auto &part = derivative.terms[j];
                insert(input, combined(lead.scale, part.scale),
                    minus(zero_, times(lead.coefficient, part.coefficient)));
            }
        }
        return result;
    }

    void omit(LocalSeries &result, Scale scale) {
        if (result.tail && dominance(*result.tail, scale) <= 0) return;
        while (!result.terms.empty() && dominance(result.terms.back().scale, scale) >= 0)
            result.terms.pop_back();
        result.tail = std::move(scale);
    }

    void insert(LocalSeries &result, Scale scale, Expression coefficient) {
        step();
        if (zero(coefficient)) return;
        if (result.tail && dominance(scale, *result.tail) >= 0) return;
        auto &terms = result.terms;
        const auto pos = std::lower_bound(terms.begin(), terms.end(), scale,
            [&](const ScaledTerm &term, const Scale &key) {
                return dominance(term.scale, key) < 0;
            });
        if (pos != terms.end() && !dominance(pos->scale, scale)) {
            pos->coefficient = plus(pos->coefficient, coefficient);
            if (zero(pos->coefficient)) terms.erase(pos);
        } else {
            take(execution_.terms(next(terms.size())));
            take(execution_.nodes(1));
            terms.insert(pos, {std::move(scale), std::move(coefficient)});
        }
    }

    LocalSeries constant(Expression value) {
        LocalSeries result;
        insert(result, {zero_, 0}, std::move(value));
        return result;
    }

    void accumulate(LocalSeries &result, const LocalSeries &input, const Expression &factor) {
        if (zero(factor) || !input.leading()) return;
        if (input.tail) omit(result, *input.tail);
        for (const auto &term : input.terms)
            insert(result, term.scale, times(factor, term.coefficient));
    }

    LocalSeries product(const LocalSeries &a, const LocalSeries &b, const Expression &limit) {
        LocalSeries result;
        const auto *first = a.leading(), *second = b.leading();
        if (!first || !second) return result;
        if (a.tail) omit(result, combined(*a.tail, *second));
        if (b.tail) omit(result, combined(*first, *b.tail));
        // Keep the leading power even above the window: a logarithm or
        // reciprocal can bring it back to a nonpositive degree.
        auto bound = plus(first->power, second->power);
         if (bound.number_properties() && compare(bound, limit) < 0) bound = limit;
        for (const auto &x : a.terms) {
            for (const auto &y : b.terms) {
                auto scale = combined(x.scale, y.scale);
                if (result.tail && dominance(*result.tail, scale) <= 0) break;
                 if (!scale.phase && scale.power.number_properties() && bound.number_properties() &&
                     compare(scale.power, bound) > 0) {
                    omit(result, std::move(scale));
                    break;
                }
                insert(result, std::move(scale), times(x.coefficient, y.coefficient));
            }
        }
        return result;
    }

    template<class Coefficient>
    LocalSeries compose(const LocalSeries &argument, const Expression &limit, Coefficient coefficient) {
        const auto *first = argument.leading();
        if (first && dominance(*first, {zero_, 0}) <= 0) {
            if (argument.terms.empty()) throw MoreTerms{first->power};
            throw Unsupported{};
        }
        auto result = constant(coefficient(0));
        if (!first) return result;
         // For a non-rational MRV exponent truncate by Taylor degree, not
         // by rounding a ratio of incomparable or nearly equal powers.
         const bool degree = first->phase || !first->power.number_properties() || zero(first->power);
         const auto last = degree ? floor_order(limit) : floor_order(over(limit, first->power));
        take(execution_.terms(next(last)));
        auto power = constant(one_);
        for (std::size_t k = 1;; k = next(k)) {
            step();
            const auto c = coefficient(k);
            // A vanishing outer function may supply the leading term of
            // a later quotient even when the requested order is zero.
            if (k <= last || !result.leading()) {
                power = product(power, argument, limit);
                accumulate(result, power, c);
            } else if (!zero(c)) {
                auto omitted = *first;
                 omitted.degree_tail = degree;
                omitted.power = times(index(k), first->power);
                omitted.logs = log_degree(first->logs, k);
                for (auto &degree : omitted.higher) degree = log_degree(degree, k);
                if (first->phase) {
                    LocalSeries phase;
                    add_phase(phase, first->phase, index(k));
                    omitted.phase = phase_of(std::move(phase));
                }
                omit(result, std::move(omitted));
                return result;
            }
        }
    }

    // Write the germ as c*x^v*ln(x)^m*(1+u), with u tending to zero.
    ScaledTerm unit(LocalSeries &input, Property required) {
        if (input.terms.empty()) {
            if (input.tail) throw MoreTerms{input.tail->power};
            throw Failure{ErrorCode::Domain, "zero series divisor"};
        }
        auto first = input.terms.front();
        if (required == Property::PrincipalLogInterior) {
            if ((disk_ && (!plain(first.scale) || !zero(first.scale.power))) ||
                !real_phase(first.scale.phase)) throw Unsupported{};
        }
        auto leading = first.coefficient;
        if (required == Property::PrincipalLogInterior && first.scale.logs % 2)
            leading = minus(zero_, leading);
        const auto proof = query(leading, required);
        if (proof == Verdict::Disproven) throw Unsupported{};
        if (proof == Verdict::Undetermined) polynomial_.require(leading, required);
        input.terms.erase(input.terms.begin());
        for (auto &term : input.terms) {
            term.scale = combined(term.scale, first.scale, true);
            term.coefficient = over(term.coefficient, first.coefficient);
        }
        if (input.tail) *input.tail = combined(*input.tail, first.scale, true);
        first.coefficient = std::move(leading);
        return first;
    }

    LocalSeries logarithm(LocalSeries input, const Expression &limit) {
        const auto first = unit(input, Property::PrincipalLogInterior);
        auto result = compose(input, limit, [&](std::size_t k) {
            if (!k) return zero_;
            return over(k % 2 ? one_ : minus(zero_, one_), index(k));
        });
        insert(result, {zero_, 0}, normal(take(apply(Function::Ln, first.coefficient, context()))));
        if (log_variable_) {
            if (!plain(first.scale)) throw Unsupported{};
            insert(result, {zero_, 0}, times(first.scale.power, *log_variable_));
        } else add_log_scale(result, first.scale, one_);
        return result;
    }

    bool real_path(const Expression &value) {
        const std::vector<semantics::Condition> positive{{variable_, Property::Positive}};
        detail::AssumptionScope scope(context(), positive);
        return query(value, Property::Real) == Verdict::Proven;
    }

    // On the cut the first nonreal correction determines the bank. Real
    // displayed terms alone do not certify the sign of an unknown tail.
    bool lower_bank(const LocalSeries &base, const Expression &source) {
        if (real_path(source)) return false;
        for (std::size_t j = 1; j < base.terms.size(); ++j) {
            const auto &term = base.terms[j];
            if (!real_phase(term.scale.phase)) throw Unsupported{};
            auto imag = normal(take(apply(Function::ImagPart, term.coefficient, context())));
            if (zero(imag)) continue;
            if (query(imag, Property::Positive) == Verdict::Proven) return term.scale.logs % 2 != 0;
            if (query(imag, Property::Negative) == Verdict::Proven) return term.scale.logs % 2 == 0;
            throw Unsupported{};
        }
        if (base.tail) throw Unsupported{};
        return false;
    }

    LocalSeries local_power(LocalSeries base, const Expression &p, const Expression &limit,
        const Expression *source = nullptr) {
        const auto properties = *p.number_properties();
        if (properties.integer && !properties.signbit && !properties.zero) {
            auto n = polynomial_.exponent_size(p);
            auto result = constant(one_);
            while (n) {
                if (n & 1) result = product(result, base, limit);
                n >>= 1;
                if (n) base = product(base, base, limit);
            }
            return result;
        }
        if (!base.leading() && !properties.signbit && !properties.zero) return {};
        bool below = false;
        auto required = Property::Nonzero;
        if (!properties.integer) {
            if (!base.terms.empty() && !plain(base.terms.front().scale)) {
                if (disk_) throw Unsupported{};
                auto log = logarithm(std::move(base), limit);
                for (auto &term : log.terms) term.coefficient = times(term.coefficient, p);
                return analytic(Function::Exp, std::move(log), limit);
            }
            if (!disk_ && path_ != Path::Density && source && !base.terms.empty() &&
                query(base.terms.front().coefficient, Property::Negative) == Verdict::Proven) {
                below = lower_bank(base, *source);
            } else required = Property::PrincipalLogInterior;
        }
        const auto first = unit(base, required);
        if (disk_ && properties.integer && compare(first.scale.power, zero_) > 0) punctured_ = true;
        if (properties.zero) return constant(one_);
        auto c = raised(first.coefficient, p);
        if (below) c = normal(take(apply(Function::Conjugate, c, context())));
        auto result = compose(base, limit, [&](std::size_t k) {
            if (k) c = over(times(c, minus(p, index(k - 1))), index(k));
            return c;
        });
        Scale offset{times(first.scale.power, p), 0};
        if (!plain(first.scale)) {
            const auto degree = polynomial_.exponent_size(minus(zero_, p));
            offset.logs = log_degree(-first.scale.logs, degree);
            for (const auto power : first.scale.higher) offset.higher.push_back(log_degree(-power, degree));
            LocalSeries phase;
            add_phase(phase, first.scale.phase, p);
            offset.phase = phase_of(std::move(phase));
        }
        auto shift = [&](Scale &scale) { scale = combined(scale, offset); };
        for (auto &term : result.terms) shift(term.scale);
        if (result.tail) shift(*result.tail);
        return result;
    }

    LocalSeries analytic(Function function, LocalSeries argument, const Expression &limit) {
        Scale offset{zero_, 0};
        auto center = zero_;
        auto &terms = argument.terms;
        const bool exponential = function == Function::Exp || function == Function::Expm1;
        LocalSeries phase;
        if (exponential) {
            // Only the small part admits a Taylor expansion. Keep the
            // divergent part intact, except for a rational multiple of ln x.
            auto end = terms.begin();
            for (; end != terms.end(); ++end) {
                const auto &s = end->scale;
                if (dominance(s, {zero_, 0}) >= 0) break;
                if (disk_) throw Unsupported{};
                if (!s.phase && zero(s.power) && s.logs == 1 && s.higher.empty() &&
                    end->coefficient.number_properties()) offset.power = end->coefficient;
                else if (!s.phase && zero(s.power) && !s.logs && !s.higher.empty() &&
                    s.higher.back() == 1 && std::count(s.higher.begin(), s.higher.end(), 0) ==
                        static_cast<std::ptrdiff_t>(s.higher.size() - 1) &&
                    end->coefficient.number_properties() && end->coefficient.number_properties()->integer) {
                    const auto n = take(numbers::to_int64(end->coefficient, context()));
                    if (!n || *n == std::numeric_limits<std::int64_t>::min())
                        throw Failure{ErrorCode::ResourceLimit, "series logarithm degree overflow"};
                    add_log(offset, s.higher.size() - 1, *n);
                } else insert(phase, s, end->coefficient);
            }
            terms.erase(terms.begin(), end);
        }
        if (!terms.empty() && zero(terms.front().scale.power) && plain(terms.front().scale)) {
            center = terms.front().coefficient;
            terms.erase(terms.begin());
        }
        if (exponential) {
            if (argument.tail && (argument.tail->phase || argument.tail->degree_tail) &&
                dominance(*argument.tail, {zero_, 0}) <= 0) {
                if (!argument.tail->phase && zero(argument.tail->power) && argument.tail->higher.empty())
                    throw MoreTerms{};
                throw UnresolvedPhase{};
            }
            offset.phase = phase_of(std::move(phase));
            const bool vanishing = function == Function::Expm1 && plain(offset) && zero(offset.power) && zero(center);
            auto c = normal(take(apply(Function::Exp, center, context())));
            auto result = compose(argument, limit, [&](std::size_t k) {
                if (!k && vanishing) return zero_;
                if (k) c = over(c, index(k));
                return c;
            });
            if (offset.logs % 2) for (auto &term : result.terms)
                term.coefficient = minus(zero_, term.coefficient);
            if (offset.phase || !plain(offset) || !zero(offset.power)) {
                for (auto &term : result.terms) term.scale = combined(term.scale, offset);
                if (result.tail) *result.tail = combined(*result.tail, offset);
            }
            if (function == Function::Expm1 && !vanishing) insert(result, {zero_, 0}, minus(zero_, one_));
            return result;
        }
        // For the circular and hyperbolic pairs f'' = ±f. The center
        // can be a slow germ, constant only in the current coordinate.
        const bool circular = function == Function::Sin || function == Function::Cos;
        const bool sine = function == Function::Sin || function == Function::Sinh;
        auto derivative = call(function, center);
        auto following = call(circular ? (sine ? Function::Cos : Function::Sin) :
            (sine ? Function::Cosh : Function::Sinh), center);
        if (function == Function::Cos) following = minus(zero_, following);
        auto factorial = one_;
        return compose(argument, limit, [&](std::size_t k) {
            if (k) {
                std::swap(derivative, following);
                if (circular) following = minus(zero_, following);
                factorial = times(factorial, index(k));
            }
            return over(derivative, factorial);
        });
    }

    Expression call(Function function, const Expression &z) {
        return normal(take(apply(function, z, context())));
    }

    void interior(const Expression &point) {
        const auto proof = query(point, Property::PrincipalLogInterior);
        if (proof == Verdict::Disproven) throw Unsupported{};
        if (proof != Verdict::Proven) polynomial_.require(point, Property::PrincipalLogInterior);
    }

    Expression remove_center(LocalSeries &argument) {
        if (argument.terms.empty() || !plain(argument.terms.front().scale) ||
            !zero(argument.terms.front().scale.power)) return zero_;
        auto point = argument.terms.front().coefficient;
        argument.terms.erase(argument.terms.begin());
        return point;
    }

    LocalSeries lambert(Function function, LocalSeries argument, const Expression &center,
        const Expression &source, const Expression &limit) {
        const bool lower = function == Function::LambertWMinusOne;
        const auto edge = call(Function::Exp, minus(zero_, one_));
        const auto distance = plus(center, edge);
        if (zero(distance)) {
            if (disk_ || (lower && !real_path(source))) throw Unsupported{};
            const auto scale = over(index(2), edge);
            for (auto &term : argument.terms) term.coefficient = times(scale, term.coefficient);
            if (argument.terms.empty()) {
                if (argument.tail) throw MoreTerms{};
                return constant(minus(zero_, one_));
            }
            if (lower && sign(argument.terms.front()) < 0) throw Unsupported{};
            auto root = local_power(std::move(argument), over(one_, index(2)), limit, &source);
            if (lower) for (auto &term : root.terms) term.coefficient = minus(zero_, term.coefficient);
            // u=1+W, p=sqrt(2(1+ez)): (p^2/2-1)u u'=p(u-1).
            Coefficients u;
            auto convolution = [&](std::size_t n, std::size_t first) {
                auto sum = zero_;
                for (std::size_t j = first; j <= n - first; ++j) {
                    step();
                    sum = plus(sum, times(u[j], u[n - j]));
                }
                return sum;
            };
            return compose(root, limit, [&](std::size_t k) {
                take(execution_.terms(next(k)));
                take(execution_.nodes(1));
                if (k <= 1) u.push_back(k ? one_ : minus(zero_, one_));
                else {
                    const auto previous = times(index(k - 1), convolution(k - 1, 1));
                    const auto a = over(minus(over(previous, index(4)), u[k - 1]), index(next(k)));
                    u.push_back(minus(a, over(convolution(next(k), 2), index(2))));
                }
                return u.back();
            });
        }
        if (lower) {
            if (zero(center)) throw Unsupported{};
            if (query(center, Property::Real) != Verdict::Disproven &&
                (disk_ || !real_path(source) || query(center, Property::Negative) != Verdict::Proven ||
                    query(distance, Property::Positive) != Verdict::Proven)) throw Unsupported{};
        } else if (query(center, Property::Real) != Verdict::Disproven &&
            query(center, Property::Positive) != Verdict::Proven) interior(distance);
        polynomial_.require(center, Property::Nonzero);
        const auto w = call(function, center);
        // Expand z(1+W)W'=W on the chosen sheet.
        Coefficients coefficients;
        const auto unit = plus(one_, w);
        auto quadratic = [&](std::size_t k) {
            auto sum = zero_;
            for (std::size_t j = 1; j < k; ++j) {
                step();
                sum = plus(sum, times(coefficients[j], coefficients[k - j]));
            }
            return over(times(index(k), sum), index(2));
        };
        return compose(argument, limit, [&](std::size_t k) {
            take(execution_.terms(next(k)));
            take(execution_.nodes(1));
            if (!k) coefficients.push_back(w);
            else {
                const auto linear = times(minus(one_, times(index(k - 1), unit)), coefficients.back());
                const auto nonlinear = plus(times(center, quadratic(k)), quadratic(k - 1));
                coefficients.push_back(over(minus(linear, nonlinear), times(index(k), times(center, unit))));
            }
            return coefficients.back();
        });
    }

    LocalSeries regular_special(Function function, const LocalSeries &argument, const Expression &a,
        const Expression &limit, const Expression &source) {
        const bool e1 = function == Function::E1;
        if (function == Function::Ei || function == Function::Ci || e1) {
            if (function != Function::Ei || disk_ || !real_path(source) ||
                query(a, Property::Negative) != Verdict::Proven) interior(a);
        }
        const auto two = index(2);
        if (function == Function::Si || function == Function::EllipticK || function == Function::EllipticE)
            polynomial_.require(a, Property::Nonzero);
        if (function == Function::EllipticE || function == Function::EllipticK) {
            const auto complement = minus(one_, a);
            interior(complement);
            // Gauss's equation for 2F1(1/2, +/-1/2; 1; m).
            const auto b = over(function == Function::EllipticK ? one_ : minus(zero_, one_), two);
            const auto half = over(one_, two);
            const auto slope = plus(one_, plus(half, b));
            auto previous = zero_, c = call(function, a);
            const auto e = function == Function::EllipticE ? c : call(Function::EllipticE, a);
            const auto k = function == Function::EllipticK ? c : call(Function::EllipticK, a);
            const auto first = over(minus(function == Function::EllipticK ? over(e, complement) : e, k),
                times(two, a));
            return compose(argument, limit, [&](std::size_t n) {
                if (!n) return c;
                auto term = first;
                if (n > 1) {
                    const auto j = index(n - 2);
                    const auto left = times(times(plus(j, half), plus(j, b)), previous);
                    const auto weight = minus(plus(j, one_), times(plus(times(two, j), slope), a));
                    term = over(minus(over(left, index(n - 1)), times(weight, c)),
                        times(index(n), times(a, complement)));
                }
                previous = c;
                return c = term;
            });
        }
        auto c = call(function, a);
        if (function == Function::Erf || function == Function::Erfc) {
            auto previous = zero_;
            const auto pi = call(Function::Acos, minus(zero_, one_));
            auto slope = times(over(function == Function::Erf ? two : minus(zero_, two), call(Function::Sqrt, pi)),
                call(Function::Exp, minus(zero_, times(a, a))));
            return compose(argument, limit, [&](std::size_t n) {
                if (!n) return c;
                if (n > 1) {
                    auto next_slope = over(times(minus(zero_, two), plus(times(a, slope), previous)), index(n - 1));
                    previous = slope;
                    slope = std::move(next_slope);
                }
                return over(slope, index(n));
            });
        }
        // z f'(z) = exp(z), -exp(-z), sin(z) or cos(z).
        const bool trig = function == Function::Si || function == Function::Ci;
        auto h = trig ? call(function == Function::Si ? Function::Sin : Function::Cos, a) :
            e1 ? minus(zero_, call(Function::Exp, minus(zero_, a))) : call(Function::Exp, a);
        auto dh = trig ? (function == Function::Si ? call(Function::Cos, a) :
            minus(zero_, call(Function::Sin, a))) : zero_;
        return compose(argument, limit, [&](std::size_t n) {
            if (!n) return c;
            c = over(minus(h, times(index(n - 1), c)), times(index(n), a));
            if (trig) {
                auto next_h = over(dh, index(n));
                dh = over(minus(zero_, h), index(n));
                h = std::move(next_h);
            } else h = over(e1 ? minus(zero_, h) : h, index(n));
            return c;
        });
    }

    LocalSeries large_erf(Function function, LocalSeries argument, const Expression &limit) {
        const auto direction = sign(argument.terms.front());
        if (direction < 0)
            for (auto &term : argument.terms) term.coefficient = minus(zero_, term.coefficient);
        auto exponent = product(argument, argument, limit);
        for (auto &term : exponent.terms) term.coefficient = minus(zero_, term.coefficient);
        auto inverse = local_power(std::move(argument), minus(zero_, one_), limit);
        const auto pi = call(Function::Acos, minus(zero_, one_));
        auto coefficient = over(one_, call(Function::Sqrt, pi));
        auto amplitude = compose(inverse, limit, [&](std::size_t k) {
            if (!(k % 2)) return zero_;
            if (k > 1) coefficient = over(times(coefficient, minus(zero_, index(k - 2))), index(2));
            return coefficient;
        });
        auto small = product(analytic(Function::Exp, std::move(exponent), limit), amplitude, limit);
        if (function == Function::Erfc && direction > 0) return small;
        const auto sign = take(integer(direction, context()));
        auto result = constant(function == Function::Erf ? sign : index(2));
        accumulate(result, small, function == Function::Erf ? minus(zero_, sign) : sign);
        return result;
    }

    // Stirling's series on a positive real tail (DLMF 5.11.1-2).
    LocalSeries stirling(Function function, const LocalSeries &argument, const Expression &limit) {
        const bool psi = function == Function::Digamma;
        const auto half = over(one_, index(2));
        auto log = logarithm(argument, limit);
        if (!psi) {
            auto shifted = argument;
            insert(shifted, {zero_, 0}, minus(zero_, half));
            log = product(shifted, log, limit);
            accumulate(log, argument, minus(zero_, one_));
            const auto two_pi = times(index(2), call(Function::Acos, minus(zero_, one_)));
            insert(log, {zero_, 0}, times(half, call(Function::Ln, two_pi)));
        }
        auto inverse = local_power(argument, minus(zero_, one_), limit);
        Coefficients row;
        auto correction = compose(inverse, limit, [&](std::size_t k) {
            if (!k) return zero_;
            if (psi && k == 1) return minus(zero_, half);
            if (psi ? k % 2 != 0 : k % 2 == 0) return zero_;
            const auto degree = psi ? k : next(k);
            // Akiyama-Tanigawa triangular recurrence for the even B_n.
            while (row.size() <= degree) {
                const auto n = row.size();
                take(execution_.terms(next(n)));
                take(execution_.nodes(1));
                row.push_back(over(one_, index(next(n))));
                for (auto j = n; j; --j) {
                    step();
                    row[j - 1] = times(index(j), minus(row[j - 1], row[j]));
                }
            }
            return psi ? over(minus(zero_, row.front()), index(k)) :
                over(row.front(), times(index(k), index(degree)));
        });
        accumulate(log, correction, one_);
        return function == Function::Gamma ? analytic(Function::Exp, std::move(log), limit) : log;
    }

    // DLMF 4.13.10: row[j] is the unsigned Stirling number [n,n+1-j].
    LocalSeries large_lambert(const LocalSeries &argument, const Expression &limit) {
        const auto order = floor_order(limit);
        auto result = logarithm(argument, limit);
        auto second = logarithm(result, limit);
        auto inverse = local_power(result, minus(zero_, one_), limit);
        accumulate(result, second, minus(zero_, one_));
        auto ratio = product(second, inverse, limit);
        if (!ratio.leading() || dominance(*ratio.leading(), {zero_, 0}) <= 0) throw Unsupported{};
        auto error = *ratio.leading();
        for (std::size_t j = 0; j < order; ++j) error = combined(error, *ratio.leading());
        error.degree_tail = true;
        omit(result, std::move(error));
        auto rows = polynomial_.blank(next(order));
        auto power = constant(one_);
        for (std::size_t n = 1; n <= order; ++n) {
            power = product(power, inverse, limit);
            for (auto j = n; j > 1; --j)
                rows[j] = plus(rows[j], times(index(n - 1), rows[j - 1]));
            rows[1] = one_;
            auto term = power;
            auto factorial = one_;
            for (std::size_t j = 1; j <= n; ++j) {
                term = product(term, second, limit);
                factorial = times(factorial, index(j));
                auto c = over(rows[j], factorial);
                accumulate(result, term, (n - j) % 2 ? minus(zero_, c) : c);
            }
        }
        return result;
    }

    LocalSeries special(Function function, LocalSeries argument, const Expression &source, const Expression &limit) {
        const bool e1 = function == Function::E1;
        const bool exponential = function == Function::Ei || e1;
        if (!disk_ && !argument.terms.empty() && dominance(argument.terms.front().scale, {zero_, 0}) < 0) {
            if (!real_path(source)) throw Unsupported{};
            if (function == Function::Erf || function == Function::Erfc)
                return large_erf(function, std::move(argument), limit);
            const auto direction = sign(argument.terms.front());
            if (function == Function::LambertW && direction > 0) return large_lambert(argument, limit);
            if (!exponential || (e1 && direction < 0)) throw Unsupported{};
            // Repeated integration by parts gives (+/-1)^j j! / z^(j+1)
            // after exp(+/-z) has been factored out.
            auto inverse = local_power(argument, minus(zero_, one_), limit);
            if (e1) for (auto &term : argument.terms) term.coefficient = minus(zero_, term.coefficient);
            auto factor = analytic(Function::Exp, std::move(argument), limit);
            auto coefficient = one_;
            auto amplitude = compose(inverse, limit, [&](std::size_t k) {
                if (!k) return zero_;
                if (k > 1) coefficient = times(coefficient, index(k - 1));
                return e1 && !(k % 2) ? minus(zero_, coefficient) : coefficient;
            });
            return product(factor, amplitude, limit);
        }
        auto point = remove_center(argument);
        if (function == Function::LambertWMinusOne || (function == Function::LambertW && !zero(point)))
            return lambert(function, std::move(argument), point, source, limit);
        if (!zero(point)) return regular_special(function, argument, point, limit, source);
        series_detail::SpecialSeries coefficients(function, context());
        auto result = compose(argument, limit, [&](std::size_t) { return normal(coefficients.next()); });
        if (exponential || function == Function::Ci) {
            if (!disk_ && function == Function::Ei && !argument.terms.empty() && real_path(source) &&
                sign(argument.terms.front()) < 0)
                for (auto &term : argument.terms) term.coefficient = minus(zero_, term.coefficient);
            auto log = logarithm(std::move(argument), limit);
            accumulate(result, log, e1 ? minus(zero_, one_) : one_);
        }
        return result;
    }

    // Hermite's integral for zeta(1+u)-1/u; keep exact constants as
    // ordinary bound integrals rather than undeclared Stieltjes symbols.
    Expression zeta_regular(std::size_t k) {
        if (!k) return minus(zero_, call(Function::Digamma, one_));
        const auto t = take(detail::fresh_variable("zeta_t", {&variable_}, execution_));
        const auto z = plus(one_, times(take(complex(zero_, one_, context())), t));
        const auto numerator = call(Function::ImagPart, over(raised(minus(zero_, call(Function::Ln, z)), index(k)), z));
        const auto pi = call(Function::Acos, minus(zero_, one_));
        const auto integrand = over(numerator, call(Function::Expm1, times(times(index(2), pi), t)));
        const auto integral = take(lmcas::integral(integrand,
            {t, zero_, take(infinity(InfinitySign::Positive, context()))}, context()));
        return over(times(minus(zero_, index(2)), integral), take(numbers::factorial(index(k), context())));
    }

    LocalSeries meromorphic_special(Function function, LocalSeries argument, const Expression &limit) {
        const auto center = remove_center(argument);
        if (function == Function::Zeta && zero(minus(center, one_))) {
            auto result = local_power(argument, minus(zero_, one_), limit);
            auto regular = compose(argument, limit, [&](std::size_t k) { return zeta_regular(k); });
            accumulate(result, regular, one_);
            return result;
        }
        const auto properties = center.number_properties();
        if (function == Function::Zeta || !properties || !properties->integer) {
            if (function == Function::Zeta) polynomial_.require(minus(center, one_), Property::Nonzero);
            else if (function == Function::LogGamma) interior(center);
            else if (query(center, Property::Integer) != Verdict::Disproven &&
                query(center, Property::Positive) != Verdict::Proven) {
                polynomial_.require(take(apply(Function::Gamma, center, context())), Property::Defined);
            }
            const bool gamma = function == Function::Gamma || function == Function::LogGamma;
            const auto f = gamma ? Function::Digamma : function;
            auto derivative = take(apply(f, variable_, context()));
            auto factorial = one_;
            auto result = compose(argument, limit, [&](std::size_t k) {
                if (!k) return gamma ? zero_ : call(f, center);
                factorial = times(factorial, index(k));
                if (gamma && k == 1) return call(f, center);
                const auto coefficient = take(lmcas::derivative(derivative,
                    {variable_, center, BindingDomain::Complex}, context()));
                derivative = take(lmcas::derivative(derivative,
                    {variable_, variable_, BindingDomain::Complex}, context()));
                return over(coefficient, factorial);
            });
            if (function == Function::Gamma)
                return product(constant(call(function, center)), analytic(Function::Exp, std::move(result), limit), limit);
            if (function == Function::LogGamma) insert(result, {zero_, 0}, call(function, center));
            return result;
        }
        const bool reciprocal = properties->signbit || properties->zero;
        if (function == Function::LogGamma && reciprocal) throw Unsupported{};
        const auto count = polynomial_.exponent_size(reciprocal ? minus(one_, center) : minus(center, one_));
        take(execution_.terms(count));
        if (function == Function::Digamma) {
            auto result = compose(argument, limit, [&](std::size_t k) {
                if (!k) return call(Function::Digamma, one_);
                auto coefficient = call(Function::Zeta, index(next(k)));
                return k % 2 ? coefficient : minus(zero_, coefficient);
            });
            for (std::size_t j = 0; j < count; ++j) {
                auto shifted = argument;
                insert(shifted, {zero_, 0}, reciprocal ? minus(zero_, index(j)) : index(next(j)));
                auto pole = local_power(std::move(shifted), minus(zero_, one_), limit);
                accumulate(result, pole, reciprocal ? minus(zero_, one_) : one_);
            }
            return result;
        }
        // log Gamma(1+u) has coefficients (-1)^k zeta(k)/k for k >= 2.
        auto log = compose(argument, limit, [&](std::size_t k) {
            if (!k) return zero_;
            if (k == 1) return normal(take(apply(Function::Digamma, one_, context())));
            const auto n = index(k);
            auto c = over(normal(take(apply(Function::Zeta, n, context()))), n);
            return k % 2 ? minus(zero_, c) : c;
        });
        if (function == Function::LogGamma) {
            for (std::size_t j = 1; j <= count; ++j) {
                auto shifted = argument;
                insert(shifted, {zero_, 0}, index(j));
                accumulate(log, logarithm(std::move(shifted), limit), one_);
            }
            return log;
        }
        auto result = analytic(Function::Exp, std::move(log), limit);
        if (!count) return result;
        auto factor = constant(one_);
        for (std::size_t j = 0; j < count; ++j) {
            auto shifted = argument;
            insert(shifted, {zero_, 0}, reciprocal ? minus(zero_, index(j)) : index(next(j)));
            factor = product(factor, shifted, limit);
        }
        if (reciprocal) factor = local_power(std::move(factor), minus(zero_, one_), limit);
        return product(result, factor, limit);
    }

    LocalSeries local(const Expression &value, const Expression &limit, bool split = false) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (take(detail::structural_equal(value, variable_, execution_))) {
            LocalSeries result;
            insert(result, {one_, 0}, one_);
            return result;
        }
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            polynomial_.require(value, Property::Finite);
            return constant(normal(value));
        }
        const auto kind = value.kind();
        switch (kind) {
        case Kind::Negate: case Kind::Add: case Kind::Subtract: case Kind::NaryAdd:
        case Kind::Multiply: case Kind::Divide: case Kind::NaryMultiply: case Kind::Power: break;
        case Kind::Call:
            if (!value.function() || value.child_count() != 1) throw Unsupported{};
            break;
        default: throw Unsupported{};
        }
        const auto source = take(value.child(0));
        if (!disk_ && !split && kind == Kind::Subtract &&
            (source.function() == Function::Exp || source.function() == Function::Expm1)) {
            const auto right = take(value.child(1));
            if (right.function() == source.function()) {
                // Subtract phases before truncation. A perturbation can
                // lie beyond every displayed order of the common factor.
                auto delta = local(take(source.child(0)), limit);
                if (take(detail::structural_equal(source, right, execution_))) return {};
                auto base = local(take(right.child(0)), limit);
                accumulate(delta, base, minus(zero_, one_));
                auto factor = analytic(Function::Exp, std::move(base), limit);
                return product(factor, analytic(Function::Expm1, std::move(delta), limit), limit);
            }
        }
        auto result = local(source, limit);
        if (kind == Kind::Call) {
            switch (*value.function()) {
            case Function::Abs:
                if (path_ == Path::Formal || !real_path(source)) throw Unsupported{};
                if (result.terms.empty()) {
                    if (result.tail) throw MoreTerms{result.tail->power};
                } else if (sign(result.terms.front()) < 0) {
                    for (auto &term : result.terms) term.coefficient = minus(zero_, term.coefficient);
                }
                return result;
            case Function::Sqrt: return local_power(std::move(result), over(one_, index(2)), limit, &source);
            case Function::Log1p: insert(result, {zero_, 0}, one_); [[fallthrough]];
            case Function::Ln: return logarithm(std::move(result), limit);
            case Function::Log10: {
                auto log = logarithm(std::move(result), limit);
                const auto divisor = take(apply(Function::Ln, index(10), context()));
                for (auto &term : log.terms) term.coefficient = over(term.coefficient, divisor);
                return log;
            }
            case Function::Si: case Function::Erf: case Function::Erfc:
            case Function::EllipticE: case Function::EllipticK: case Function::LambertW:
            case Function::LambertWMinusOne:
            case Function::Ei: case Function::E1: case Function::Ci:
                return special(*value.function(), std::move(result), source, limit);
            case Function::Gamma: case Function::Digamma: case Function::LogGamma: case Function::Zeta:
                if (!disk_ && *value.function() != Function::Zeta && !result.terms.empty() &&
                    dominance(result.terms.front().scale, {zero_, 0}) < 0 && real_path(source) &&
                    sign(result.terms.front()) > 0)
                    return stirling(*value.function(), result, limit);
                return meromorphic_special(*value.function(), std::move(result), limit);
            case Function::Li:
                return special(Function::Ei, logarithm(std::move(result), limit),
                    take(apply(Function::Ln, source, context())), limit);
            case Function::Tan: case Function::Tanh: case Function::Cot: case Function::Csc: case Function::Sec: {
                const auto f = *value.function();
                const bool sine = f == Function::Cot || f == Function::Csc;
                auto denominator = analytic(f == Function::Tanh ? Function::Cosh :
                    sine ? Function::Sin : Function::Cos, result, limit);
                auto reciprocal = local_power(std::move(denominator), minus(zero_, one_), limit);
                if (f == Function::Csc || f == Function::Sec) return reciprocal;
                auto numerator = analytic(f == Function::Tanh ? Function::Sinh :
                    sine ? Function::Cos : Function::Sin, std::move(result), limit);
                return product(numerator, reciprocal, limit);
            }
            case Function::Sin: case Function::Cos: case Function::Sinh: case Function::Cosh:
            case Function::Exp: case Function::Expm1:
                return analytic(*value.function(), std::move(result), limit);
            default: throw Unsupported{};
            }
        }
        if (kind == Kind::Power) {
            const auto exponent = take(value.child(1));
            if (!take(detail::occurs_free(exponent, variable_, execution_))) {
                const auto p = normal(exponent);
                if (p.number_properties()) return local_power(std::move(result), p, limit, &source);
                 if (log_variable_ && take(detail::structural_equal(source, variable_, execution_)) &&
                     query(p, Property::Real) == Verdict::Proven) {
                     result.terms.front().scale.power = p;
                     return result;
                 }
            }
            auto log = logarithm(std::move(result), limit);
            return analytic(Function::Exp, product(log, local(exponent, limit), limit), limit);
        }
        if (kind == Kind::Subtract && take(detail::structural_equal(source, take(value.child(1)), execution_)))
            return {};
        if (kind == Kind::Negate) {
            for (auto &term : result.terms) term.coefficient = minus(zero_, term.coefficient);
            return result;
        }
        for (std::size_t i = 1; i < value.child_count(); ++i) {
            auto right = local(take(value.child(i)), limit);
            if (kind == Kind::Add || kind == Kind::NaryAdd || kind == Kind::Subtract) {
                if (split && result.leading() && right.leading() &&
                    (result.leading()->phase || right.leading()->phase) &&
                    combined(*result.leading(), *right.leading(), true).phase) throw DistinctScales{};
                accumulate(result, right, kind == Kind::Subtract ? minus(zero_, one_) : one_);
            } else {
                if (kind == Kind::Divide) right = local_power(std::move(right), minus(zero_, one_), limit);
                result = product(result, right, limit);
            }
        }
        return result;
    }

    Expression scale_value(const Scale &scale, bool absolute) {
        auto value = zero(scale.power) ? one_ : raised(variable_, scale.power);
        if (scale.logs) {
            auto log = take(apply(Function::Ln, variable_, context()));
            if (absolute) log = take(apply(Function::Abs, log, context()));
            value = times(value, raised(log, take(integer(scale.logs, context()))));
        }
        if (!scale.higher.empty()) {
            auto log = minus(zero_, take(apply(Function::Ln, variable_, context())));
            for (const auto degree : scale.higher) {
                log = take(apply(Function::Ln, log, context()));
                if (degree) value = times(value, raised(log, take(integer(degree, context()))));
            }
        }
        if (scale.phase) {
            auto argument = zero_;
            for (const auto &term : *scale.phase)
                argument = plus(argument, times(term.coefficient, scale_value(term.scale, false)));
            auto factor = normal(take(apply(Function::Exp, argument, context())));
            if (absolute && !real_phase(scale.phase))
                factor = normal(take(apply(Function::Abs, factor, context())));
            value = times(value, factor);
        }
        return value;
    }

    struct SlowCoefficient {
        Expansion &outer;
        const Scale &fastest;
        LocalSeries series;
    };

    LocalSeries leading(const Expression &value, bool limit, bool probe = false, bool integral = false,
                        SlowCoefficient *slow = nullptr) {
        auto order = one_;
        std::optional<Expression> span;
        for (;;) {
            step();
            std::optional<Expression> omitted;
            try {
                auto result = local(value, order);
                if (slow) {
                    // A coefficient constant in the common scale can still
                    // cancel as a germ in the original variable.
                    auto first = result.terms.begin();
                    for (; first != result.terms.end(); ++first) {
                        slow->series = slow->outer.slow_leading(first->coefficient, slow->fastest);
                        if (slow->series.leading()) break;
                    }
                    result.terms.erase(result.terms.begin(), first);
                }
                if (!result.tail || (limit && dominance(*result.tail, {zero_, 0}) > 0)) return result;
                if (!result.terms.empty()) {
                    if (!integral) return result;
                    for (const auto &term : result.terms)
                        if (query(term.coefficient, Property::Nonzero) == Verdict::Proven ||
                            query(integral_rates(term.scale).front(), Property::Positive) == Verdict::Proven)
                            return result;
                }
                if (integral && query(integral_rates(*result.tail).front(), Property::Positive) == Verdict::Proven)
                    return result;
                if (!result.tail->degree_tail) omitted = result.tail->power;
            } catch (const MoreTerms &more) {
                omitted = more.order;
            }
            if (probe) throw MoreTerms{};
            auto needed = plus(order, order);
             if (omitted && omitted->number_properties()) {
                // Sparse composition can skip many powers; division can
                // shift a missing term arbitrarily far to the left.
                if (compare(*omitted, zero_) < 0) needed = minus(needed, *omitted);
                else if (compare(*omitted, needed) > 0) needed = *omitted;
            }
            if (!span) {
                const auto identity = take(semantics::equivalent(value, zero_, context()));
                if (identity.verdict() == Verdict::Proven && identity.conditions().empty()) return {};
                // An unrecognized identity can cancel every prefix. Search
                // one initial gap per input occurrence, never infer zero
                // from exhausting the search.
                span = times(needed, index(detail::ExpressionAccess::get(value)->occurrences));
            } else if (compare(order, *span) >= 0) throw Unsupported{};
            order = std::move(needed);
        }
    }

    struct Heads {
        LocalSeries left, right;
        int powers = 0;
    };

    LocalSeries slow_leading(const Expression &value, const Scale &fastest) {
        if (dominance(fastest, {zero_, 1}) >= 0) return leading(value, false);
        try {
            return leading(value, false, true);
        } catch (const MoreTerms &) {
        } catch (const UnresolvedPhase &) {
        }
        // Cancellation may recur in a slower exponential class. Descend
        // strictly and restore the original coordinate before comparing.
        if (auto reduced = shared_scale(value, one_, &fastest)) return std::move(reduced->left);
        return leading(value, false);
    }

    // Gruntz's common small parameter: exp(f) and exp(g) belong to
    // the same class when f/g has a finite nonzero limit. Keep the full
    // phase g, not just its leading monomial: exp(o(g)) need not tend to 1.
    std::optional<Heads> shared_scale(const Expression &left, const Expression &right,
                                      const Scale *upper = nullptr) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        struct Member { Expression value, argument, coefficient; };
        std::vector<Member> members;
        Scale fastest{zero_, 1};
        bool logarithms = false;
        const auto collect = [&](auto &self, const Expression &value) -> void {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            if (!take(detail::occurs_free(value, variable_, execution_))) return;
            switch (value.kind()) {
            case Kind::Symbol: return;
            case Kind::Add: case Kind::Subtract: case Kind::Negate: case Kind::NaryAdd:
            case Kind::Multiply: case Kind::Divide: case Kind::NaryMultiply: break;
            case Kind::Power: break;
            case Kind::Call:
                if (value.child_count() != 1) throw Unsupported{};
                if (value.function() == Function::Ln || value.function() == Function::Log1p ||
                    value.function() == Function::Log10) logarithms = true;
                break;
            default: throw Unsupported{};
            }
            for (std::size_t j = 0; j < value.child_count(); ++j) self(self, take(value.child(j)));
            const bool power = value.kind() == Kind::Power;
            if (!power && value.function() != Function::Exp && value.function() != Function::Expm1) return;
            auto argument = take(value.child(0));
            if (power) {
                const auto exponent = take(value.child(1));
                if (!take(detail::occurs_free(exponent, variable_, execution_))) return;
                if (query(argument, Property::Positive) != Verdict::Proven) throw Unsupported{};
                argument = times(exponent, call(Function::Ln, argument));
            }
            const auto phase = leading(argument, false);
            if (!phase.leading()) return;
            const int cmp = dominance(*phase.leading(), fastest);
            if (cmp > 0 || (!cmp && members.empty())) return;
            if (phase.terms.empty() || !real_path(argument) || !real_phase(phase.leading()->phase))
                throw Unsupported{};
            const auto &lead = phase.terms.front();
            if (cmp < 0) {
                members.clear();
                fastest = lead.scale;
            }
            for (const auto &member : members)
                if (take(detail::structural_equal(member.value, value, execution_))) return;
            take(execution_.terms(next(members.size())));
            take(execution_.nodes(1));
            members.push_back({value, std::move(argument), lead.coefficient});
        };
        collect(collect, left);
        collect(collect, right);
        // With no faster exponential, x itself is the small parameter.
        // Keep log(x) in the coefficient field: truncating its inverse
        // powers can hide every term of positive x-order.
        const bool coordinate = members.empty();
        if ((coordinate && !logarithms) || (upper && dominance(fastest, *upper) <= 0)) return {};
        if (coordinate) members.push_back({variable_, call(Function::Ln, variable_), one_});
        const auto w = take(detail::fresh_variable("scale", {&left, &right, &variable_}, execution_));
        const auto &base = members.front();
        const auto &g = base.argument;
        const bool reverse = sign({fastest, base.coefficient}) > 0;
        std::vector<Rule> rules;
        polynomial_.storage(members.size());
        rules.reserve(members.size());
        // Postorder substitutions also rewrite members inside f-c*g.
        for (const auto &member : members) {
            const auto c = &member == &base ? one_ : over(member.coefficient, base.coefficient);
             if (query(c, Property::Real) != Verdict::Proven || !compare(c, zero_)) throw Unsupported{};
            const auto &f = member.argument;
            auto residual = minus(rules.empty() ? f : take(substitute(f, rules, context())), times(c, g));
            // Both phases are finite on this side. Collect their common
            // summands even when they contain punctured quotients such as
            // 1/t: ordinary normalization must preserve the hole at t=0.
            residual = take(semantics::detail::collect_terms(residual, context()));
            auto term = raised(w, reverse ? minus(zero_, c) : c);
            if (!zero(residual)) term = times(term, call(Function::Exp, residual));
            if (member.value.function() == Function::Expm1) term = minus(term, one_);
            rules.push_back(take(rule(member.value, std::move(term), context())));
        }
        Expansion series(w, zero_, context());
        series.path_ = path_;
        series.log_variable_ = reverse ? minus(zero_, g) : g;
        const auto rewrite = [&](const Expression &value, LocalSeries &coefficient) -> std::optional<Expression> {
            auto transformed = take(substitute(value, rules, context()));
            SlowCoefficient slow{*this, fastest, {}};
            detail::AssumptionScope premises(context(), series.polynomial_.premises());
            auto result = series.leading(transformed, false, false, false, &slow);
            if (!result.leading()) return {};
            if (!plain(*result.leading()) || slow.series.terms.empty()) throw Unsupported{};
            LocalSeries log;
            add_log_scale(log, magnitude(*slow.series.leading()), one_);
            if (log.leading() && dominance(*log.leading(), fastest) <= 0) throw Unsupported{};
            coefficient = std::move(slow.series);
            const auto &power = result.leading()->power;
            if (!coordinate) {
                if (!upper) return power;
                if (!zero(power)) {
                    const auto factor = call(Function::Exp, times(power, *series.log_variable_));
                    coefficient = product(coefficient, leading(factor, false), one_);
                }
                return zero_;
            }
            // Polynomial orders compete with the endpoint Jacobian.
            for (auto &term : coefficient.terms) term.scale.power = plus(term.scale.power, power);
            if (coefficient.tail) coefficient.tail->power = plus(coefficient.tail->power, power);
            return zero_;
        };
        Heads result;
        const auto a = rewrite(left, result.left), b = rewrite(right, result.right);
        for (const auto &condition : series.polynomial_.premises()) {
            if (take(detail::occurs_free(condition.subject, w, execution_))) throw Unsupported{};
            if (!take(detail::occurs_free(condition.subject, variable_, execution_))) {
                polynomial_.append(condition);
                continue;
            }
            // Slow coefficients need only be admissible on a punctured
            // side, e.g. 1/log(x) has a pole at x=1, away from the germ.
            if (!condition.truth || condition.scope) throw Unsupported{};
            const auto germ = leading(condition.subject, false);
            if (condition.property == Property::Finite) continue;
            if (germ.terms.empty()) throw Unsupported{};
            const auto &first = germ.terms.front();
            if (condition.property == Property::Nonzero &&
                query(first.coefficient, Property::Nonzero) == Verdict::Proven) continue;
            if ((condition.property == Property::PrincipalLogInterior || condition.property == Property::Positive) &&
                real_path(condition.subject) && sign(first) > 0) continue;
            throw Unsupported{};
        }
        if (a && b) result.powers = compare(*a, *b);
        return result;
    }

    Heads heads(const Expression &left, const Expression &right, bool limit = false, bool integral = false) {
        path_ = integral ? Path::Density : Path::Positive;
        try {
            return {leading(left, limit, true, integral), leading(right, false, true)};
        } catch (const MoreTerms &) {
        } catch (const UnresolvedPhase &) {
        }
        const std::vector<semantics::Condition> positive{{variable_, Property::Positive}};
        detail::AssumptionScope scope(context(), positive);
        try {
            if (auto result = shared_scale(left, right)) {
                if (!integral || result->left.terms.empty() ||
                    query(result->left.terms.front().coefficient, Property::Nonzero) == Verdict::Proven)
                    return std::move(*result);
            }
        } catch (const MoreTerms &) {
        } catch (const Unsupported &) {
        }
        return {leading(left, limit, false, integral), leading(right, false)};
    }

    LocalSeries expanded(const Expression &value, const Expression &target, bool split = false) {
        auto limit = target;
        for (;;) {
            step();
            try {
                auto result = local(value, limit, split);
                if (!result.tail || result.tail->degree_tail || compare(result.tail->power, target) > 0 ||
                    (result.tail->phase && (result.terms.empty() ||
                        combined(*result.tail, *result.leading(), true).phase)) ||
                    (zero(result.tail->power) && !result.tail->phase &&
                        dominance(*result.tail, {zero_, 0}) > 0)) return result;
                // A quotient can shift omitted terms back into the window.
                limit = plus(limit, minus(plus(target, one_), result.tail->power));
            } catch (const MoreTerms &) {
                limit = plus(plus(limit, limit), one_);
            }
        }
    }

    std::pair<Expression, Expression> amplitude(const Expression &value, std::size_t order) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        const auto target = index(order);
        LocalSeries result;
        try {
            result = expanded(value, target, true);
        } catch (const DistinctScales &) {
            // Independent exponential scales have independent error bounds.
            // A sum of magnitudes is valid without ordering symbolic phases.
            if (value.kind() != Kind::Add && value.kind() != Kind::NaryAdd &&
                value.kind() != Kind::Subtract) throw Unsupported{};
            auto [sum, tail] = amplitude(take(value.child(0)), order);
            for (std::size_t j = 1; j < value.child_count(); ++j) {
                auto [term, error] = amplitude(take(value.child(j)), order);
                sum = value.kind() == Kind::Subtract ? minus(sum, term) : plus(sum, term);
                tail = plus(tail, error);
            }
            return {std::move(sum), std::move(tail)};
        }
        return render(std::move(result), order);
    }

    std::pair<Expression, Expression> render(LocalSeries result, std::size_t order) {
        const auto target = index(order);
        auto sum = zero_;
        for (const auto &term : result.terms) {
            if (compare(term.scale.power, target) > 0) {
                result.tail = term.scale;
                break;
            }
            sum = plus(sum, times(term.coefficient, scale_value(term.scale, false)));
        }
        auto tail = result.tail ? scale_value(*result.tail, true) : raised(variable_, index(next(order)));
        if (!result.tail && result.leading() && result.leading()->phase) {
            auto scale = Scale{index(next(order)), 0};
            scale.phase = result.leading()->phase;
            tail = scale_value(scale, true);
        }
        return {std::move(sum), std::move(tail)};
    }

    SeriesExpansion composite(const Expression &value, std::size_t order) {
        auto [sum, tail] = amplitude(value, order);
        return truncated(std::move(sum), std::move(tail));
    }

    Expression exponential_amplitude(const Expression &value, std::optional<Expression> &phase, bool inverse = false) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        const auto kind = value.kind();
        if (kind == Kind::Negate)
            return take(negate(exponential_amplitude(take(value.child(0)), phase, inverse), context()));
        if (kind == Kind::Power || value.function() == Function::Exp) {
            const auto base = kind == Kind::Power ? take(value.child(0)) : value;
            if (base.function() != Function::Exp) return value;
            auto argument = take(base.child(0));
            if (kind == Kind::Power) {
                const auto power = take(value.child(1));
                const auto p = power.number_properties();
                if (!p || !p->integer || p->zero) return value;
                argument = take(multiply(power, argument, context()));
            }
            if (inverse) argument = take(negate(argument, context()));
            phase = phase ? take(add(*phase, argument, context())) : std::move(argument);
            return one_;
        }
        if (kind != Kind::Multiply && kind != Kind::NaryMultiply && kind != Kind::Divide) return value;
        auto result = exponential_amplitude(take(value.child(0)), phase, inverse);
        for (std::size_t i = 1; i < value.child_count(); ++i) {
            auto right = exponential_amplitude(take(value.child(i)), phase, inverse != (kind == Kind::Divide));
            result = kind == Kind::Divide ? take(divide(result, right, context())) :
                take(multiply(result, right, context()));
        }
        return result;
    }

    // Horner evaluation at point+h modulo h^count.
    Coefficients translated(const Coefficients &p, const Expression &point, std::size_t count) {
        auto result = polynomial_.blank(std::min(count, p.size()));
        for (std::size_t i = p.size(); i; --i) {
            step();
            for (std::size_t j = std::min(result.size() - 1, p.size() - i); j; --j)
                result[j] = plus(result[j - 1], times(point, result[j]));
            result[0] = plus(p[i - 1], times(point, result[0]));
        }
        return result;
    }

    // Coefficients of exp(P)/Q after clearing the known zero of Q.
    Coefficients exponential_jet(const Fraction &exponent, const Coefficients &denominator,
        std::size_t skip, std::size_t count) {
        const auto length = exponent.denominator.size() == 1 ?
            std::min(count, exponent.numerator.size()) : count;
        auto phase = polynomial_.blank(length);
        for (std::size_t n = 0; n < length; ++n)
            phase[n] = quotient_term(exponent.numerator, exponent.denominator, 0, 0, phase, n);

        // Y' = P'Y for Y = exp(P).
        auto y = polynomial_.blank(count);
        y[0] = normal(take(apply(Function::Exp, phase[0], context())));
        for (std::size_t n = 1; n < count; ++n) {
            auto sum = zero_;
            for (std::size_t j = 1; j <= n && j < length; ++j) {
                step();
                if (!zero(phase[j])) sum = plus(sum, times(index(j), times(phase[j], y[n - j])));
            }
            y[n] = over(sum, index(n));
        }
        for (std::size_t n = 0; n < count; ++n)
            y[n] = quotient_term(y, denominator, 0, skip, y, n);
        return y;
    }

    template<class F>
    void denominator_roots(const Coefficients &denominator, std::size_t shift, F emit) {
        const auto degree = denominator.size() - shift - 1;
        if (degree == 1) {
            emit(over(minus(zero_, denominator[shift]), denominator.back()), 1);
            return;
        }
        polynomial_.storage(next(degree));
        Coefficients q(denominator.begin() + shift, denominator.end());
        if (std::all_of(q.begin(), q.end(), [](const Expression &c) { return c.kind() == Kind::Number; })) {
            algebra::polynomial_detail::PolynomialWork exact(variable_, algebra::CoefficientDomain::Rational, context());
            for (auto &root : exact.roots(std::move(q), solve::RootDomain::Complex))
                emit(std::move(root.value), root.multiplicity);
            return;
        }

        polynomial_.square_free_factors(std::move(q), [&](const Coefficients &factor, std::size_t order) {
            if (factor.size() == 2) {
                emit(minus(zero_, factor.front()), order);
                return;
            }
            for (std::size_t i = 0; i + 1 < factor.size(); ++i) {
                polynomial_.storage(factor.size());
                Coefficients arguments;
                arguments.reserve(factor.size());
                arguments.push_back(index(i));
                arguments.insert(arguments.end(), factor.begin(), factor.end() - 1);
                emit(take(apply(Function::RootOf, std::move(arguments), context())), order);
            }
        });
    }

    LaurentExpansion exponential_laurent(const Expression &value, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order) {
        std::optional<Expression> phase;
        auto factor = exponential_amplitude(value, phase);
        if (!phase) throw Unsupported{};
        auto exponent = Projection(variable_, context()).input(*phase);
        const auto d = valuation(exponent.denominator);
        if (!d || exponent.denominator.size() != next(d) || exponent.numerator.empty() ||
            exponent.numerator.size() > next(d)) throw Unsupported{};
        auto amplitude = Projection(variable_, context()).input(factor);
        if (amplitude.numerator.empty()) throw Unsupported{};
        const auto shift = valuation(amplitude.denominator, 0);
        if (shift == amplitude.denominator.size())
            throw Failure{ErrorCode::Domain, "zero series denominator"};
        const auto degree = amplitude.denominator.size() - 1;
        const auto high = amplitude.numerator.size() - 1;
        polynomial_.require(amplitude.denominator[shift], Property::Nonzero);
        if (degree != shift) polynomial_.require(amplitude.denominator.back(), Property::Nonzero);
        if (!requested_) {
            const auto n = valuation(exponent.numerator, 0);
            const auto m = valuation(amplitude.numerator, 0);
            if (n >= d || m == amplitude.numerator.size()) throw Unsupported{};
            polynomial_.require(exponent.numerator[n], Property::Nonzero);
            polynomial_.require(amplitude.numerator[m], Property::Nonzero);
        }

        // For t=z-center, move the coefficient contour from the punctured
        // disk to infinity. Only the nonzero roots of the amplitude denominator
        // are crossed: exp(P(1/t)) is holomorphic everywhere else.
        struct Pole { Expression point; Coefficients principal; };
        std::vector<Pole> poles;
        if (degree != shift) {
            polynomial_.storage(degree - shift);
            poles.reserve(degree - shift);
            series_detail::Work work(context());
            denominator_roots(amplitude.denominator, shift, [&](Expression point, std::size_t order) {
                const auto q = translated(amplitude.denominator, point, polynomial_.sum(order, order));
                // A specialization that merges sheets changes the pole order.
                if (point.function() == Function::RootOf) polynomial_.require(q[order], Property::Nonzero);
                if (order == 1) {
                    const auto a = polynomial_.evaluated(amplitude.numerator, point);
                    if (zero(a)) return;
                    auto p = over(polynomial_.evaluated(exponent.numerator, point),
                        polynomial_.evaluated(exponent.denominator, point));
                    auto e = normal(take(apply(Function::Exp, p, context())));
                    poles.push_back({std::move(point), {over(times(a, e), q[1])}});
                    return;
                }
                Fraction p{translated(exponent.numerator, point, order),
                    translated(exponent.denominator, point, order)};
                auto y = exponential_jet(p, q, order, order);
                auto a = translated(amplitude.numerator, point, order);
                poles.push_back({std::move(point), series_detail::convolution(a, y, order, work)});
            });
        }

        // In u=1/t the exterior series starts at degree deg(Q)-deg(A).
        const auto depth = std::max(negative_order, requested_ ? std::size_t{0} : std::size_t{1});
        const auto top = polynomial_.sum(high, depth);
        Coefficients exterior;
        if (top >= degree && (!requested_ || top - degree >= positive_order)) {
            std::reverse(amplitude.numerator.begin(), amplitude.numerator.end());
            std::reverse(amplitude.denominator.begin(), amplitude.denominator.end());
            amplitude.denominator.resize(next(degree - shift), zero_);
            exponent.numerator.resize(next(d), zero_);
            std::reverse(exponent.numerator.begin(), exponent.numerator.end());
            exponent.denominator.erase(exponent.denominator.begin(), exponent.denominator.begin() + d);
            exterior = exponential_jet(exponent, amplitude.denominator, 0, next(top - degree));
        }
        auto coefficient = [&](std::size_t negative, std::size_t positive) {
            const auto power = high + negative;
            auto sum = zero_;
            if (power >= degree && power - degree >= positive) {
                const auto k = power - degree - positive;
                for (std::size_t j = 0; j <= std::min(k, high); ++j) {
                    step();
                    if (!zero(amplitude.numerator[j]))
                        sum = plus(sum, times(amplitude.numerator[j], exterior[k - j]));
                }
            }
            if (poles.empty()) return sum;
            // Subtract Res(F(t) t^(-k-1), r) for each crossed pole r.
            const auto weight = minus(minus(index(negative), index(positive)), one_);
            for (const auto &pole : poles) {
                auto term = zero(weight) ? one_ : raised(pole.point, weight);
                for (std::size_t j = 0; j < pole.principal.size(); ++j) {
                    step();
                    sum = minus(sum, times(term, pole.principal[pole.principal.size() - j - 1]));
                    if (j + 1 < pole.principal.size())
                        term = over(times(term, minus(weight, index(j))), times(pole.point, index(j + 1)));
                }
            }
            return sum;
        };
        if (requested_) return {coefficient(negative_order, positive_order),
            LaurentSingularity::Essential, 0, zero_, {}};
        auto sum = zero_, residue = coefficient(1, 0);
        for (std::size_t n = negative_order; n; --n) {
            const auto c = n == 1 ? residue : coefficient(n, 0);
            if (!zero(c)) sum = plus(sum, times(c, raised(distance, minus(zero_, index(n)))));
        }
        const auto upper = poles.empty() ? std::min(positive_order, high > degree ? high - degree : 0) : positive_order;
        polynomial_.storage(next(upper));
        sum = plus(sum, coefficient(0, 0));
        for (std::size_t n = 1; n <= upper; ++n) {
            const auto c = coefficient(0, n);
            if (!zero(c)) sum = plus(sum, times(c, raised(distance, index(n))));
        }
        return {std::move(sum), LaurentSingularity::Essential, 0, std::move(residue), {}};
    }

    LaurentExpansion local_laurent(const Expression &value, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order) {
        const auto upper = index(positive_order), lower = minus(zero_, index(negative_order));
        const auto result = expanded(value, upper);
        auto sum = zero_, residue = zero_;
        std::size_t pole = 0;
        for (const auto &term : result.terms) {
            const auto &power = term.scale.power;
            if (compare(power, upper) > 0) break;
            if (requested_) {
                if (compare(power, *requested_) == 0) sum = term.coefficient;
                continue;
            }
            if (!pole && compare(power, zero_) < 0) {
                polynomial_.require(term.coefficient, Property::Nonzero);
                pole = polynomial_.exponent_size(minus(zero_, power));
            }
            if (!compare(power, minus(zero_, one_))) residue = term.coefficient;
            if (negative_only_ ? compare(power, zero_) < 0 : compare(power, lower) >= 0)
                sum = plus(sum, zero(power) ? term.coefficient : times(term.coefficient, raised(distance, power)));
        }
        return {std::move(sum), pole ? LaurentSingularity::Pole :
            punctured_ ? LaurentSingularity::Removable : LaurentSingularity::Regular, pole, std::move(residue), {}};
    }

    SeriesExpansion arctangent(const Expression &argument, std::size_t order) {
        Projection projection(variable_, context());
        auto fraction = projection.input(argument);
        auto &p = fraction.numerator, &q = fraction.denominator;
        for (const auto *coefficients : {&p, &q})
            for (const auto &a : *coefficients)
                if (query(a, Property::Real) != Verdict::Proven) throw Unsupported{};
        const auto n = valuation(p), d = valuation(q);
        if (d == q.size()) throw Failure{ErrorCode::Domain, "zero series denominator"};
        if (n == p.size()) return truncated(zero_, raised(variable_, index(next(order))));
        auto constant = zero_;
        if (n <= d) {
            const auto leading = over(p[n], q[d]);
            if (n == d) constant = normal(take(apply(Function::Atan, leading, context())));
            else {
                const auto sign = query(leading, Property::Positive);
                if (sign == Verdict::Undetermined) throw Unsupported{};
                constant = over(take(apply(Function::Acos, minus(zero_, one_), context())), index(2));
                if (sign == Verdict::Disproven) constant = minus(zero_, constant);
            }
        }
        // (atan(p/q))' = (p'q-pq')/(p^2+q^2). Cancel the common
        // valuation first so the denominator is a unit at the origin.
        const auto common = std::min(n, d);
        p.erase(p.begin(), p.begin() + common);
        q.erase(q.begin(), q.begin() + common);
        const auto numerator = polynomial_.combined(polynomial_.convolution(polynomial_.differentiated(p), q),
            polynomial_.convolution(p, polynomial_.differentiated(q)), true);
        const auto denominator = polynomial_.combined(polynomial_.convolution(p, p), polynomial_.convolution(q, q));
        auto derivative = polynomial_.blank(next(order));
        for (std::size_t k = 0; k <= order; ++k)
            derivative[k] = quotient_term(numerator, denominator, 0, 0, derivative, k);
        const auto tail = zero(derivative.back()) ? next(next(order)) : next(order);
        for (std::size_t k = order; k; --k) derivative[k] = over(derivative[k - 1], index(k));
        derivative.front() = std::move(constant);
        return truncated(polynomial_.evaluated(derivative, variable_), raised(variable_, index(tail)));
    }

    Expression quotient_term(const Coefficients &numerator, const Coefficients &denominator,
        std::size_t n, std::size_t d, const Coefficients &coefficients, std::size_t k) {
        step();
        auto coefficient = k < numerator.size() - n ? numerator[n + k] : zero_;
        for (std::size_t j = 1; j <= k && j < denominator.size() - d; ++j) {
            step();
            if (!zero(denominator[d + j]))
                coefficient = minus(coefficient, times(denominator[d + j], coefficients[k - j]));
        }
        return over(coefficient, denominator[d]);
    }

    // A polynomial denominator has finitely many complex zeros. Its first
    // nonzero coefficient therefore proves a punctured holomorphic germ.
    LaurentExpansion rational(Fraction fraction, bool defined, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order, bool principal_part) {
        const auto d = valuation(fraction.denominator);
        const auto n = requested_ ? 0 : valuation(fraction.numerator, d);
        if (d == fraction.denominator.size())
            throw Failure{ErrorCode::Domain, "zero series denominator"};
        if (n == fraction.numerator.size())
            return {zero_, defined ? LaurentSingularity::Regular : LaurentSingularity::Removable, 0, zero_, {}};
        const auto pole = d > n ? d - n : 0;
        const auto offset = n > d ? n - d : 0;
        if (requested_ && negative_order > pole)
            return {zero_, LaurentSingularity::Regular, 0, zero_, {}};
        auto result = zero_, residue = zero_;
        if (offset > positive_order)
            return {result, defined ? LaurentSingularity::Regular : LaurentSingularity::Removable, 0, residue, {}};
        const bool finite = fraction.denominator.size() == d + 1;
        auto last = fraction.numerator.size() - n - 1;
        if (requested_) {
            const auto target = negative_order ? pole - negative_order :
                polynomial_.sum(pole, positive_order - offset);
            if (finite) {
                auto coefficient = target > last ? zero_ : over(fraction.numerator[n + target], fraction.denominator[d]);
                return {std::move(coefficient), LaurentSingularity::Regular, 0, zero_, {}};
            }
            last = target;
        } else if (!finite) last = pole ? polynomial_.sum(positive_order, pole) : positive_order - offset;
        else if (!pole) last = std::min(last, positive_order - offset);
        else if (last > pole && last - pole > positive_order) last = polynomial_.sum(positive_order, pole);
        polynomial_.storage(next(last));
        Coefficients coefficients;
        if (!finite) coefficients.reserve(next(last));
        for (std::size_t k = 0; k <= last; ++k) {
            auto coefficient = quotient_term(fraction.numerator, fraction.denominator, n, d, coefficients, k);
            if (!finite) coefficients.push_back(coefficient);
            if (requested_) {
                if (k == last) result = coefficient;
                continue;
            }
            if (pole && k == pole - 1) residue = coefficient;
            const bool negative = k < pole;
            if (negative_only_ && !negative) break;
            const auto exponent = negative ? pole - k : polynomial_.sum(k - pole, offset);
            if (zero(coefficient) || (negative && !principal_part && exponent > negative_order)) continue;
            auto term = coefficient;
            if (exponent) term = times(term, raised(distance, negative ? minus(zero_, index(exponent)) : index(exponent)));
            result = plus(result, term);
        }
        return {std::move(result), pole ? LaurentSingularity::Pole :
            defined ? LaurentSingularity::Regular : LaurentSingularity::Removable,
            pole, std::move(residue), {}};
    }

    // Recognize the original rational graph in the local coordinate z-center,
    // rather than cancelling its divisors during a whole-graph simplification.
    Expression centered(const Expression &value, const Expression &distance) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (!take(detail::occurs_free(value, variable_, execution_))) return value;
        if (take(detail::structural_equal(normal(value), distance, execution_))) return variable_;
        if (take(detail::structural_equal(value, variable_, execution_))) return plus(variable_, center_);
        switch (value.kind()) {
        case Kind::Call:
            if (value.child_count() != 1) throw Unsupported{};
            [[fallthrough]];
        case Kind::Negate:
            return take(detail::rebuild_structure(value,
                detail::Children(centered(take(value.child(0)), distance)), execution_));
        case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide: case Kind::Power: {
            auto left = centered(take(value.child(0)), distance);
            auto right = centered(take(value.child(1)), distance);
            return take(detail::rebuild_structure(value, detail::Children(std::move(left), std::move(right)), execution_));
        }
        default: throw Unsupported{};
        }
    }

    std::optional<series_detail::Monomial> monomial(const Expression &value, series_detail::Work &work) {
        auto result = series_detail::monomial(value, variable_, work);
        if (!result) {
            Projection projection(variable_, context());
            const auto fraction = projection.input(value);
            const auto n = valuation(fraction.numerator), d = valuation(fraction.denominator);
            if (fraction.numerator.size() != next(n) || fraction.denominator.size() != next(d)) return {};
            result = series_detail::Monomial{over(fraction.numerator[n], fraction.denominator[d]),
                minus(index(n), index(d))};
        }
        if (!result->exponent.number_properties()->integer ||
            query(result->coefficient, Property::Nonzero) != Verdict::Proven ||
            query(result->coefficient, Property::Finite) != Verdict::Proven) return {};
        return result;
    }

    // Divide a monomial or an exponential by t^d*(a+b*t). The Cauchy
    // product with the geometric series is a finite exponential prefix.
    Expression geometric_coefficient(const Expression &value, const Expression &degree) {
        auto rational = value;
        std::optional<Expression> slope;
        auto scale = one_;
        if (value.kind() == Kind::Divide && take(value.child(0)).function() == Function::Exp) {
            auto argument = take(take(value.child(0)).child(0));
            auto p = take(algebra::coefficients(argument, variable_, algebra::CoefficientDomain::Symbolic, context()));
            if (!p || !p->conditions.empty() || p->coefficients.size() != 2) throw Unsupported{};
            if (!zero(p->coefficients[0])) scale = call(Function::Exp, p->coefficients[0]);
            slope = p->coefficients[1];
            rational = take(divide(one_, take(value.child(1)), context()));
        }
        Projection projection(variable_, context());
        const auto fraction = projection.input(rational);
        const auto n = valuation(fraction.numerator), d = valuation(fraction.denominator);
        if (n > d || fraction.numerator.size() != next(n) ||
            fraction.denominator.size() != next(next(d))) throw Unsupported{};
        const auto ratio = over(minus(zero_, fraction.denominator[d + 1]), fraction.denominator[d]);
        if (query(ratio, Property::Nonzero) != Verdict::Proven ||
            query(ratio, Property::Finite) != Verdict::Proven) throw Unsupported{};
        const auto last = d == n ? degree : plus(degree, index(d - n));
        scale = times(scale, over(fraction.numerator[n], fraction.denominator[d]));
        if (!zero(minus(ratio, one_))) scale = times(scale, raised(ratio, last));
        if (!slope || zero(*slope)) return scale;
        auto base = over(*slope, ratio);
        if (query(base, Property::Nonzero) != Verdict::Proven) throw Unsupported{};
        const auto j = take(detail::fresh_variable("j", {&value, &degree, &base}, execution_));
        const auto numerator = zero(minus(base, one_)) ? one_ : raised(base, j);
        auto term = take(divide(numerator, take(apply(Function::Gamma, plus(j, one_), context())), context()));
        auto sum = take(summation(std::move(term), {j, zero_, last}, context()));
        return zero(minus(scale, one_)) ? sum : take(multiply(scale, std::move(sum), context()));
    }

    std::optional<SparseSeries> sparse(const Expression &value, series_detail::Work &work) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.kind() == Kind::Negate) {
            auto sequence = sparse(take(value.child(0)), work);
            if (sequence) sequence->factor.coefficient = minus(zero_, sequence->factor.coefficient);
            return sequence;
        }
        if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
            const bool divide = value.kind() == Kind::Divide;
            for (std::size_t i = 0; i < (divide ? 1u : 2u); ++i) {
                auto sequence = sparse(take(value.child(i)), work);
                if (!sequence) continue;
                const auto factor = monomial(take(value.child(1 - i)), work);
                if (!factor) return {};
                auto &scale = sequence->factor;
                scale.coefficient = divide ? over(scale.coefficient, factor->coefficient) :
                    times(scale.coefficient, factor->coefficient);
                scale.exponent = divide ? minus(scale.exponent, factor->exponent) :
                    plus(scale.exponent, factor->exponent);
                return sequence;
            }
            return {};
        }
        if (value.kind() != Kind::Call || !value.function()) return {};
        const auto function = *value.function();
        switch (function) {
        case Function::Exp: case Function::Expm1: case Function::Sin: case Function::Cos:
        case Function::Si: case Function::Erf: case Function::Erfc:
        case Function::Sinh: case Function::Cosh: break;
        default: return {};
        }
        auto argument = take(value.child(0));
        // Even entire functions of sqrt(u) are entire in u itself.
        const bool root = (function == Function::Cos || function == Function::Cosh) &&
            (argument.function() == Function::Sqrt || (argument.kind() == Kind::Power &&
                work.same(take(argument.child(1)), over(one_, index(2)))));
        if (root) argument = take(argument.child(0));
        auto power = monomial(argument, work);
        if (!power || zero(power->exponent)) return {};
        return SparseSeries{function, {one_, zero_}, std::move(*power), root};
    }

    Expression term(const SparseSeries &sequence, const Expression &degree) {
        // [t^d] b*t^s*F(a*t^m) needs just the (d-s)/m-th Taylor coefficient.
        const auto k = over(minus(degree, sequence.factor.exponent), sequence.argument.exponent);
        const auto function = sequence.function;
        const bool erf = function == Function::Erf || function == Function::Erfc;
        const bool odd = function == Function::Sin || function == Function::Sinh || function == Function::Si || erf;
        const bool even = function == Function::Cos || function == Function::Cosh;
        const bool alternating = function == Function::Cos || function == Function::Sin || function == Function::Si || erf;
        const auto two = index(2);
        const auto j = sequence.square_root ? times(two, k) : k;
        auto sign = one_;
        const auto p = k.number_properties();
        if (p) {
            if (!p->integer || (p->signbit && !p->zero) || (p->zero && function == Function::Expm1)) return zero_;
            if (p->zero && function == Function::Erfc) return sequence.factor.coefficient;
            if (odd || even) {
                const auto half = take(numbers::divmod(j, two, context()));
                if (odd == zero(half.remainder)) return zero_;
                if (alternating && !zero(take(numbers::divmod(half.quotient, two, context())).remainder))
                    sign = minus(zero_, one_);
            }
        } else {
            if (erf || function == Function::Si) throw Unsupported{};
            if (!zero(sequence.factor.exponent) || !zero(minus(sequence.argument.exponent, one_)) ||
                function == Function::Expm1) throw Unsupported{};
            if (sequence.square_root) {
                if (alternating) sign = raised(minus(zero_, one_), degree);
            } else if (alternating) {
                const auto pi = take(apply(Function::Acos, minus(zero_, one_), context()));
                sign = take(apply(function, over(times(pi, degree), two), context()));
            } else if (odd || even) {
                const auto parity = raised(minus(zero_, one_), degree);
                sign = over(odd ? minus(one_, parity) : plus(one_, parity), two);
            }
        }
        const auto factorial = erf ? over(minus(j, one_), two) : j;
        auto divisor = p ? take(numbers::factorial(factorial, context())) :
            take(apply(Function::Gamma, plus(j, one_), context()));
        auto numerator = times(sequence.factor.coefficient, sign);
        if (erf || function == Function::Si) divisor = times(j, divisor);
        if (erf) {
            const auto pi = call(Function::Acos, minus(zero_, one_));
            numerator = times(numerator, over(function == Function::Erf ? two : minus(zero_, two),
                call(Function::Sqrt, pi)));
        }
        if (!zero(k) && !zero(minus(sequence.argument.coefficient, one_)))
            numerator = times(numerator, raised(sequence.argument.coefficient, k));
        return over(numerator, divisor);
    }

    LaurentExpansion essential(const SparseSeries &sequence, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order) {
        const auto stride = minus(zero_, sequence.argument.exponent);
        auto degree = sequence.factor.exponent;
        const auto upper = index(positive_order), lower = minus(zero_, index(negative_order));
        if (take(numeric_compare(degree, upper, context())) > 0) {
            const auto offset = take(numbers::divmod(minus(degree, upper), stride, context())).remainder;
            degree = zero(offset) ? upper : minus(plus(upper, offset), stride);
        }
        auto result = zero_;
        const auto residue_degree = minus(zero_, one_);
        auto residue = negative_order ? zero_ : term(sequence, residue_degree);
        std::size_t count = 0;
        while (take(numeric_compare(degree, lower, context())) >= 0) {
            count = next(count);
            take(execution_.terms(count));
            const auto coefficient = term(sequence, degree);
            if (zero(minus(degree, residue_degree))) residue = coefficient;
            if (!zero(coefficient))
                result = plus(result, zero(degree) ? coefficient : times(coefficient, raised(distance, degree)));
            degree = minus(degree, stride);
        }
        return {std::move(result), LaurentSingularity::Essential, 0, std::move(residue), {}};
    }

    Regular holomorphic(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        // Cancel only after projection has proved every original divisor is a
        // nonzero polynomial and retained whether it vanishes at the center.
        try {
            Projection projection(variable_, context());
            auto fraction = projection.input(value);
            const auto n = valuation(fraction.numerator), d = valuation(fraction.denominator);
            if (d == fraction.denominator.size())
                throw Failure{ErrorCode::Domain, "zero series denominator"};
            if (n != fraction.numerator.size() && n < d) throw Unsupported{};
            const bool defined = projection.defined_at_zero();
            if (n == fraction.numerator.size()) return {zero_, defined};
            fraction.numerator.erase(fraction.numerator.begin(), fraction.numerator.begin() + d);
            fraction.denominator.erase(fraction.denominator.begin(), fraction.denominator.begin() + d);
            return {over(polynomial_.evaluated(fraction.numerator, variable_),
                polynomial_.evaluated(fraction.denominator, variable_)), defined};
        } catch (const Unsupported &) {
        }
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            if (query(value, Property::Finite) != Verdict::Proven) throw Unsupported{};
            return {value, true};
        }
        if (value.kind() == Kind::Negate) {
            auto child = holomorphic(take(value.child(0)));
            return {minus(zero_, child.value), child.defined_at_point};
        }
        if (value.kind() == Kind::Call && value.function()) {
            switch (*value.function()) {
            case Function::Sin: case Function::Cos: case Function::Exp:
            case Function::Sinh: case Function::Cosh: case Function::Expm1: break;
            case Function::Ln: case Function::Log10: case Function::Sqrt: break;
            default: throw Unsupported{};
            }
            auto argument = holomorphic(take(value.child(0)));
            if ((*value.function() == Function::Ln || *value.function() == Function::Log10 ||
                *value.function() == Function::Sqrt) &&
                query(at_zero(argument.value), Property::PrincipalLogInterior) != Verdict::Proven)
                throw Unsupported{};
            return {normal(take(apply(*value.function(), argument.value, context()))), argument.defined_at_point};
        }
        if (value.kind() == Kind::Power) {
            const auto exponent = normal(take(value.child(1)));
            const auto p = exponent.number_properties();
            if (!p || !p->integer) throw Unsupported{};
            auto base = holomorphic(take(value.child(0)));
            if ((p->zero || p->signbit) && query(at_zero(base.value), Property::Nonzero) != Verdict::Proven)
                throw Unsupported{};
            return {raised(base.value, exponent), base.defined_at_point};
        }
        switch (value.kind()) {
        case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide: break;
        default: throw Unsupported{};
        }
        auto left = holomorphic(take(value.child(0))), right = holomorphic(take(value.child(1)));
        const bool defined = left.defined_at_point && right.defined_at_point;
        switch (value.kind()) {
        case Kind::Add: return {plus(left.value, right.value), defined};
        case Kind::Subtract: return {minus(left.value, right.value), defined};
        case Kind::Multiply: return {times(left.value, right.value), defined};
        default:
            if (query(at_zero(right.value), Property::Nonzero) != Verdict::Proven) throw Unsupported{};
            return {over(left.value, right.value), defined};
        }
    }

    Meromorphic meromorphic(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        try {
            auto regular = holomorphic(value);
            return {std::move(regular.value), one_, regular.defined_at_point};
        } catch (const Unsupported &) {}
        if (value.kind() == Kind::Negate) {
            auto child = meromorphic(take(value.child(0)));
            child.numerator = minus(zero_, child.numerator);
            return child;
        }
        if (value.kind() == Kind::Power) {
            auto exponent = normal(take(value.child(1)));
            const auto p = exponent.number_properties();
            if (!p || !p->integer) throw Unsupported{};
            auto base = meromorphic(take(value.child(0)));
            if (p->zero || p->signbit) {
                const auto proof = query(at_zero(base.numerator), Property::Nonzero);
                if (proof == Verdict::Undetermined) throw Unsupported{};
                base.defined_at_point = base.defined_at_point && proof == Verdict::Proven;
            }
            if (p->zero) return {one_, one_, base.defined_at_point};
            if (p->signbit) {
                exponent = minus(zero_, exponent);
                std::swap(base.numerator, base.denominator);
            }
            return {raised(base.numerator, exponent), raised(base.denominator, exponent), base.defined_at_point};
        }
        const auto kind = value.kind();
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply && kind != Kind::Divide)
            throw Unsupported{};
        auto a = meromorphic(take(value.child(0))), b = meromorphic(take(value.child(1)));
        bool defined = a.defined_at_point && b.defined_at_point;
        if (kind == Kind::Divide) {
            const auto proof = query(at_zero(b.numerator), Property::Nonzero);
            if (proof == Verdict::Undetermined) throw Unsupported{};
            defined = defined && proof == Verdict::Proven;
            return {times(a.numerator, b.denominator), times(a.denominator, b.numerator), defined};
        }
        auto denominator = times(a.denominator, b.denominator);
        if (kind == Kind::Multiply)
            return {times(a.numerator, b.numerator), std::move(denominator), defined};
        auto left = times(a.numerator, b.denominator), right = times(b.numerator, a.denominator);
        return {kind == Kind::Add ? plus(left, right) : minus(left, right), std::move(denominator), defined};
    }

    Expression differentiated(const Expression &value) {
        auto derivative = take(detail::differentiate_with_conditions(value, variable_, context()));
        if (derivative.kind() == semantics::ResultKind::Unevaluated) throw Unsupported{};
        const auto replacement = take(rule(variable_, zero_, context()));
        for (const auto &condition : derivative.conditions()) {
            auto bound = take(semantics::substitute(condition, replacement, context()));
            if (!bound.scope && bound.property != Property::Periodic) bound.subject = normal(bound.subject);
            const auto proof = take(semantics::query(bound, context()));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty())
                throw Unsupported{};
        }
        return derivative.expression();
    }

    LaurentExpansion meromorphic_series(Meromorphic germ, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order, bool principal_part) {
        Coefficients denominator;
        auto derivative = germ.denominator, factorial = one_;
        std::optional<std::size_t> order, last;
        for (std::size_t k = 0;; k = next(k)) {
            step();
            take(execution_.terms(next(k)));
            take(execution_.nodes(1));
            auto coefficient = over(at_zero(derivative), factorial);
            denominator.push_back(coefficient);
            if (!order) {
                const auto proof = query(coefficient, Property::Nonzero);
                if (proof == Verdict::Undetermined) throw Unsupported{};
                if (proof == Verdict::Proven) {
                    order = k;
                    if (requested_ && negative_order > k)
                        return {zero_, LaurentSingularity::Regular, 0, zero_, {}};
                    last = polynomial_.sum(polynomial_.sum(k, requested_ ? k - negative_order : k), positive_order);
                    polynomial_.storage(next(*last));
                    denominator.reserve(next(*last));
                } else if (zero(derivative)) {
                    throw Failure{ErrorCode::Domain, "zero meromorphic denominator"};
                }
            }
            if ((last && k == *last) || zero(derivative)) break;
            derivative = differentiated(derivative);
            factorial = times(factorial, index(next(k)));
        }
        const auto d = *order, count = *last - d;
        auto numerator = taylor(germ.numerator, count);
        return rational({std::move(numerator), std::move(denominator)}, germ.defined_at_point,
            distance, negative_order, positive_order, principal_part);
    }

    Coefficients taylor(Expression value, std::size_t order, std::size_t offset = 0) {
        polynomial_.storage(next(order));
        Coefficients result;
        result.reserve(next(order));
        auto factorial = offset ? take(numbers::factorial(index(offset), context())) : one_;
        for (std::size_t k = 0; k <= order; ++k) {
            step();
            result.push_back(over(at_zero(value), factorial));
            if (k == order || zero(value)) break;
            value = differentiated(value);
            factorial = times(factorial, index(polynomial_.sum(offset, next(k))));
        }
        return result;
    }

    detail::Execution execution_;
    Expression variable_, center_;
    algebra::polynomial_detail::PolynomialWork polynomial_;
    Expression zero_, one_;
    std::vector<semantics::Condition> conditions_;
    std::optional<Expression> requested_;
    std::optional<Expression> log_variable_;
    bool negative_only_ = false;
    bool disk_ = false;
    enum class Path { Formal, Positive, Density };
    Path path_ = Path::Formal;
    bool punctured_ = false;
};
} // namespace

Outcome<std::optional<LaurentExpansion>> laurent_series(
    Expression value, Expression variable, Expression center,
    std::size_t negative_order, std::size_t positive_order, Context &context) {
    return algebra::polynomial_detail::recognized<LaurentExpansion>([&] {
        Expansion work(variable, std::move(center), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.run(std::move(value), negative_order, positive_order, false);
    });
}

Outcome<std::optional<SeriesExpansion>> series(
    Expression value, Expression variable, std::size_t order, Context &context) {
    return algebra::polynomial_detail::recognized<SeriesExpansion>([&] {
        Expansion work(variable, take(integer(0, context)), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.truncated(std::move(value), order);
    });
}

Outcome<std::optional<SeriesExpansion>> differentiate_series(
    Expression value, Expression variable, std::size_t order, Context &context) {
    return algebra::polynomial_detail::recognized<SeriesExpansion>([&] {
        Expansion work(variable, take(integer(0, context)), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.calculus(value, order, false);
    });
}

Outcome<std::optional<SeriesExpansion>> integrate_series(
    Expression value, Expression variable, std::size_t order, Context &context) {
    return algebra::polynomial_detail::recognized<SeriesExpansion>([&] {
        Expansion work(variable, take(integer(0, context)), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.calculus(value, order, true);
    });
}

Outcome<std::optional<SeriesExpansion>> inverse_series(
    Expression value, Expression variable, std::size_t order, Context &context) {
    return algebra::polynomial_detail::recognized<SeriesExpansion>([&] {
        Expansion work(variable, take(integer(0, context)), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.inverse(value, order);
    });
}

Outcome<std::optional<semantics::Result>> compare_scales(
    Expression left, Expression right, Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<semantics::Result>([&] {
        Expansion work(variable, take(integer(0, context)), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.comparison(left, right);
    });
}

Outcome<std::optional<semantics::Result>> series_detail::scale_limit(
    const Expression &value, const Expression &variable, Context &context) {
    return algebra::polynomial_detail::recognized<semantics::Result>([&] {
        Expansion work(variable, take(integer(0, context)), context);
        return work.limit(value);
    });
}

std::vector<detail::IntegralOrder> series_detail::integral_orders(
    const Expression &density, const Expression &variable, Context &context) {
    const std::vector<semantics::Condition> positive{{variable, Property::Positive}};
    detail::AssumptionScope scope(context, positive);
    return Expansion(variable, take(integer(0, context)), context).orders(density);
}

Outcome<std::optional<semantics::Result>> laurent_principal_part(
    Expression value, Expression variable, Expression center, Context &context) {
    return algebra::polynomial_detail::recognized<semantics::Result>([&] {
        Expansion work(variable, std::move(center), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.principal(std::move(value));
    });
}

Outcome<std::optional<semantics::Result>> series_coefficient(
    Expression value, Expression variable, Expression center, Expression index, Context &context) {
    return algebra::polynomial_detail::recognized<semantics::Result>([&] {
        Expansion work(variable, std::move(center), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.coefficient(std::move(value), std::move(index));
    });
}

} // namespace lmcas::analysis
