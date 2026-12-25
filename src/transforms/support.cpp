#include "internal.hpp"
#include "semantics/internal.hpp"
#include "semantics/scope.hpp"

#include <lmcas/inequalities.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>

namespace lmcas::analysis::transform_detail {

Work::Work(Context &context)
    : execution(context), zero(take(integer(0, context))), one(take(integer(1, context))) {}

void Work::input(const Expression &value, const Expression &variable) {
    take(detail::measure(value, execution));
    if (!(value.shape() == Shape{}))
        throw Failure{ErrorCode::InvalidArgument, "transform input must be scalar"};
    if (const auto number = value.number_properties(); number && !number->finite)
        throw Failure{ErrorCode::Domain, "transform input must be finite"};
    // Pointwise rounded arithmetic is not the analytic function of its stored coefficients.
    if (value.precision() && depends(value, variable)) throw Unsupported{};
}
void Work::variable(const Expression &value) {
    take(detail::measure(value, execution));
    if (value.kind() != Kind::Symbol)
        throw Failure{ErrorCode::InvalidArgument, "transform variable must be a symbol"};
}
void Work::variables(const Expression &input, const Expression &output) {
    variable(input);
    variable(output);
    if (take(detail::structural_equal(input, output, execution)))
        throw Failure{ErrorCode::InvalidArgument, "transform variables must be distinct"};
}
bool Work::depends(const Expression &value, const Expression &variable) {
    return take(detail::occurs_free(value, variable, execution));
}
bool Work::is(const Expression &value, std::int64_t integer) {
    const auto *stored = detail::number(value);
    if (!stored || !stored->is_finite()) return false;
    const auto expected = take(detail::Number::integer(integer, execution));
    return take(stored->compare(expected, execution)) == 0;
}
Expression Work::number(std::int64_t value) { return take(integer(value, context())); }
Expression Work::binary(Kind kind, const Expression &left, const Expression &right) {
    return take(detail::binary(kind, left, right, execution));
}
Expression Work::negative(const Expression &value) { return take(negate(value, context())); }
Expression Work::function(Function function, const Expression &value) { return take(apply(function, value, context())); }
Expression Work::pi() { return function(Function::Acos, number(-1)); }
Expression Work::replace(const Expression &value, const Expression &variable, const Expression &replacement) {
    return take(substitute(value, take(rule(variable, replacement, context())), context()));
}
void Work::append(std::vector<Condition> &conditions, Condition condition, bool sufficient) {
    take(execution.step());
    const auto proof = take(semantics::query(condition, context()));
    if (proof.verdict() != Verdict::Undetermined) {
        if (proof.verdict() == Verdict::Disproven) {
            if (sufficient) throw Unsupported{};
            throw Failure{ErrorCode::Domain, "transform premise is false"};
        }
        for (const auto &premise : proof.conditions()) append(conditions, premise, sufficient);
        return;
    }
    for (const auto &old : conditions) {
        take(execution.step());
        if (take(semantics::detail::condition_equal(old, condition, execution, false))) {
            if (old.truth != condition.truth) {
                if (sufficient) throw Unsupported{};
                throw Failure{ErrorCode::Domain, "transform premises conflict"};
            }
            return;
        }
    }
    take(execution.terms(conditions.size() + 1));
    conditions.push_back(std::move(condition));
}
void Work::premise(std::vector<Condition> &conditions, Expression value, Property property, bool sufficient) {
    append(conditions, {std::move(value), property, true}, sufficient);
}
void Work::merge(Transform &left, Transform right, Kind operation) {
    left.value = binary(operation, left.value, right.value);
    for (auto &condition : right.conditions) append(left.conditions, std::move(condition));
    for (auto &condition : right.region) append(left.region, std::move(condition), true);
}
static void measure_result(const Transform &result, detail::Execution &execution) {
    std::size_t count = 0;
    const auto measure = [&](const Expression &value) {
        take(detail::measure(value, execution));
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution.limits().max_output_nodes - count)
            throw Failure{ErrorCode::ResourceLimit, "transform output budget exhausted"};
        count += size;
    };
    measure(result.value);
    for (const auto *conditions : {&result.conditions, &result.region})
        for (const auto &condition : *conditions)
            take(semantics::detail::measure_condition(condition, execution, count));
}

Transform Work::finish(Transform result) {
    measure_result(result, execution);
    return result;
}

std::pair<Expression, Expression> Work::split(const Expression &value, const Expression &variable) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (!depends(value, variable)) return {value, one};
    if (value.kind() == Kind::Negate) {
        auto parts = split(take(value.child(0)), variable);
        parts.first = negative(parts.first);
        return parts;
    }
    if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide) return {one, value};
    auto left = split(take(value.child(0)), variable);
    auto right = split(take(value.child(1)), variable);
    const auto combine = [&](const Expression &a, const Expression &b) {
        if (is(b, 1) && b.precision() == 0) return a;
        if (value.kind() == Kind::Multiply && is(a, 1) && a.precision() == 0) return b;
        return binary(value.kind(), a, b);
    };
    return {combine(left.first, right.first), combine(left.second, right.second)};
}
std::optional<Expression> Work::linear(const Expression &value, const Expression &variable) {
    auto parts = split(value, variable);
    if (take(detail::structural_equal(parts.second, variable, execution))) return parts.first;
    return std::nullopt;
}
std::optional<std::pair<Expression, Expression>> Work::affine(
    const Expression &value, const Expression &variable, const Expression &basis) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (!depends(value, variable)) return std::pair<Expression, Expression>{zero, value};
    if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
        auto left = affine(take(value.child(0)), variable, basis);
        auto right = affine(take(value.child(1)), variable, basis);
        if (left && right) return std::pair<Expression, Expression>{
            binary(value.kind(), left->first, right->first),
            binary(value.kind(), left->second, right->second)};
    } else {
        auto parts = split(value, variable);
        if (take(detail::structural_equal(parts.second, basis, execution)))
            return std::pair<Expression, Expression>{parts.first, zero};
    }
    return std::nullopt;
}
std::optional<Expression> Work::exponent(const Expression &value, const Expression &variable) {
    if (take(detail::structural_equal(value, variable, execution))) return one;
    if (value.kind() != Kind::Power ||
        !take(detail::structural_equal(take(value.child(0)), variable, execution))) return std::nullopt;
    return take(value.child(1));
}
std::optional<Expression> Work::degree(const Expression &value, const Expression &variable) {
    const auto power = exponent(value, variable);
    if (!power) return std::nullopt;
    const auto *stored = detail::number(*power);
    if (!stored || !stored->is_finite() || !stored->is_integer() || stored->is_negative()) return std::nullopt;
    return take(detail::make_number(stored->exact_integer(execution), execution));
}
std::optional<Expression> Work::gaussian(const Expression &value, const Expression &variable) {
    if (value.function() != Function::Exp) return std::nullopt;
    auto parts = split(take(value.child(0)), variable);
    const auto power = degree(parts.second, variable);
    if (power && is(*power, 2)) return negative(parts.first);
    // Polynomial recognition also accepts an exact square written as x*x.
    const auto polynomial = take(algebra::coefficients(take(value.child(0)), variable,
        algebra::CoefficientDomain::Symbolic, context()));
    if (polynomial && polynomial->conditions.empty() && polynomial->coefficients.size() == 3 &&
        is(polynomial->coefficients[0], 0) && is(polynomial->coefficients[1], 0))
        return negative(polynomial->coefficients[2]);
    return std::nullopt;
}
std::optional<Expression> Work::decay(const Expression &value, const Expression &variable) {
    if (value.function() != Function::Exp) return std::nullopt;
    auto parts = split(take(value.child(0)), variable);
    if (parts.second.function() == Function::Abs &&
        take(detail::structural_equal(take(parts.second.child(0)), variable, execution)))
        return negative(parts.first);
    return std::nullopt;
}
std::vector<SignalPiece> Work::pieces(const Expression &value, const Expression &variable,
    SignalDomain domain, Transform &result) {
    detail::AssumptionScope coordinate(context(), variable, BindingDomain::Real);
    const bool unilateral = domain != SignalDomain::Real;
    const bool sequence = domain == SignalDomain::Sequence;
    const auto lower = unilateral ? zero : take(infinity(InfinitySign::Negative, context()));
    const auto upper = take(infinity(InfinitySign::Positive, context()));
    auto remaining = take(sets::interval_union({take(sets::interval(lower, upper, unilateral, false, context()))}, context()));
    std::vector<SignalPiece> pieces;
    const auto endpoint = [&](const Expression &point, bool start, bool closed) {
        const auto *number = detail::number(point);
        if (!number) throw Unsupported{};
        if (!number->is_finite()) return point;
        const auto op = start == closed ? Function::Ceil : Function::Floor;
        auto bound = take(detail::make_number(number->integer_image(op, execution), execution));
        return closed ? bound : binary(start ? Kind::Add : Kind::Subtract, bound, one);
    };
    const auto collect = [&](const Expression &active, const Expression *body) {
        for (std::size_t j = 0; j < active.child_count(); ++j) {
            const auto interval = take(active.child(j));
            auto a = take(interval.child(0)), b = take(interval.child(1));
            if (sequence) {
                const auto closure = *interval.interval_closure();
                a = endpoint(a, true, closure.lower_closed);
                b = endpoint(b, false, closure.upper_closed);
                if (take(numeric_compare(a, b, context())) > 0) continue;
            } else if (take(numeric_equal(a, b, context()))) continue;
            if (!body) throw Unsupported{};
            take(execution.terms(pieces.size() + 1));
            pieces.push_back({*body, std::move(a), std::move(b)});
        }
    };
    for (std::size_t i = 0; i < value.child_count() && remaining.child_count(); i += 2) {
        take(execution.step());
        auto active = remaining;
        if (i + 1 < value.child_count()) {
            const auto guard = take(value.child(i + 1));
            if (guard.kind() != Kind::Relation) throw Unsupported{};
            auto difference = binary(Kind::Subtract, take(guard.child(0)), take(guard.child(1)));
            if (sequence) {
                // A pole of a guard at an integer is not a false predicate.
                const auto p = take(algebra::coefficients(difference, variable,
                    algebra::CoefficientDomain::Symbolic, context()));
                if (!p || !p->conditions.empty()) throw Unsupported{};
            }
            solve::InequalityRelation relation;
            switch (*guard.relation_op()) {
            case RelationOp::Equal: case RelationOp::NotEqual:
                if (!sequence) throw Unsupported{};
                difference = binary(Kind::Power, difference, number(2));
                relation = *guard.relation_op() == RelationOp::Equal ?
                    solve::InequalityRelation::LessEqual : solve::InequalityRelation::Greater;
                break;
            case RelationOp::Less: relation = solve::InequalityRelation::Less; break;
            case RelationOp::LessEqual: relation = solve::InequalityRelation::LessEqual; break;
            case RelationOp::Greater: relation = solve::InequalityRelation::Greater; break;
            case RelationOp::GreaterEqual: relation = solve::InequalityRelation::GreaterEqual; break;
            default: throw Unsupported{};
            }
            const auto region = take(solve::rational_inequality(difference, variable, relation, context()));
            if (!region) throw Unsupported{};
            for (const auto &condition : region->conditions) append(result.conditions, condition);
            // Ordered branches only see points not selected by earlier guards.
            auto selected = take(sets::intersect(remaining, region->intervals, context()));
            auto rest = take(sets::difference(remaining, region->intervals, context()));
            if (!selected || !rest) throw Unsupported{};
            active = std::move(*selected);
            remaining = std::move(*rest);
        }
        const auto body = take(value.child(i));
        if (!is(body, 0)) collect(active, &body);
    }
    if (value.child_count() % 2 == 0 && remaining.child_count()) {
        if (!sequence) throw Unsupported{};
        collect(remaining, nullptr);
    }
    return pieces;
}

// Integral of P(u) exp(rate*(origin-u)) over a finite interval.
Expression Work::moment(const Expression &polynomial, const Expression &variable,
    const Expression &lower, const Expression &upper, const Expression &rate,
    const Expression &origin, Transform &result) {
    auto p = take(algebra::coefficients(polynomial, variable, algebra::CoefficientDomain::Symbolic, context()));
    if (!p) throw Unsupported{};
    for (const auto &condition : p->conditions) append(result.conditions, condition);
    auto &coefficients = p->coefficients;
    if (coefficients.empty()) return zero;
    const auto nonzero = take(semantics::resolve(take(semantics::query(rate, Property::Nonzero, context())), context()));
    const auto at = [&](const Expression &point, bool primitive) {
        if (is(point, 0)) return primitive ? zero : coefficients.front();
        auto value = zero;
        for (std::size_t i = coefficients.size(); i != 0; --i) {
            take(execution.step());
            const auto &coefficient = coefficients[i - 1];
            auto term = primitive && i > 1 ?
                binary(Kind::Divide, coefficient, take(numbers::from_unsigned(i, context()))) : coefficient;
            if (is(value, 0)) value = term;
            else {
                if (!is(point, 1)) value = binary(Kind::Multiply, value, point);
                if (!is(term, 0)) value = binary(Kind::Add, value, term);
            }
        }
        return primitive ? binary(Kind::Multiply, point, value) : value;
    };
    auto area = zero;
    if (nonzero != Verdict::Proven) {
        area = binary(Kind::Subtract, at(upper, true), at(lower, true));
        if (nonzero == Verdict::Disproven) return area;
    }
    // Solve rate*Q - Q' = P in descending degree, so the primitive is
    // -exp(rate*(origin-u))*Q(u). Keep division inside the nonzero branch.
    for (std::size_t i = coefficients.size(); i != 0; --i) {
        auto &term = coefficients[i - 1];
        if (i < coefficients.size()) {
            const auto derivative = i == 1 ? coefficients[i] :
                binary(Kind::Multiply, take(numbers::from_unsigned(i, context())), coefficients[i]);
            term = is(term, 0) ? derivative : binary(Kind::Add, term, derivative);
        }
        term = binary(Kind::Divide, term, rate);
    }
    const auto endpoint = [&](const Expression &point) {
        const auto q = at(point, false);
        if (is(q, 0) || take(detail::structural_equal(origin, point, execution))) return q;
        auto delta = is(origin, 0) ? negative(point) :
            is(point, 0) ? origin : binary(Kind::Subtract, origin, point);
        const auto factor = function(Function::Exp, binary(Kind::Multiply, rate, delta));
        return is(q, 1) ? factor : binary(Kind::Multiply, q, factor);
    };
    auto value = binary(Kind::Subtract, endpoint(lower), endpoint(upper));
    if (nonzero == Verdict::Proven) return value;
    const auto dc = take(relations::relation(RelationOp::Equal, rate, zero, context()));
    return take(piecewise({{area, dc}}, std::move(value), context()));
}

Transform compact_transform(const Expression &value, const Expression &variable,
    const Expression &spectral, Work &work, bool fourier) {
    Transform result{work.zero, {}, {}};
    const auto pieces = work.pieces(value, variable, fourier ? SignalDomain::Real : SignalDomain::Nonnegative, result);
    if (fourier) work.premise(result.region, spectral, Property::Real, true);
    const auto rate = fourier ? work.binary(Kind::Multiply,
        take(complex(work.zero, work.one, work.context())), spectral) : spectral;
    for (const auto &piece : pieces) {
        for (const auto *point : {&piece.lower, &piece.upper})
            if (const auto n = point->number_properties(); n && !n->finite) throw Unsupported{};
        auto term = work.zero;
        if (fourier && !work.depends(piece.value, variable)) {
            work.premise(result.conditions, piece.value, Property::Finite);
            const auto width = work.binary(Kind::Subtract, piece.upper, piece.lower);
            const auto two = work.number(2);
            const auto half = work.binary(Kind::Divide, width, two);
            const auto center = work.binary(Kind::Divide, work.binary(Kind::Add, piece.upper, piece.lower), two);
            auto scale = work.binary(Kind::Multiply, two, piece.value);
            if (!work.is(center, 0))
                scale = work.binary(Kind::Multiply, scale, work.function(Function::Exp,
                    work.binary(Kind::Multiply, work.negative(center), rate)));
            const auto sine = work.function(Function::Sin, work.binary(Kind::Multiply, half, spectral));
            const auto dc = take(relations::relation(RelationOp::Equal, spectral, work.zero, work.context()));
            term = take(piecewise({{work.binary(Kind::Multiply, width, piece.value), dc}},
                work.binary(Kind::Divide, work.binary(Kind::Multiply, scale, sine), spectral), work.context()));
        } else {
            term = work.moment(piece.value, variable, piece.lower, piece.upper, rate, work.zero, result);
        }
        result.value = work.is(result.value, 0) ? term : work.binary(Kind::Add, result.value, term);
    }
    return result;
}

Expression Work::real_bound(const Expression &value, bool exponential) {
    const auto real = take(semantics::query(value, Property::Real, context()));
    if (take(semantics::resolve(real, context())) == Verdict::Proven) return exponential ? value : zero;
    if (value.kind() == Kind::Complex) {
        const auto component = take(value.child(exponential ? 0 : 1));
        return exponential ? component : function(Function::Abs, component);
    }
    return exponential ? function(Function::RealPart, value) :
        function(Function::Abs, function(Function::ImagPart, value));
}
void Work::positive_rate(Transform &result, const Expression &rate) {
    const auto real = take(semantics::query(rate, Property::Real, context()));
    if (real.verdict() != Verdict::Proven) throw Unsupported{};
    for (const auto &condition : real.conditions()) append(result.conditions, condition);
    const auto positive = take(semantics::query(rate, Property::Positive, context()));
    if (positive.verdict() == Verdict::Disproven) throw Divergent{};
    for (const auto &condition : positive.conditions()) append(result.conditions, condition);
    if (positive.verdict() == Verdict::Undetermined) {
        take(execution.terms(result.conditions.size() + 1));
        result.conditions.push_back({rate, Property::Positive, true});
    }
}
void Work::laplace_region(Transform &result, const Expression &spectral, const Expression &bound) {
    if (!complex_spectrum) premise(result.region, spectral, Property::Real, true);
    const auto axis = complex_spectrum ? real_bound(spectral, true) : spectral;
    premise(result.region, is(bound, 0) ? axis : binary(Kind::Subtract, axis, bound), Property::Positive, true);
}
void Work::z_region(Transform &result, const Expression &spectral, const Expression &base) {
    premise(result.region, binary(Kind::Subtract, function(Function::Abs, spectral),
        function(Function::Abs, base)), Property::Positive, true);
}

std::optional<Transform> linearity(const Expression &value, const Expression &variable,
    const Expression &spectral, Work &work, Strategy strategy) {
    if (work.is(value, 0)) return Transform{value, {}, {}};
    if (value.kind() == Kind::Add || value.kind() == Kind::NaryAdd || value.kind() == Kind::Subtract) {
        try {
            auto left = strategy(take(value.child(0)), variable, spectral, work);
            const auto operation = value.kind() == Kind::Subtract ? Kind::Subtract : Kind::Add;
            for (std::size_t i = 1; i < value.child_count(); ++i)
                work.merge(left, strategy(take(value.child(i)), variable, spectral, work), operation);
            return left;
        } catch (const Divergent &) {
            // Divergent summands can cancel; linearity alone cannot decide the sum.
            throw Unsupported{};
        }
    }
    if (value.kind() == Kind::Negate) {
        auto result = strategy(take(value.child(0)), variable, spectral, work);
        result.value = work.negative(result.value);
        return result;
    }
    if (work.depends(value, variable)) {
        auto parts = work.split(value, variable);
        if (!work.is(parts.first, 1) || parts.first.precision() != 0) {
            auto result = [&] {
                try { return strategy(parts.second, variable, spectral, work); }
                catch (const Divergent &) {
                    if (take(semantics::query(parts.first, Property::Nonzero, work.context())).verdict() != Verdict::Proven)
                        throw Unsupported{};
                    throw;
                }
            }();
            work.premise(result.conditions, parts.first, Property::Finite);
            result.value = work.binary(Kind::Multiply, parts.first, result.value);
            return result;
        }
    }
    return std::nullopt;
}
Outcome<std::optional<Transform>> run(Expression value, Expression input, Expression output,
    Context &context, Strategy strategy, bool discrete) {
    return evaluate(context, "transform integral diverges", [&](Work &work) {
        work.variables(input, output);
        work.input(value, input);
        if (strategy == laplace_core || strategy == inverse_laplace_core) {
            // Choose once, before a frequency shift introduces a fresh symbol.
            const auto &spectral = strategy == laplace_core ? output : input;
            if (const auto *assumptions = context.assumptions()) {
                for (const auto &fact : assumptions->facts()) {
                    take(work.execution.step());
                    if (!fact.truth || fact.property != Property::Complex ||
                        !take(detail::structural_equal(fact.subject, spectral, work.execution))) continue;
                    const auto real = take(semantics::query(spectral, Property::Real, context));
                    work.complex_spectrum = take(semantics::resolve(real, context)) != Verdict::Proven;
                    break;
                }
            }
        }
        std::vector<Condition> index_facts;
        if (discrete) index_facts.push_back({input, Property::Integer, true});
        detail::AssumptionScope index_scope(context, index_facts);
        return strategy(value, input, output, work);
    });
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> evaluate_transform(Expression held, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<Transform>> {
        using transform_detail::take;
        try {
            detail::Execution execution(context);
            take(detail::measure(held, execution));
            if (held.kind() != ExpressionKind::Transform)
                return Failure{ErrorCode::InvalidArgument, "held transform required"};
            const auto &source = *detail::binding_variable(held);
            const auto &children = detail::compound(*detail::ExpressionAccess::get(held))->children;
            if (!(children[0].shape() == Shape{}) || !(children[1].shape() == Shape{}))
                return std::optional<Transform>{};
            auto variable = take(detail::fresh_variable("__transform_source", {&held}, execution));
            auto body = [&] {
                detail::AssumptionScope scope(context, source, held.binding_scope()->domain);
                return take(substitute(children[0], take(rule(source, variable, context)), context));
            }();
            const bool symbolic_target = children[1].kind() == ExpressionKind::Symbol;
            auto target = symbolic_target ? children[1] :
                take(detail::fresh_variable("__transform_target", {&held, &variable}, execution));
            auto result = [&]() -> Outcome<std::optional<Transform>> {
                detail::AssumptionScope scope(context, variable, held.binding_scope()->domain);
                switch (*held.transform_type()) {
                case TransformType::Laplace: return laplace(body, variable, target, context);
                case TransformType::InverseLaplace: return inverse_laplace(body, variable, target, context);
                case TransformType::Fourier: return fourier(body, variable, target, context);
                case TransformType::InverseFourier: return inverse_fourier(body, variable, target, context);
                case TransformType::ZTransform: return z_transform(body, variable, target, context);
                }
                return Failure{ErrorCode::InternalInvariant, "invalid transform type"};
            }();
            if (!result || !result.value()) return result;
            auto &answer = *result.value();
            const auto replace = [&](const Rule &replacement) {
                answer.value = take(substitute(std::move(answer.value), replacement, context));
                for (auto *conditions : {&answer.conditions, &answer.region})
                    for (auto &condition : *conditions)
                        condition = take(semantics::substitute(std::move(condition), replacement, context));
            };
            replace(take(rule(variable, source, context)));
            if (!symbolic_target) replace(take(rule(target, children[1], context)));
            transform_detail::measure_result(answer, execution);
            return result;
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::analysis
