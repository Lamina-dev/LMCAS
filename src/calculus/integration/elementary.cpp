#include "primitive.hpp"
#include "core/profile.hpp"

#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>

#include <algorithm>
#include <limits>
#include <unordered_map>

namespace lmcas::calculus::primitive_detail {
namespace {
using Kind = ExpressionKind;
using semantics::Property;

Expression small(ConditionalWork &work, int value) {
    if (value == 0) return work.zero();
    if (value == 1) return work.one();
    return take(integer(value, work.context()));
}

Expression power(ConditionalWork &work, const Expression &value, int exponent) {
    return work.arithmetic(Kind::Power, value, small(work, exponent));
}

bool equal(RealPrimitiveWork &work, const Expression &left, const Expression &right) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    const auto proof = take(semantics::equivalent(left, right, work.context()));
    if (proof.verdict() != semantics::Verdict::Proven) return false;
    for (const auto &condition : proof.conditions()) {
        const auto premise = take(semantics::query(condition, work.context()));
        if (premise.verdict() != semantics::Verdict::Proven || !premise.conditions().empty()) return false;
    }
    return true;
}

bool is_zero(ConditionalWork &work, const Expression &value) {
    if (const auto *number = detail::number(value)) return number->is_zero();
    detail::AssumptionScope scope(work.context(), work.conditions());
    const auto proof = take(semantics::query(value, Property::Zero, work.context()));
    return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
}

template<class Candidate>
std::optional<Expression> trial_primitive(RealPrimitiveWork &work, const Expression &source,
    Candidate candidate) {
    std::optional<Expression> result;
    std::vector<semantics::Condition> conditions;
    try {
        detail::AssumptionScope scope(work.context(), work.conditions());
        RealPrimitiveWork trial(work.context(), &work);
        result = candidate(trial);
        if (!result) return std::nullopt;
        RealPrimitiveWork selected(work.context());
        selected.input(source);
        selected.input(*result);
        conditions = selected.release_conditions();
    } catch (const Unsupported &) {
        return std::nullopt;
    } catch (const Failure &failure) {
        if (failure.code == ErrorCode::Domain) return std::nullopt;
        throw;
    }
    for (const auto &condition : conditions) work.append(condition);
    return result;
}

bool unary_supported(Function function) {
    switch (function) {
    case Function::Exp: case Function::Expm1: case Function::Sin: case Function::Cos:
    case Function::Tan: case Function::Cot: case Function::Sec: case Function::Csc:
    case Function::Sinh: case Function::Cosh: case Function::Tanh:
    case Function::Ln: case Function::Log10: case Function::Log1p:
    case Function::Asin: case Function::Acos: case Function::Atan:
    case Function::Asinh: case Function::Acosh: case Function::Atanh:
    case Function::Si: case Function::Ci: case Function::Ei: case Function::E1: case Function::Li:
    case Function::Erf: case Function::Erfc: case Function::Digamma:
    case Function::LambertW: case Function::LambertWMinusOne:
    case Function::EllipticE: case Function::EllipticK:
    case Function::Abs: case Function::Sqrt: return true;
    default: return false;
    }
}

Expression unary_primitive(RealPrimitiveWork &work, Function function, const Expression &u) {
    const auto &one = work.one();
    switch (function) {
    case Function::Exp: return work.function(Function::Exp, u);
    case Function::Expm1:
        return work.arithmetic(Kind::Subtract, work.function(Function::Exp, u), u);
    case Function::Sin: return work.negative(work.function(Function::Cos, u));
    case Function::Cos: return work.function(Function::Sin, u);
    case Function::Tan: return work.negative(work.logarithm(work.function(Function::Cos, u)));
    case Function::Cot: return work.logarithm(work.function(Function::Sin, u));
    case Function::Sec:
        return work.logarithm(work.arithmetic(Kind::Add,
            work.function(Function::Sec, u), work.function(Function::Tan, u)));
    case Function::Csc:
        return work.negative(work.logarithm(work.arithmetic(Kind::Add,
            work.function(Function::Csc, u), work.function(Function::Cot, u))));
    case Function::Sinh: return work.function(Function::Cosh, u);
    case Function::Cosh: return work.function(Function::Sinh, u);
    case Function::Tanh: return work.function(Function::Ln, work.function(Function::Cosh, u));
    case Function::Erf: case Function::Erfc: {
        const auto product = work.arithmetic(Kind::Multiply, u, work.function(function, u));
        const auto pi = work.function(Function::Acos, work.negative(one));
        const auto tail = work.arithmetic(Kind::Divide, work.function(Function::Exp,
            work.negative(power(work, u, 2))), work.function(Function::Sqrt, pi));
        return work.arithmetic(function == Function::Erf ? Kind::Add : Kind::Subtract, product, tail);
    }
    case Function::Digamma:
        return work.logarithm(work.function(Function::Gamma, u));
    case Function::LambertW: case Function::LambertWMinusOne: {
        const auto w = work.function(function, u);
        const auto polynomial = work.arithmetic(Kind::Add, one,
            work.arithmetic(Kind::Subtract, power(work, w, 2), w));
        return work.arithmetic(Kind::Multiply, polynomial, work.function(Function::Exp, w));
    }
    case Function::EllipticE: case Function::EllipticK: {
        auto e = work.function(Function::EllipticE, u);
        const auto k = work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Subtract, one, u),
            work.function(Function::EllipticK, u));
        if (function == Function::EllipticE)
            e = work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Add, one, u), e);
        auto integral = work.arithmetic(Kind::Multiply, small(work, 2), work.arithmetic(Kind::Subtract, e, k));
        return function == Function::EllipticK ? integral : work.arithmetic(Kind::Divide, integral, small(work, 3));
    }
    case Function::Si: case Function::Ci: case Function::Ei: case Function::E1: case Function::Li: {
        auto product = work.arithmetic(Kind::Multiply, u, work.function(function, u));
        if (function == Function::Si)
            return work.arithmetic(Kind::Add, product, work.function(Function::Cos, u));
        if (function == Function::Ci)
            return work.arithmetic(Kind::Subtract, product, work.function(Function::Sin, u));
        if (function == Function::Li) {
            return work.arithmetic(Kind::Subtract, product, work.function(Function::Ei,
                work.arithmetic(Kind::Multiply, small(work, 2), work.function(Function::Ln, u))));
        }
        return work.arithmetic(Kind::Subtract, product,
            work.function(Function::Exp, function == Function::Ei ? u : work.negative(u)));
    }
    case Function::Abs:
        work.require(u, Property::Real);
        return work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Multiply, u, work.function(Function::Abs, u)), small(work, 2));
    case Function::Sqrt:
        work.require(u, Property::Positive);
        return work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Multiply, small(work, 2),
                work.arithmetic(Kind::Multiply, u, work.function(Function::Sqrt, u))), small(work, 3));
    case Function::Ln: case Function::Log10: {
        work.require(u, Property::Positive);
        const auto result = work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, u, work.function(Function::Ln, u)), u);
        return function == Function::Ln ? result : work.arithmetic(Kind::Divide, result,
            work.function(Function::Ln, small(work, 10)));
    }
    case Function::Log1p: {
        const auto shifted = work.arithmetic(Kind::Add, one, u);
        work.require(shifted, Property::Positive);
        return work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, shifted, work.function(Function::Log1p, u)), u);
    }
    case Function::Asin: case Function::Acos: {
        const auto radicand = work.arithmetic(Kind::Subtract, one, power(work, u, 2));
        work.require(radicand, Property::Positive);
        return work.arithmetic(function == Function::Asin ? Kind::Add : Kind::Subtract,
            work.arithmetic(Kind::Multiply, u, work.function(function, u)),
            work.function(Function::Sqrt, radicand));
    }
    case Function::Atan:
        return work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, u, work.function(function, u)),
            work.arithmetic(Kind::Divide, work.function(Function::Ln,
                work.arithmetic(Kind::Add, one, power(work, u, 2))), small(work, 2)));
    case Function::Asinh: case Function::Acosh: {
        const auto radicand = work.arithmetic(function == Function::Asinh ? Kind::Add : Kind::Subtract,
            power(work, u, 2), one);
        if (function == Function::Acosh)
            work.require(work.arithmetic(Kind::Subtract, u, one), Property::Positive);
        return work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, u, work.function(function, u)),
            work.function(Function::Sqrt, radicand));
    }
    case Function::Atanh: {
        const auto radicand = work.arithmetic(Kind::Subtract, one, power(work, u, 2));
        work.require(radicand, Property::Positive);
        return work.arithmetic(Kind::Add,
            work.arithmetic(Kind::Multiply, u, work.function(function, u)),
            work.arithmetic(Kind::Divide, work.function(Function::Ln, radicand), small(work, 2)));
    }
    default: throw Unsupported{};
    }
}

Expression power_primitive(RealPrimitiveWork &work, const Expression &base, const Expression &exponent) {
    const auto next = work.arithmetic(Kind::Add, exponent, work.one());
    if (is_zero(work, next)) return work.logarithm(base);
    work.require(next, Property::Nonzero);
    const auto number = exponent.number_properties();
    const auto integer = number ? number->integer : [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        return take(semantics::query(exponent, Property::Integer, work.context())).verdict() ==
            semantics::Verdict::Proven;
    }();
    if (!integer) work.require(base, Property::Nonnegative);
    else {
        const auto nonnegative = number ? !number->signbit : [&] {
            detail::AssumptionScope scope(work.context(), work.conditions());
            return take(semantics::query(exponent, Property::Nonnegative, work.context())).verdict() ==
                semantics::Verdict::Proven;
        }();
        if (!nonnegative) work.require(base, Property::Nonzero);
    }
    return work.arithmetic(Kind::Divide, work.arithmetic(Kind::Power, base, next), next);
}

std::optional<Expression> function_power(RealPrimitiveWork &work, const Expression &value,
    const Expression &multiplier, const Expression &variable);

std::optional<Expression> chain_candidate(RealPrimitiveWork &work, const Expression &factor,
    const Expression &multiplier, const Expression &variable) {
    const auto function = factor.function();
    if (factor.kind() == Kind::Power) {
        const auto base = take(factor.child(0)), exponent = take(factor.child(1));
        if (!work.depends(exponent, variable)) {
            const auto change = work.differentiate(base, variable);
            if (is_zero(work, change))
                return !work.depends(multiplier, variable) ?
                    work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Multiply, factor, multiplier), variable) :
                    work.arithmetic(Kind::Multiply, factor, work.primitive(multiplier, variable));
            const auto scale = chain_scale(work, multiplier, change, variable);
            if (scale) return work.arithmetic(Kind::Multiply, *scale, power_primitive(work, base, exponent));
        }
    } else if (function == Function::Log && factor.child_count() == 2 &&
               !work.depends(take(factor.child(1)), variable)) {
        const auto argument = take(factor.child(0)), base = take(factor.child(1));
        const auto change = work.differentiate(argument, variable);
        if (is_zero(work, change))
            return !work.depends(multiplier, variable) ?
                work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Multiply, factor, multiplier), variable) :
                work.arithmetic(Kind::Multiply, factor, work.primitive(multiplier, variable));
        const auto scale = chain_scale(work, multiplier, change, variable);
        if (scale) {
            work.require(base, Property::Positive);
            const auto logarithm = work.function(Function::Ln, base);
            work.require(logarithm, Property::Nonzero);
            return work.arithmetic(Kind::Divide, work.arithmetic(Kind::Multiply, *scale,
                unary_primitive(work, Function::Ln, argument)), logarithm);
        }
    } else if (function && factor.child_count() == 1 && unary_supported(*function)) {
        const auto argument = take(factor.child(0));
        const auto change = work.differentiate(argument, variable);
        if (is_zero(work, change))
            return !work.depends(multiplier, variable) ?
                work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Multiply, factor, multiplier), variable) :
                work.arithmetic(Kind::Multiply, factor, work.primitive(multiplier, variable));
        if (*function == Function::Sqrt) {
            const auto weighted = work.arithmetic(Kind::Multiply, multiplier, argument);
            if (const auto scale = chain_scale(work, weighted, change, variable))
                return work.arithmetic(Kind::Multiply,
                    work.arithmetic(Kind::Multiply, small(work, 2), *scale), factor);
        }
        const auto scale = chain_scale(work, multiplier, change, variable);
        if (scale) return work.arithmetic(Kind::Multiply, *scale, unary_primitive(work, *function, argument));
    }
    return std::nullopt;
}

std::optional<Expression> chain_primitive(RealPrimitiveWork &work, const Expression &factor,
    const Expression &multiplier, const Expression &variable) {
    const auto source = take(detail::binary(Kind::Multiply, factor, multiplier, work.execution()));
    if (factor.kind() == Kind::Power) {
        if (auto result = trial_primitive(work, source, [&](RealPrimitiveWork &trial) {
            return function_power(trial, factor, multiplier, variable);
        })) return result;
    }
    if (auto result = trial_primitive(work, source, [&](RealPrimitiveWork &trial) {
        return chain_candidate(trial, factor, multiplier, variable);
    })) return result;
    if (!factor.function() || !unary_supported(*factor.function())) return std::nullopt;
    return trial_primitive(work, source, [&](RealPrimitiveWork &trial) -> std::optional<Expression> {
        const auto scale = chain_scale(trial, multiplier, trial.differentiate(factor, variable), variable);
        if (!scale) return std::nullopt;
        return trial.arithmetic(Kind::Multiply, *scale,
            trial.arithmetic(Kind::Divide, power(trial, factor, 2), small(trial, 2)));
    });
}

std::optional<Expression> exponential_product(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable) {
    auto exponential = work.one(), coefficient = work.one(), slope = work.zero();
    std::optional<Expression> circular;
    bool found = false;
    const auto collect = [&](const auto &self, const Expression &term, bool inverse) -> bool {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (term.kind() == Kind::Multiply)
            return self(self, take(term.child(0)), inverse) && self(self, take(term.child(1)), inverse);
        if (term.kind() == Kind::Divide)
            return self(self, take(term.child(0)), inverse) && self(self, take(term.child(1)), !inverse);
        if (!work.depends(term, variable)) {
            coefficient = work.arithmetic(inverse ? Kind::Divide : Kind::Multiply, coefficient, term);
            return true;
        }
        Expression base = term, exponent = work.one();
        if (term.kind() == Kind::Power) {
            base = take(term.child(0));
            exponent = take(term.child(1));
            if (work.depends(exponent, variable)) return false;
        }
        if (base.function() == Function::Exp) {
            auto change = work.differentiate(take(base.child(0)), variable);
            if (work.depends(change, variable)) return false;
            change = work.arithmetic(Kind::Multiply, exponent, change);
            slope = work.arithmetic(inverse ? Kind::Subtract : Kind::Add, slope, change);
            exponential = work.arithmetic(inverse ? Kind::Divide : Kind::Multiply, exponential, term);
            found = true;
            return true;
        }
        if (!inverse && !circular &&
            (term.function() == Function::Sin || term.function() == Function::Cos)) {
            circular = term;
            return true;
        }
        return false;
    };
    if (!collect(collect, value, false) || !found) return std::nullopt;
    auto frequency = work.zero();
    if (circular) {
        frequency = work.differentiate(take(circular->child(0)), variable);
        if (work.depends(frequency, variable)) return std::nullopt;
        work.require(slope, Property::Real);
        work.require(frequency, Property::Real);
    }
    const auto constant = [&] {
        return work.arithmetic(Kind::Multiply, work.substitute(value, variable, work.zero()), variable);
    };
    const auto primitive = [&](const Expression &divisor, const auto &regular) -> Expression {
        if (is_zero(work, divisor)) return constant();
        const auto known = [&] {
            detail::AssumptionScope scope(work.context(), work.conditions());
            return take(semantics::query(divisor, Property::Nonzero, work.context()));
        }();
        if (known.verdict() == semantics::Verdict::Proven && known.conditions().empty())
            return regular(work);
        const auto selected = [&] {
            const std::vector<semantics::Condition> chart{{divisor, Property::Nonzero}};
            detail::AssumptionScope scope(work.context(), chart);
            RealPrimitiveWork trial(work.context(), &work);
            return regular(trial);
        }();
        if (circular) {
            // Separate real-rate guards expose both zero rates on the constant chart.
            const auto rate_guard = take(relations::relation(RelationOp::NotEqual, slope, work.zero(), work.context()));
            const auto frequency_guard = take(relations::relation(RelationOp::NotEqual, frequency, work.zero(), work.context()));
            return take(piecewise({{selected, rate_guard}, {selected, frequency_guard}}, constant(), work.context()));
        }
        const auto guard = take(relations::relation(RelationOp::NotEqual, divisor, work.zero(), work.context()));
        return take(piecewise({{selected, guard}}, constant(), work.context()));
    };
    if (!circular)
        return primitive(slope, [&](RealPrimitiveWork &trial) {
            return trial.arithmetic(Kind::Divide, value, slope);
        });
    const auto argument = take(circular->child(0));
    const auto denominator = work.arithmetic(Kind::Add, power(work, slope, 2), power(work, frequency, 2));
    return primitive(denominator, [&](RealPrimitiveWork &trial) {
        const bool sine = circular->function() == Function::Sin;
        const auto companion = trial.function(sine ? Function::Cos : Function::Sin, argument);
        const auto numerator = trial.arithmetic(sine ? Kind::Subtract : Kind::Add,
            trial.arithmetic(Kind::Multiply, slope, *circular),
            trial.arithmetic(Kind::Multiply, frequency, companion));
        return trial.arithmetic(Kind::Multiply, coefficient, trial.arithmetic(Kind::Divide,
            trial.arithmetic(Kind::Multiply, exponential, numerator), denominator));
    });
}

int trig_degree(ConditionalWork &work, const Expression &exponent) {
    const auto *number = detail::number(exponent);
    if (exponent.precision() || !number || !exponent.number_properties()->integer) return -1;
    if (take(number->compare(*detail::number(work.zero()), work.execution())) < 0 ||
        take(number->compare(*detail::number(small(work, std::numeric_limits<int>::max())), work.execution())) >= 0)
        return -1;
    const auto degree = take(numbers::to_uint64(exponent, work.context()));
    return degree ? static_cast<int>(*degree) : -1;
}

Expression sin_cos_primitive(RealPrimitiveWork &work, const Expression &u, int m, int n) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!m && !n) return u;
    const auto sine = work.function(Function::Sin, u), cosine = work.function(Function::Cos, u);
    if (m == 1) return work.negative(work.arithmetic(Kind::Divide,
        power(work, cosine, n + 1), small(work, n + 1)));
    if (m >= 2) {
        const auto first = work.negative(work.arithmetic(Kind::Multiply,
            power(work, sine, m - 1), power(work, cosine, n + 1)));
        const auto rest = work.arithmetic(Kind::Multiply, small(work, m - 1),
            sin_cos_primitive(work, u, m - 2, n));
        return work.arithmetic(Kind::Divide, work.arithmetic(Kind::Add, first, rest), small(work, m + n));
    }
    if (n == 1) return sine;
    return work.arithmetic(Kind::Divide, work.arithmetic(Kind::Add,
        work.arithmetic(Kind::Multiply, sine, power(work, cosine, n - 1)),
        work.arithmetic(Kind::Multiply, small(work, n - 1), sin_cos_primitive(work, u, 0, n - 2))),
        small(work, n));
}

Expression trig_power_primitive(RealPrimitiveWork &work, Function function, const Expression &u, int degree) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!degree) return u;
    if (degree == 1) return unary_primitive(work, function, u);
    if (function == Function::Sin) return sin_cos_primitive(work, u, degree, 0);
    if (function == Function::Cos) return sin_cos_primitive(work, u, 0, degree);
    const auto previous = trig_power_primitive(work, function, u, degree - 2);
    if (function == Function::Tan || function == Function::Cot) {
        auto first = work.arithmetic(Kind::Divide,
            power(work, work.function(function, u), degree - 1), small(work, degree - 1));
        if (function == Function::Cot) first = work.negative(first);
        return work.arithmetic(Kind::Subtract, first, previous);
    }
    const auto companion = work.function(function == Function::Sec ? Function::Tan : Function::Cot, u);
    auto first = work.arithmetic(Kind::Multiply,
        power(work, work.function(function, u), degree - 2), companion);
    if (function == Function::Csc) first = work.negative(first);
    return work.arithmetic(Kind::Divide, work.arithmetic(Kind::Add, first,
        work.arithmetic(Kind::Multiply, small(work, degree - 2), previous)), small(work, degree - 1));
}

std::optional<Expression> function_power(RealPrimitiveWork &work, const Expression &value,
    const Expression &multiplier, const Expression &variable) {
    if (value.kind() != Kind::Power) return std::nullopt;
    const auto base = take(value.child(0)), exponent = take(value.child(1));
    if (!base.function() || base.child_count() != 1) return std::nullopt;
    const auto function = *base.function();
    const auto u = take(base.child(0));
    const int degree = trig_degree(work, exponent);
    const auto properties = exponent.number_properties();
    const int reciprocal_degree = (function == Function::Sin || function == Function::Cos) &&
        properties && properties->integer && properties->signbit ?
        trig_degree(work, work.negative(exponent)) : -1;
    const bool circular = function == Function::Sin || function == Function::Cos ||
        function == Function::Tan || function == Function::Cot || function == Function::Sec || function == Function::Csc;
    const bool logarithmic = function == Function::Ln && degree >= 2;
    const bool inverse = equal(work, exponent, small(work, -1));
    const bool inverse_square = equal(work, exponent, small(work, -2));
    if (!(circular && degree >= 2) && !logarithmic && reciprocal_degree < 1 &&
        !((inverse || inverse_square) && (function == Function::Sinh || function == Function::Cosh)))
        return std::nullopt;
    const auto slope = work.differentiate(u, variable);
    if (is_zero(work, slope))
        return !work.depends(multiplier, variable) ?
            work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Multiply, value, multiplier), variable) :
            work.arithmetic(Kind::Multiply, value, work.primitive(multiplier, variable));
    if ((function == Function::Sin || function == Function::Cos) && (degree >= 2 || reciprocal_degree >= 3) &&
        !work.depends(slope, variable)) {
        detail::AssumptionScope scope(work.context(), work.conditions());
        const auto known = take(semantics::query(slope, Property::Nonzero, work.context()));
        if (known.verdict() != semantics::Verdict::Proven || !known.conditions().empty()) return std::nullopt;
    }
    const auto scale = chain_scale(work, multiplier, slope, variable);
    if (!scale) return std::nullopt;
    Expression primitive = u;
    if (reciprocal_degree >= 1)
        primitive = trig_power_primitive(work, function == Function::Sin ? Function::Csc : Function::Sec,
            u, reciprocal_degree);
    else if (circular && degree >= 2) primitive = trig_power_primitive(work, function, u, degree);
    else if (logarithmic) {
        work.require(u, Property::Positive);
        for (int n = 1; n <= degree; ++n) {
            work.step();
            primitive = work.arithmetic(Kind::Subtract,
                work.arithmetic(Kind::Multiply, u, power(work, base, n)),
                work.arithmetic(Kind::Multiply, small(work, n), primitive));
        }
    } else if (inverse_square) {
        primitive = function == Function::Cosh ? work.function(Function::Tanh, u) :
            work.negative(work.arithmetic(Kind::Divide, work.function(Function::Cosh, u), base));
    } else if (function == Function::Cosh) {
        primitive = work.function(Function::Atan, work.function(Function::Sinh, u));
    } else {
        primitive = work.logarithm(work.function(Function::Tanh,
            work.arithmetic(Kind::Divide, u, small(work, 2))));
    }
    return work.arithmetic(Kind::Multiply, primitive, *scale);
}

Expression harmonic_normal(ConditionalWork &work, const Expression &value) {
    const auto reduced = take(semantics::detail::polynomial_normal_form(value, work.context()));
    for (const auto &condition : reduced.conditions()) work.append(condition);
    return work.normal(reduced.expression());
}

void append_harmonic(ConditionalWork &work, Harmonics &terms, Expression factor,
    Expression coefficient, const Expression *variable = nullptr) {
    if (factor.function() == Function::Sin || factor.function() == Function::Cos) {
        const auto function = *factor.function();
        auto argument = harmonic_normal(work, take(factor.child(0)));
        auto opposite = harmonic_normal(work, work.negative(argument));
        if (take(detail::structural_compare(opposite, argument, work.execution())) < 0) {
            argument = std::move(opposite);
            if (function == Function::Sin) coefficient = work.negative(coefficient);
        }
        const auto image = take(detail::circular_image(function, argument, work.execution()));
        factor = image.value ? work.normal(*image.value) :
            take(detail::make_call(function, {argument}, work.execution()));
    }
    if ((factor.function() != Function::Sin && factor.function() != Function::Cos) ||
        (variable && !work.depends(factor, *variable))) {
        coefficient = work.arithmetic(Kind::Multiply, coefficient, factor);
        factor = work.one();
    }
    for (auto &old : terms) {
        work.step();
        if (!same_structure(old.factor, factor)) continue;
        old.coefficient = work.arithmetic(Kind::Add, old.coefficient, coefficient);
        return;
    }
    take(work.execution().terms(terms.size() + 1));
    terms.push_back({std::move(factor), std::move(coefficient)});
}

bool has_harmonic(const Expression &value, ConditionalWork &work) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.function() == Function::Sin || value.function() == Function::Cos) return true;
    if (value.function() || value.binding_scope()) return false;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (has_harmonic(take(value.child(i)), work)) return true;
    return false;
}

Harmonics harmonic_product(const Harmonics &left, const Harmonics &right, ConditionalWork &work) {
    Harmonics result;
    for (const auto &a : left) for (const auto &b : right) {
        work.step();
        auto coefficient = work.arithmetic(Kind::Multiply, a.coefficient, b.coefficient);
        if (const auto *number = detail::number(coefficient); number && number->is_zero()) continue;
        if (same_structure(a.factor, work.one())) {
            append_harmonic(work, result, b.factor, std::move(coefficient));
        } else if (same_structure(b.factor, work.one())) {
            append_harmonic(work, result, a.factor, std::move(coefficient));
        } else {
            const auto expanded = take(detail::circular_product(a.factor, b.factor, work.execution()));
            if (!expanded) throw Unsupported{};
            for (const auto &term : harmonic_terms(*expanded, work))
                append_harmonic(work, result, term.factor,
                    work.arithmetic(Kind::Multiply, coefficient, term.coefficient));
        }
    }
    return result;
}

} // namespace

Harmonics harmonic_terms(const Expression &value, ConditionalWork &work) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.precision() || value.binding_scope()) throw Unsupported{};
    if (value.function() == Function::Sin || value.function() == Function::Cos) {
        Harmonics result;
        append_harmonic(work, result, value, work.one());
        return result;
    }
    if (!has_harmonic(value, work)) return {{work.one(), value}};
    const auto kind = value.kind();
    if (kind == Kind::Negate) {
        auto result = harmonic_terms(take(value.child(0)), work);
        for (auto &term : result) term.coefficient = work.negative(term.coefficient);
        return result;
    }
    if (kind == Kind::Power) {
        int degree = trig_degree(work, take(value.child(1)));
        if (degree < 0) throw Unsupported{};
        auto base = harmonic_terms(take(value.child(0)), work);
        Harmonics result{{work.one(), work.one()}};
        while (degree) {
            work.step();
            if (degree % 2) result = harmonic_product(result, base, work);
            degree /= 2;
            if (degree) base = harmonic_product(base, base, work);
        }
        return result;
    }
    if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::NaryAdd &&
        kind != Kind::Multiply && kind != Kind::NaryMultiply && kind != Kind::Divide) throw Unsupported{};
    auto result = harmonic_terms(take(value.child(0)), work);
    for (std::size_t i = 1; i < value.child_count(); ++i) {
        const auto child = take(value.child(i));
        if (kind == Kind::Divide) {
            if (has_harmonic(child, work)) throw Unsupported{};
            for (auto &term : result)
                term.coefficient = work.arithmetic(Kind::Divide, term.coefficient, child);
        } else {
            auto right = harmonic_terms(child, work);
            if (kind == Kind::Multiply || kind == Kind::NaryMultiply) {
                result = harmonic_product(result, right, work);
            } else {
                for (const auto &term : right)
                    append_harmonic(work, result, term.factor,
                        kind == Kind::Subtract ? work.negative(term.coefficient) : term.coefficient);
            }
        }
    }
    return result;
}

namespace {
Expression circular_rational(const Expression &value, ConditionalWork &work) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.precision() || value.binding_scope()) throw Unsupported{};
    std::vector<Expression> children;
    for (std::size_t i = 0; i < value.child_count(); ++i) {
        const auto child = take(value.child(i));
        auto mapped = circular_rational(child, work);
        if (children.empty() && !same_structure(child, mapped)) {
            take(work.execution().terms(value.child_count()));
            children.reserve(value.child_count());
            for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
            children.push_back(std::move(mapped));
        } else if (!children.empty()) {
            children.push_back(std::move(mapped));
        }
    }
    auto mapped = !children.empty() ?
        take(detail::rebuild_structure(value, detail::Children(std::move(children)), work.execution())) : value;
    if (mapped.function() == Function::Atan) {
        const auto argument = work.normal(take(mapped.child(0)));
        const auto *number = detail::number(argument);
        if (number && !argument.precision() && number->is_finite()) {
            if (number->is_zero()) return work.zero();
            const auto absolute = number->is_negative() ? work.negative(argument) : argument;
            if (same_structure(absolute, work.one())) {
                // Principal atan(1) = pi/4, atan(-1) = -pi/4.
                auto angle = work.arithmetic(Kind::Divide,
                    work.function(Function::Acos, small(work, -1)), small(work, 4));
                return number->is_negative() ? work.negative(angle) : angle;
            }
        }
        return mapped;
    }
    if (mapped.function() != Function::Sin && mapped.function() != Function::Cos) return mapped;
    const auto function = *mapped.function();
    const auto argument = harmonic_normal(work, take(mapped.child(0)));
    const auto find = [&](const auto &self, const Expression &source) -> std::optional<Expression> {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (source.function() == Function::Atan) return source;
        if (source.function() || source.binding_scope()) return std::nullopt;
        for (std::size_t i = 0; i < source.child_count(); ++i)
            if (auto found = self(self, take(source.child(i)))) return found;
        return std::nullopt;
    };
    const auto angle = find(find, argument);
    if (!angle) return work.function(function, argument);
    const auto t = take(detail::fresh_variable("_primitive_angle", {&argument}, work.execution()));
    const auto polynomial = take(lmcas::substitute(argument, take(rule(*angle, t, work.context())), work.context()));
    const auto affine = take(algebra::coefficients(polynomial, t,
        algebra::CoefficientDomain::Symbolic, work.context()));
    if (!affine || affine->coefficients.size() != 2) return work.function(function, argument);
    for (const auto &condition : affine->conditions) work.append(condition);
    const auto multiple = work.normal(affine->coefficients[1]);
    const auto properties = multiple.number_properties();
    if (!properties || !properties->integer || !properties->finite || multiple.precision())
        return work.function(function, argument);
    int degree = trig_degree(work, properties->signbit ? work.negative(multiple) : multiple);
    if (degree < 0 || degree % 2) return work.function(function, argument);
    const auto u = take(angle->child(0));
    const auto real = take(semantics::query(u, Property::Real, work.context()));
    if (real.verdict() != semantics::Verdict::Proven || !real.conditions().empty())
        return work.function(function, argument);
    const auto square = power(work, u, 2);
    const auto denominator = work.arithmetic(Kind::Add, work.one(), square);
    work.require(denominator, Property::Positive);
    auto sine = work.arithmetic(Kind::Divide,
        work.arithmetic(Kind::Multiply, small(work, 2), u), denominator);
    auto cosine = work.arithmetic(Kind::Divide,
        work.arithmetic(Kind::Subtract, work.one(), square), denominator);
    auto s = work.zero(), c = work.one();
    // Compose the rational double-angle pair by binary powering.
    const auto compose = [&](const Expression &sa, const Expression &ca,
                             const Expression &sb, const Expression &cb) {
        return std::pair<Expression, Expression>{
            work.arithmetic(Kind::Add, work.arithmetic(Kind::Multiply, sa, cb),
                work.arithmetic(Kind::Multiply, ca, sb)),
            work.arithmetic(Kind::Subtract, work.arithmetic(Kind::Multiply, ca, cb),
                work.arithmetic(Kind::Multiply, sa, sb))};
    };
    degree /= 2;
    while (degree) {
        work.step();
        if (degree % 2) {
            auto pair = compose(s, c, sine, cosine);
            s = std::move(pair.first); c = std::move(pair.second);
        }
        degree /= 2;
        if (degree) {
            auto pair = compose(sine, cosine, sine, cosine);
            sine = std::move(pair.first); cosine = std::move(pair.second);
        }
    }
    if (properties->signbit) s = work.negative(s);
    const auto phase = affine->coefficients[0];
    if (is_zero(work, phase)) return function == Function::Sin ? s : c;
    const auto phase_sine = circular_rational(take(apply(Function::Sin, phase, work.context())), work);
    const auto phase_cosine = circular_rational(take(apply(Function::Cos, phase, work.context())), work);
    return function == Function::Sin ?
        work.arithmetic(Kind::Add, work.arithmetic(Kind::Multiply, s, phase_cosine),
            work.arithmetic(Kind::Multiply, c, phase_sine)) :
        work.arithmetic(Kind::Subtract, work.arithmetic(Kind::Multiply, c, phase_cosine),
            work.arithmetic(Kind::Multiply, s, phase_sine));
}

bool polynomial_factor(RealPrimitiveWork &work, const Expression &value, const Expression &variable) {
    try {
        algebra::polynomial_detail::PolynomialWork exact(
            variable, algebra::CoefficientDomain::Symbolic, work.context());
        exact.exact_tree(value, true);
    } catch (const Unsupported &) {
        return false;
    }
    const auto recognize = [&](const auto &self, const Expression &term) -> bool {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (!work.depends(term, variable)) return true;
        switch (term.kind()) {
        case Kind::Symbol: return true;
        case Kind::Negate: return self(self, take(term.child(0)));
        case Kind::Add: case Kind::Subtract: case Kind::Multiply:
            return self(self, take(term.child(0))) && self(self, take(term.child(1)));
        case Kind::Power: {
            const auto properties = take(term.child(1)).number_properties();
            return properties && properties->integer && !properties->signbit &&
                self(self, take(term.child(0)));
        }
        case Kind::Divide:
            if (!work.depends(take(term.child(1)), variable)) return self(self, take(term.child(0)));
            break;
        default: return false;
        }
        return static_cast<bool>(take(algebra::coefficients(term, variable,
            algebra::CoefficientDomain::Symbolic, work.context())));
    };
    return recognize(recognize, value);
}

std::optional<Expression> trig_product(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable) {
    if (value.kind() == Kind::Multiply) {
        const auto left = take(value.child(0)), right = take(value.child(1));
        if (left.function() && right.function() && left.child_count() == 1 && right.child_count() == 1) {
            const auto a = *left.function(), b = *right.function();
            const bool sec = (a == Function::Sec && b == Function::Tan) || (b == Function::Sec && a == Function::Tan);
            const bool csc = (a == Function::Csc && b == Function::Cot) || (b == Function::Csc && a == Function::Cot);
            if ((sec || csc) && equal(work, take(left.child(0)), take(right.child(0)))) {
                const auto u = take(left.child(0)), slope = work.differentiate(u, variable);
                if (work.depends(slope, variable)) return std::nullopt;
                if (is_zero(work, slope)) return work.arithmetic(Kind::Multiply, value, variable);
                work.require(slope, Property::Nonzero);
                auto primitive = work.function(sec ? Function::Sec : Function::Csc, u);
                if (csc) primitive = work.negative(primitive);
                return work.arithmetic(Kind::Divide, primitive, slope);
            }
        }
    }
    auto coefficient = work.one();
    std::vector<std::pair<Expression, int>> factors;
    const auto collect = [&](const auto &self, const Expression &term, bool inverse) -> bool {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (term.precision() && work.depends(term, variable)) return false;
        if (term.kind() == Kind::Multiply || term.kind() == Kind::Divide)
            return self(self, take(term.child(0)), inverse) &&
                self(self, take(term.child(1)), inverse != (term.kind() == Kind::Divide));
        if (term.kind() == Kind::Negate) {
            coefficient = work.negative(coefficient);
            return self(self, take(term.child(0)), inverse);
        }
        auto base = term;
        int degree = 1;
        if (term.kind() == Kind::Power) {
            base = take(term.child(0));
            degree = trig_degree(work, take(term.child(1)));
        }
        if (!inverse && !base.precision() && degree >= 0 &&
            (base.function() == Function::Sin || base.function() == Function::Cos)) {
            RealPrimitiveWork witness(work.context(), &work);
            if (witness.depends(witness.differentiate(take(base.child(0)), variable), variable)) return false;
            take(work.execution().terms(factors.size() + 1));
            factors.emplace_back(base, degree);
            return true;
        }
        if (inverse && work.depends(term, variable)) return false;
        coefficient = work.arithmetic(inverse ? Kind::Divide : Kind::Multiply, coefficient, term);
        return true;
    };
    if (!collect(collect, value, false) || factors.empty()) return std::nullopt;
    if (factors.size() == 1 && factors.front().second <= 1) return std::nullopt;
    if (!polynomial_factor(work, coefficient, variable)) return std::nullopt;
    std::vector<Harmonic> harmonics{{work.one(), coefficient}};
    for (const auto &factor : factors) {
        for (int degree = 0; degree < factor.second; ++degree) {
            work.step();
            std::vector<Harmonic> next;
            const auto append = [&](const Expression &call, const Expression &scale) {
                auto harmonic = call, coefficient = scale;
                if (harmonic.function() == Function::Sin || harmonic.function() == Function::Cos) {
                    const auto function = *harmonic.function();
                    const auto affine = take(algebra::coefficients(take(harmonic.child(0)), variable,
                        algebra::CoefficientDomain::Symbolic, work.context()));
                    if (!affine || affine->coefficients.size() > 2) throw Unsupported{};
                    for (const auto &condition : affine->conditions) work.append(condition);
                    auto phase = affine->coefficients.empty() ? work.zero() : affine->coefficients[0];
                    auto frequency = affine->coefficients.size() < 2 ? work.zero() : affine->coefficients[1];
                    const auto properties = frequency.number_properties();
                    if ((properties && properties->signbit) || frequency.kind() == Kind::Negate) {
                        frequency = work.negative(frequency);
                        phase = work.negative(phase);
                        if (function == Function::Sin) coefficient = work.negative(coefficient);
                    }
                    const auto argument = work.arithmetic(Kind::Add,
                        work.arithmetic(Kind::Multiply, frequency, variable), phase);
                    harmonic = work.function(function, argument);
                }
                append_harmonic(work, next, std::move(harmonic), std::move(coefficient), &variable);
            };
            const auto expand = [&](const auto &self, const Expression &term, Expression scale) -> void {
                detail::Recursion recursion(work.execution());
                if (!recursion) throw recursion.error();
                work.step();
                if (term.kind() == Kind::Add || term.kind() == Kind::Subtract) {
                    self(self, take(term.child(0)), scale);
                    self(self, take(term.child(1)), term.kind() == Kind::Subtract ? work.negative(scale) : scale);
                } else if (term.kind() == Kind::Negate) {
                    self(self, take(term.child(0)), work.negative(scale));
                } else if (term.kind() == Kind::Divide && !work.depends(take(term.child(1)), variable)) {
                    self(self, take(term.child(0)), work.arithmetic(Kind::Divide, scale, take(term.child(1))));
                } else if (term.kind() == Kind::Multiply && !work.depends(take(term.child(0)), variable)) {
                    self(self, take(term.child(1)), work.arithmetic(Kind::Multiply, scale, take(term.child(0))));
                } else if (term.kind() == Kind::Multiply && !work.depends(take(term.child(1)), variable)) {
                    self(self, take(term.child(0)), work.arithmetic(Kind::Multiply, scale, take(term.child(1))));
                } else if (!work.depends(term, variable)) {
                    append(work.one(), work.arithmetic(Kind::Multiply, scale, term));
                } else if (term.function() == Function::Sin || term.function() == Function::Cos) {
                    const auto call = work.normal(term);
                    if (work.depends(call, variable) &&
                        (call.function() == Function::Sin || call.function() == Function::Cos))
                        append(call, scale);
                    else self(self, call, scale);
                } else throw Unsupported{};
            };
            for (const auto &term : harmonics) {
                if (is_zero(work, term.coefficient)) continue;
                if (same_structure(term.factor, work.one())) append(factor.first, term.coefficient);
                else {
                    const auto product = take(detail::circular_product(term.factor, factor.first, work.execution()));
                    if (!product) return std::nullopt;
                    expand(expand, *product, term.coefficient);
                }
            }
            harmonics = std::move(next);
        }
    }
    auto result = work.zero();
    struct Frequency { Expression slope, primitive, constant; };
    std::vector<Frequency> frequencies;
    for (const auto &term : harmonics) {
        if (is_zero(work, term.coefficient)) continue;
        if (same_structure(term.factor, work.one())) {
            result = work.arithmetic(Kind::Add, result, work.direct_primitive(term.coefficient, variable));
            continue;
        }
        RealPrimitiveWork witness(work.context(), &work);
        const auto argument = take(term.factor.child(0));
        const auto slope = witness.differentiate(argument, variable);
        const auto constant = [&] {
            const auto polynomial = work.direct_primitive(term.coefficient, variable);
            const auto phase = work.substitute(argument, variable, work.zero());
            return work.arithmetic(Kind::Multiply, polynomial, work.function(*term.factor.function(), phase));
        };
        if (is_zero(work, slope)) {
            result = work.arithmetic(Kind::Add, result, constant());
            continue;
        }
        const auto primitive = [&] {
            const std::vector<semantics::Condition> chart{{slope, Property::Nonzero}};
            detail::AssumptionScope scope(work.context(), chart);
            RealPrimitiveWork trial(work.context(), &work);
            const auto selected = trial.polynomial_product(term.coefficient, term.factor, variable);
            if (!selected) throw Unsupported{};
            return *selected;
        }();
        const auto known = take(semantics::query(slope, Property::Nonzero, work.context()));
        if (known.verdict() == semantics::Verdict::Proven && known.conditions().empty())
            result = work.arithmetic(Kind::Add, result, primitive);
        else {
            const auto group = std::find_if(frequencies.begin(), frequencies.end(), [&](const auto &frequency) {
                RealPrimitiveWork trial(work.context(), &work);
                const auto scale = chain_scale(trial, slope, frequency.slope, variable);
                if (!scale) return false;
                const auto properties = scale->number_properties();
                if (!properties || !properties->finite || properties->zero) return false;
                for (const auto &condition : trial.conditions()) {
                    const auto proof = take(semantics::query(condition, work.context()));
                    if (proof.verdict() != semantics::Verdict::Proven || !proof.conditions().empty()) return false;
                }
                return true;
            });
            if (group == frequencies.end()) {
                take(work.execution().terms(frequencies.size() + 1));
                frequencies.push_back({slope, primitive, constant()});
            } else {
                group->primitive = take(detail::make_compound(Kind::Add,
                    {group->primitive, primitive}, 0, 0, 0, work.execution()));
                group->constant = work.arithmetic(Kind::Add, group->constant, constant());
            }
        }
    }
    for (const auto &frequency : frequencies) {
        const auto guard = take(relations::relation(RelationOp::NotEqual, frequency.slope, work.zero(), work.context()));
        result = work.arithmetic(Kind::Add, result,
            take(piecewise({{frequency.primitive, guard}}, frequency.constant, work.context())));
    }
    return result;
}

std::optional<Expression> product_substitution(RealPrimitiveWork &work, const Expression &value,
    const Expression &multiplier, const Expression &variable) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.kind() == Kind::Multiply) {
        const auto left = take(value.child(0)), right = take(value.child(1));
        const auto source = take(detail::binary(Kind::Multiply, value, multiplier, work.execution()));
        if (auto result = trial_primitive(work, source, [&](RealPrimitiveWork &trial) {
            return product_substitution(trial, left,
                trial.arithmetic(Kind::Multiply, multiplier, right), variable);
        })) return result;
        return trial_primitive(work, source, [&](RealPrimitiveWork &trial) {
            return product_substitution(trial, right,
                trial.arithmetic(Kind::Multiply, multiplier, left), variable);
        });
    }
    return chain_primitive(work, value, multiplier, variable);
}

std::optional<Expression> elementary_candidate(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable) {
    work.step();
    if (!work.depends(value, variable)) return work.arithmetic(Kind::Multiply, value, variable);
    if (value.function() == Function::Sqrt) {
        const auto square = take(value.child(0));
        if (square.kind() == Kind::Power && equal(work, take(square.child(1)), small(work, 2))) {
            const auto argument = take(square.child(0));
            const auto slope = work.differentiate(argument, variable);
            if (!work.depends(slope, variable)) {
                if (is_zero(work, slope)) return work.arithmetic(Kind::Multiply, value, variable);
                work.require(argument, Property::Real);
                work.require(slope, Property::Nonzero);
                return work.arithmetic(Kind::Divide, unary_primitive(work, Function::Abs, argument), slope);
            }
        }
    }
    if (value.kind() == Kind::Power) {
        const auto base = take(value.child(0)), exponent = take(value.child(1));
        if (!work.depends(base, variable) && work.depends(exponent, variable)) {
            const auto slope = work.differentiate(exponent, variable);
            if (!work.depends(slope, variable)) {
                if (is_zero(work, slope) || equal(work, base, work.one()))
                    return work.arithmetic(Kind::Multiply, value, variable);
                work.require(base, Property::Positive);
                const auto logarithm = work.function(Function::Ln, base);
                work.require(logarithm, Property::Nonzero);
                work.require(slope, Property::Nonzero);
                return work.arithmetic(Kind::Divide, value, work.arithmetic(Kind::Multiply, slope, logarithm));
            }
        }
    }
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide || value.kind() == Kind::Power ||
        value.function() == Function::Exp) {
        if (auto result = trial_primitive(work, value, [&](RealPrimitiveWork &trial) {
            return exponential_product(trial, value, variable);
        })) return result;
    }
    if (value.kind() == Kind::Power || value.kind() == Kind::Call)
        if (auto result = chain_primitive(work, value, work.one(), variable)) return result;
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide || value.kind() == Kind::Power) {
        if (auto result = trial_primitive(work, value, [&](RealPrimitiveWork &trial) {
            return trig_product(trial, value, variable);
        })) return result;
    }
    if (value.kind() == Kind::Multiply) {
        if (auto result = product_substitution(work, value, work.one(), variable)) return result;
    }
    if (value.kind() == Kind::Divide) {
        const auto numerator = take(value.child(0)), denominator = take(value.child(1));
        if (!work.depends(denominator, variable)) return std::nullopt;
        const auto inverse = work.arithmetic(Kind::Power, denominator, small(work, -1));
        if (auto result = chain_primitive(work, inverse, numerator, variable)) return result;
        if (auto result = product_substitution(work, numerator, inverse, variable)) return result;
    }
    return std::nullopt;
}

bool parts_function(Function function) {
    switch (function) {
    case Function::Ln: case Function::Log10: case Function::Log1p:
    case Function::Asin: case Function::Acos: case Function::Atan:
    case Function::Asinh: case Function::Acosh: case Function::Atanh: return true;
    default: return false;
    }
}

bool parts_factor(RealPrimitiveWork &work, const Expression &value, const Expression &variable) {
    if (value.precision() || value.binding_scope() || !work.depends(value, variable)) return false;
    if (value.kind() == Kind::Power) {
        const auto exponent = take(value.child(1));
        const auto properties = exponent.number_properties();
        return properties && properties->integer && properties->finite && !properties->signbit &&
            !properties->zero && !exponent.precision() && parts_factor(work, take(value.child(0)), variable);
    }
    if (value.function() && (parts_function(*value.function()) || value.function() == Function::Exp))
        return true;
    return polynomial_factor(work, value, variable);
}

struct PartsRank {
    Expression hard;
    Expression polynomial;
};

PartsRank parts_rank(RealPrimitiveWork &work, const Expression &value, const Expression &variable) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, variable)) return {work.zero(), work.zero()};
    if (same_structure(value, variable)) return {work.zero(), work.one()};
    const auto maximum = [&](const Expression &left, const Expression &right) {
        const auto difference = work.arithmetic(Kind::Subtract, left, right);
        const auto properties = difference.number_properties();
        if (!properties) throw Unsupported{};
        return properties->signbit ? right : left;
    };
    if (value.function()) {
        auto hard = work.zero();
        for (std::size_t i = 0; i < value.child_count(); ++i)
            hard = work.arithmetic(Kind::Add, hard, parts_rank(work, take(value.child(i)), variable).hard);
        if (parts_function(*value.function()) || value.function() == Function::Exp)
            hard = work.arithmetic(Kind::Add, hard, work.one());
        return {hard, work.zero()};
    }
    if (value.kind() == Kind::Power) {
        auto rank = parts_rank(work, take(value.child(0)), variable);
        const auto exponent = take(value.child(1));
        const auto properties = exponent.number_properties();
        if (properties && properties->integer && !properties->signbit && !exponent.precision())
            return {work.arithmetic(Kind::Multiply, rank.hard, exponent),
                work.arithmetic(Kind::Multiply, rank.polynomial, exponent)};
        return {rank.hard, work.zero()};
    }
    if (value.kind() == Kind::Negate) return parts_rank(work, take(value.child(0)), variable);
    if (value.kind() == Kind::Add || value.kind() == Kind::Subtract || value.kind() == Kind::NaryAdd ||
        value.kind() == Kind::Multiply || value.kind() == Kind::NaryMultiply || value.kind() == Kind::Divide) {
        if (!value.child_count()) return {work.zero(), work.zero()};
        auto left = parts_rank(work, take(value.child(0)), variable);
        for (std::size_t i = 1; i < value.child_count(); ++i) {
            auto right = parts_rank(work, take(value.child(i)), variable);
            if (value.kind() == Kind::Add || value.kind() == Kind::Subtract || value.kind() == Kind::NaryAdd)
                left = {maximum(left.hard, right.hard), maximum(left.polynomial, right.polynomial)};
            else
                left = {work.arithmetic(Kind::Add, left.hard, right.hard),
                    value.kind() == Kind::Divide ? left.polynomial :
                        work.arithmetic(Kind::Add, left.polynomial, right.polynomial)};
        }
        return left;
    }
    throw Unsupported{};
}
}

std::optional<Expression> harmonic_reciprocal(RealPrimitiveWork &work,
    const Expression &denominator, const Expression &variable) {
    if (!has_harmonic(denominator, work)) return std::nullopt;
    work.input(denominator);
    detail::AssumptionScope scope(work.context(), work.conditions());
    RealPrimitiveWork projection(work.context(), &work);
    auto a = work.zero(), b = work.zero(), c = work.zero();
    std::optional<Expression> angle;
    for (const auto &term : harmonic_terms(denominator, projection)) {
        if (work.depends(term.coefficient, variable)) return std::nullopt;
        if (is_zero(projection, term.coefficient)) continue;
        if (same_structure(term.factor, work.one())) {
            a = term.coefficient;
            continue;
        }
        const auto argument = take(term.factor.child(0));
        if (angle && !same_structure(*angle, argument)) return std::nullopt;
        angle = argument;
        (term.factor.function() == Function::Cos ? b : c) = term.coefficient;
    }
    if (!angle || is_zero(projection, a)) return std::nullopt;
    const auto affine = take(algebra::coefficients(*angle, variable,
        algebra::CoefficientDomain::Symbolic, work.context()));
    if (!affine || affine->coefficients.size() != 2 || !affine->conditions.empty()) return std::nullopt;
    const auto &rate = affine->coefficients[1];
    const auto delta = projection.arithmetic(Kind::Subtract, power(projection, a, 2),
        projection.arithmetic(Kind::Add, power(projection, b, 2), power(projection, c, 2)));
    const auto positive = take(semantics::query(delta, Property::Positive, work.context()));
    if (positive.verdict() != semantics::Verdict::Proven || !positive.conditions().empty())
        return std::nullopt;
    // For D = a + b cos(u) + c sin(u), sign(a)(D+d) stays strictly positive.
    // The linear term carries the winding; the angular correction has equal
    // one-sided limits at every chart cut. Keep both components in u.
    const auto sign = projection.function(Function::Sign, a);
    const auto d = projection.arithmetic(Kind::Multiply, sign, projection.function(Function::Sqrt, delta));
    const auto cosine = projection.function(Function::Cos, *angle), sine = projection.function(Function::Sin, *angle);
    const auto harmonic = projection.arithmetic(Kind::Add,
        projection.arithmetic(Kind::Multiply, b, cosine), projection.arithmetic(Kind::Multiply, c, sine));
    const auto change = projection.arithmetic(Kind::Subtract,
        projection.arithmetic(Kind::Multiply, c, cosine), projection.arithmetic(Kind::Multiply, b, sine));
    const auto real = projection.arithmetic(Kind::Multiply, sign,
        projection.arithmetic(Kind::Add, projection.arithmetic(Kind::Add, a, harmonic), d));
    const auto imaginary = projection.arithmetic(Kind::Multiply, sign, change);
    if (!projection.conditions().empty()) return std::nullopt;
    auto &context = work.context();
    const auto phase = take(apply(Function::Atan2, {imaginary, real}, context));
    const auto correction = take(multiply(small(work, 2), phase, context));
    const auto result = take(divide(take(add(*angle, correction, context)), take(multiply(rate, d, context)), context));
    const auto nonzero = take(semantics::query(rate, Property::Nonzero, context));
    if (nonzero.verdict() == semantics::Verdict::Proven && nonzero.conditions().empty()) return result;
    const auto varying = take(relations::relation(RelationOp::NotEqual, rate, work.zero(), context));
    return take(piecewise({{result, varying}}, take(divide(variable, denominator, context)), context));
}

bool primitive_trig_identity(const Expression &left, const Expression &right, ConditionalWork &work) {
    const auto relevant = [&](const auto &self, const Expression &value) -> bool {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (value.precision() || value.binding_scope()) return false;
        if (value.function() == Function::Sin || value.function() == Function::Cos ||
            value.function() == Function::Atan) return true;
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (self(self, take(value.child(i)))) return true;
        return false;
    };
    if (!relevant(relevant, left) && !relevant(relevant, right)) return false;
    detail::AssumptionScope scope(work.context(), work.conditions());
    semantics::detail::ScopedFacts facts(work.context());
    ConditionalWork trial(work.context());
    try {
        for (const auto *value : {&left, &right}) {
            const auto defined = take(semantics::query(*value, Property::Defined, work.context()));
            if (defined.verdict() != semantics::Verdict::Proven || !defined.conditions().empty()) return false;
        }
        const auto a = circular_rational(left, trial), b = circular_rational(right, trial);
        const auto difference = take(detail::binary(Kind::Subtract, a, b, work.execution()));
        const auto fraction = take(semantics::detail::rational_form(difference, work.context()));
        if (!fraction) return false;
        for (const auto &condition : fraction->conditions) trial.append(condition);
        const auto terms = harmonic_terms(fraction->numerator, trial);
        for (const auto &term : terms) {
            const auto coefficient = take(semantics::detail::rational_form(term.coefficient, work.context()));
            if (!coefficient) return false;
            for (const auto &condition : coefficient->conditions) trial.append(condition);
            const auto reduced = harmonic_normal(trial, coefficient->numerator);
            if (!is_zero(trial, reduced)) return false;
        }
        // The caller's region justifies every original divisor and generated premise.
        for (const auto &condition : trial.conditions()) {
            const auto proof = take(semantics::query(condition, work.context()));
            if (proof.verdict() != semantics::Verdict::Proven || !proof.conditions().empty()) return false;
        }
        return true;
    } catch (const Unsupported &) {
        return false;
    }
}

std::optional<Expression> elementary_primitive(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable) {
    return trial_primitive(work, value, [&](RealPrimitiveWork &trial) {
        return elementary_candidate(trial, value, variable);
    });
}

std::optional<Expression> RealPrimitiveWork::substitution(const Expression &factor,
    const Expression &multiplier, const Expression &variable) {
    LMCAS_PROFILE_STRATEGY(Substitution, *this, factor, variable, allow_parts_, &multiplier);
    Expression base = factor;
    std::optional<Expression> exponent;
    if (factor.kind() == Kind::Call && factor.function()) {
        switch (*factor.function()) {
        case Function::Exp: case Function::Sin: case Function::Cos: break;
        default: return std::nullopt;
        }
        base = take(factor.child(0));
    } else if (factor.kind() == Kind::Power) {
        base = take(factor.child(0));
        exponent = take(factor.child(1));
        if (depends(*exponent, variable) || !exponent->number_properties()) return std::nullopt;
    } else return std::nullopt;
    const auto change = differentiate(base, variable);
    if (is_zero(change)) return std::nullopt;
    const auto scale = chain_scale(*this, multiplier, change, variable);
    if (!scale) return std::nullopt;
    const auto primitive = exponent ? power_primitive(*this, base, *exponent) :
        unary_primitive(*this, *factor.function(), base);
    auto result = arithmetic(Kind::Multiply, *scale, primitive);
    LMCAS_PROFILE_COUNT(SubstitutionHit);
    return result;
}

std::optional<PrimitiveParts> parts_primitive(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable, bool algebraic_remainder) {
    LMCAS_PROFILE_STRATEGY(PartsPrimitive, work, value, variable, algebraic_remainder);
    if (value.precision() || value.binding_scope()) return std::nullopt;
    detail::AssumptionScope scope(work.context(), work.conditions());
    std::vector<Expression> factors;
    const auto collect = [&](const auto &self, const Expression &source, bool inverse) -> void {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (!source.precision() && (source.kind() == Kind::Multiply || source.kind() == Kind::NaryMultiply ||
                source.kind() == Kind::Divide)) {
            for (std::size_t i = 0; i < source.child_count(); ++i)
                self(self, take(source.child(i)), inverse != (source.kind() == Kind::Divide && i != 0));
        } else if (!source.precision() && source.kind() == Kind::Negate) {
            self(self, small(work, -1), false);
            self(self, take(source.child(0)), inverse);
        } else {
            take(work.execution().terms(factors.size() + 1));
            factors.push_back(inverse ? power(work, source, -1) : source);
        }
    };
    collect(collect, value, false);
    std::vector<std::size_t> eligible;
    for (std::size_t i = 0; i < factors.size(); ++i)
        if (parts_factor(work, factors[i], variable)) eligible.push_back(i);
    const auto priority = [&](std::size_t index) {
        auto base = factors[index];
        if (base.kind() == Kind::Power) base = take(base.child(0));
        return base.function() && parts_function(*base.function()) ? 0 :
            base.function() == Function::Exp ? 2 : 1;
    };
    if (algebraic_remainder)
        eligible.erase(std::remove_if(eligible.begin(), eligible.end(),
            [&](std::size_t index) { return priority(index) != 0; }), eligible.end());
    std::sort(eligible.begin(), eligible.end(), [&](std::size_t left, std::size_t right) {
        const auto a = priority(left), b = priority(right);
        return a != b ? a < b : left < right;
    });
    std::vector<bool> selected(factors.size(), false);
    const auto candidate = [&]() -> std::optional<PrimitiveParts> {
        try {
            RealPrimitiveWork trial(work.context(), &work);
            auto u = trial.one(), dv = trial.one();
            for (std::size_t i = 0; i < factors.size(); ++i) {
                auto &product = selected[i] ? u : dv;
                product = trial.arithmetic(Kind::Multiply, product, factors[i]);
            }
            auto base = u;
            if (base.kind() == Kind::Power) base = take(base.child(0));
            // Differentiating the polynomial coefficient lowers the parts recurrence.
            if (base.function() == Function::Exp && polynomial_factor(trial, dv, variable))
                return std::nullopt;
            if (same_structure(dv, trial.one()) &&
                (!base.function() || !parts_function(*base.function()))) return std::nullopt;
            const auto v = trial.direct_primitive(dv, variable);
            Expression du = trial.zero();
            {
                detail::AssumptionScope chart(work.context(), trial.conditions());
                RealPrimitiveWork witness(work.context(), &trial);
                du = witness.differentiate(u, variable);
            }
            PrimitiveParts result{
                trial.arithmetic(Kind::Multiply, u, v),
                trial.negative(trial.arithmetic(Kind::Multiply, v, du))};
            if (algebraic_remainder && !is_zero(trial, parts_rank(trial, result.remainder, variable).hard))
                return std::nullopt;
            for (const auto &condition : trial.conditions()) work.append(condition);
            LMCAS_PROFILE_COUNT(PartsPrimitiveHit);
            return result;
        } catch (const Unsupported &) {
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
        return std::nullopt;
    };
    for (const auto index : eligible) {
        selected[index] = true;
        auto result = candidate();
        selected[index] = false;
        if (result) return result;
    }
    const auto partition = [&](const auto &self, std::size_t index, std::size_t count)
        -> std::optional<PrimitiveParts> {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (index == eligible.size()) return count > 1 ? candidate() : std::nullopt;
        selected[eligible[index]] = true;
        if (auto result = self(self, index + 1, count + 1)) return result;
        selected[eligible[index]] = false;
        return self(self, index + 1, count);
    };
    return partition(partition, 0, 0);
}

bool parts_descends(RealPrimitiveWork &work, const Expression &source, const Expression &remainder,
    const Expression &variable) {
    try {
        RealPrimitiveWork trial(work.context(), &work);
        const auto before = parts_rank(trial, source, variable);
        const auto after = parts_rank(trial, remainder, variable);
        const auto hard = trial.arithmetic(Kind::Subtract, before.hard, after.hard).number_properties();
        if (!hard || hard->signbit) return false;
        if (!hard->zero) return true;
        const auto polynomial = trial.arithmetic(Kind::Subtract, before.polynomial, after.polynomial).number_properties();
        return polynomial && !polynomial->signbit && !polynomial->zero;
    } catch (const Unsupported &) {
        return false;
    }
}

std::optional<PrimitiveParts> compound_substitution(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable) {
    LMCAS_PROFILE_STRATEGY(CompoundSubstitution, work, value, variable, work.allow_parts_);
    detail::AssumptionScope scope(work.context(), work.conditions());
    std::vector<Expression> candidates;
    std::unordered_multimap<std::uint64_t, Expression> seen;
    const auto collect = [&](const auto &self, const Expression &source) -> void {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (!(source.shape() == Shape{}) || source.binding_scope()) return;
        const auto hash = detail::ExpressionAccess::get(source)->hash;
        const auto range = seen.equal_range(hash);
        for (auto it = range.first; it != range.second; ++it)
            if (take(detail::structural_equal(it->second, source, work.execution()))) return;
        take(work.execution().terms(seen.size() + 1));
        seen.emplace(hash, source);
        if (!work.depends(source, variable)) return;
        if (!same_structure(source, value) && !same_structure(source, variable)) {
            take(work.execution().terms(candidates.size() + 1));
            candidates.push_back(source);
        }
        for (std::size_t i = 0; i < source.child_count(); ++i)
            self(self, take(source.child(i)));
    };
    collect(collect, value);
    if (candidates.empty()) return std::nullopt;

    const auto generators = [&](const auto &self, const Expression &source,
                                const Expression &coordinate) -> std::size_t {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (!(source.shape() == Shape{}) || !work.depends(source, coordinate)) return 0;
        std::size_t count = source.function() || source.kind() == Kind::Power ? 1 : 0;
        if ((source.kind() == Kind::Multiply || source.kind() == Kind::Divide) &&
            work.depends(take(source.child(0)), coordinate) &&
            work.depends(take(source.child(1)), coordinate)) ++count;
        for (std::size_t i = 0; i < source.child_count(); ++i)
            count += self(self, take(source.child(i)), coordinate);
        return count;
    };
    const auto size = generators(generators, value, variable);
    const auto t = take(detail::fresh_variable("_primitive_u", {&value, &variable}, work.execution()));
    for (const auto &u : candidates) {
        try {
            RealPrimitiveWork search(work.context(), &work);
            const auto change = search.differentiate(u, variable);
            // Affine changes preserve the differential-generator count.
            if (!search.depends(change, variable)) continue;
            search.require(change, Property::Nonzero);
            const auto quotient = take(detail::binary(Kind::Divide, value, change, search.execution()));
            auto integrand = search.primitive_normal(search.substitute(quotient, u, t));
            if (search.depends(integrand, variable) ||
                generators(generators, integrand, t) >= size) continue;

            RealPrimitiveWork selected(work.context(), &work);
            selected.variable(variable);
            selected.input(value);
            const auto back = selected.substitute(integrand, t, u);
            if (!selected.primitive_identity(value,
                    take(detail::binary(Kind::Multiply, change, back, selected.execution())))) continue;

            PrimitiveParts parts{selected.zero(), selected.zero()};
            std::vector<semantics::Condition> conditions;
            {
                detail::AssumptionScope source_scope(work.context(), selected.conditions());
                // Transfer the image of u, not the temporary nonzero-Jacobian
                // condition used to find the quotient at regular points.
                std::vector<semantics::Condition> range;
                const auto function = u.function();
                if (function == Function::Abs || function == Function::Sqrt || function == Function::Exp ||
                    function == Function::Sin || function == Function::Cos) {
                    const auto input = function == Function::Sqrt ? u : take(u.child(0));
                    const auto real = take(semantics::query(input, Property::Real, work.context()));
                    if (real.verdict() == semantics::Verdict::Proven && real.conditions().empty()) {
                        take(work.execution().terms(1));
                        if (function == Function::Sin || function == Function::Cos) {
                            const auto square = take(multiply(t, t, work.context()));
                            range.push_back({take(subtract(work.one(), square, work.context())), Property::Nonnegative});
                        } else range.push_back({t, function == Function::Exp ? Property::Positive : Property::Nonnegative});
                    }
                }
                detail::AssumptionScope image(work.context(), range);
                RealPrimitiveWork inner(work.context(), &selected);
                parts = inner.primitive_parts(integrand, t);
                const auto *solved = detail::number(parts.primitive);
                if (solved && solved->is_zero()) continue;
                conditions = inner.release_conditions();
            }
            const auto replacement = take(rule(t, u, work.context()));
            for (const auto &condition : conditions)
                selected.append(take(semantics::substitute(condition, replacement, work.context())));
            parts.primitive = selected.normal(take(lmcas::substitute(parts.primitive, replacement, work.context())));
            const auto *remainder = detail::number(parts.remainder);
            if (!remainder || !remainder->is_zero())
                parts.remainder = selected.arithmetic(Kind::Multiply, change,
                    take(lmcas::substitute(parts.remainder, replacement, work.context())));
            selected.input(parts.primitive);
            for (const auto &condition : selected.conditions()) work.append(condition);
            LMCAS_PROFILE_COUNT(CompoundSubstitutionHit);
            return parts;
        } catch (const Unsupported &) {
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
    }
    return std::nullopt;
}

} // namespace lmcas::calculus::primitive_detail
