#include "internal.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
 #include "semantics/real_order.hpp"
#include "calculus/series/internal.hpp"

#include <lmcas/rules.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/relations.hpp>

namespace lmcas::detail {
namespace {
using calculus::LimitDoesNotExist;
using calculus::LimitResult;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;
using Conclusion = std::optional<LimitResult>;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

const Expression *value(const Conclusion &result) {
    if (!result) return nullptr;
    const auto *item = std::get_if<Result>(&*result);
    return item && item->kind() == ResultKind::Value && item->conditions().empty() ? &item->expression() : nullptr;
}
bool absent(const Conclusion &result) { return result && std::holds_alternative<LimitDoesNotExist>(*result); }
int infinity_sign(const Expression &expression) {
    const auto properties = expression.number_properties();
    return properties && !properties->finite ? (properties->signbit ? -1 : 1) : 0;
}
bool zero(const Expression &expression) {
    const auto properties = expression.number_properties();
    return properties && properties->zero;
}
Conclusion known(Expression expression) {
    return LimitResult{Access::result(ResultKind::Value, std::move(expression), {})};
}

class Escape {
public:
    Escape(const Expression &variable, Context &context)
        : execution_(context), point_{variable, take(integer(0, context)), BindingDomain::Real, LimitDirection::FromAbove},
          one_(take(integer(1, context))) {}

    Conclusion scaled(const Expression &expression) {
        // A real neighborhood need not extend along the whole positive
        // axis, as for log(log(1/t)) on the reciprocal tail.
        const auto real = take(semantics::query(expression, Property::Real, context()));
        if ((real.verdict() != Verdict::Proven || !real.conditions().empty()) && !continuous(expression))
            return {};
        if (auto result = take(analysis::series_detail::scale_limit(expression, point_.variable, context())))
            return LimitResult{std::move(*result)};
        return {};
    }

    Conclusion run(const Expression &expression, bool tried = false) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!tried) {
            auto result = take(finite_limit(expression, point_, context()));
            if (result) return result;
        }
        if (expression.kind() == Kind::Piecewise) {
            const auto selected = take(select_piecewise_near(expression, point_, context()));
            return selected ? run(take(expression.child(*selected))) : Conclusion{};
        }
        if (take(semantics::query(expression, Property::Real, context())).verdict() == Verdict::Disproven &&
            take(semantics::query(expression, Property::ExtendedReal, context())).verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "limit body has no real neighborhood"};
        if (expression.kind() == Kind::Call && expression.function()) {
            const auto target = *expression.function();
            if (target == Function::Max || target == Function::Min) {
                std::vector<Expression> arguments;
                arguments.reserve(expression.child_count());
                for (std::size_t i = 0; i < expression.child_count(); ++i) {
                    const auto child = take(expression.child(i));
                    const auto result = run(child);
                    const auto *at = value(result);
                    if (!at || !continuous(child) || !property(*at, Property::ExtendedReal)) return {};
                    arguments.push_back(*at);
                }
                return known(take(apply(target, std::move(arguments), context())));
            }
            if (expression.child_count() != 1) return {};
            const auto argument = take(expression.child(0));
            const auto inner = run(argument);
            const auto *at = value(inner);
            if (!at || !continuous(argument)) return {};
            const auto sign = infinity_sign(*at);
            switch (*expression.function()) {
            case Function::RealPart:
            case Function::Conjugate: return inner;
            case Function::ImagPart: return known(take(integer(0, context())));
            case Function::Arg:
                if (sign) return known(sign > 0 ? take(integer(0, context())) :
                    take(apply(Function::Acos, take(integer(-1, context())), context())));
                break;
            case Function::Exp:
                if (sign < 0) return known(point_.at);
                if (sign > 0) return infinite(1);
                break;
            case Function::Expm1:
                if (sign < 0) return known(take(integer(-1, context())));
                if (sign > 0) return infinite(1);
                break;
            case Function::Sinh:
            case Function::Asinh:
                if (sign) return infinite(sign);
                break;
            case Function::Cosh:
                if (sign) return infinite(1);
                break;
            case Function::Tanh:
                if (sign) return known(take(integer(sign, context())));
                break;
            case Function::Acosh:
            case Function::Log1p:
                if (sign > 0) return infinite(1);
                break;
            case Function::Atanh: break;
            case Function::Tan:
            case Function::Cot:
            case Function::Sec:
            case Function::Csc:
                if (sign) return LimitResult{LimitDoesNotExist{}};
                break;
            case Function::Sin:
            case Function::Cos:
                if (sign) return LimitResult{LimitDoesNotExist{}};
                break;
            case Function::Atan:
                if (sign) return known(take(apply(Function::Atan, *at, context())));
                break;
            case Function::Asin:
            case Function::Acos: break;
            case Function::Ln:
            case Function::Log10:
                if (sign > 0) return infinite(1);
                break;
            case Function::Sqrt:
            case Function::Abs:
                if (sign && (*expression.function() == Function::Abs || sign > 0)) return infinite(1);
                break;
            case Function::Erf:
                if (sign) return known(take(integer(sign, context())));
                break;
            case Function::Erfc:
                if (sign) return known(take(integer(sign > 0 ? 0 : 2, context())));
                break;
            case Function::Si:
                if (sign) return known(take(apply(Function::Atan, *at, context())));
                break;
            case Function::Ei:
                if (sign < 0) return known(point_.at);
                if (sign > 0) return infinite(1);
                if (zero(*at) && this->sign(argument)) return infinite(-1);
                break;
            case Function::E1:
                if (sign > 0) return known(point_.at);
                if (zero(*at) && this->sign(argument) > 0) return infinite(1);
                break;
            case Function::Ci:
                if (sign > 0) return known(point_.at);
                if (zero(*at) && this->sign(argument) > 0) return infinite(-1);
                break;
            case Function::Li:
                if (sign > 0) return infinite(1);
                if (zero(*at) && this->sign(argument) > 0) return known(point_.at);
                if (zero(take(subtract(*at, one_, context()))) && this->sign(argument) > 0 &&
                    this->sign(take(subtract(argument, one_, context())))) return infinite(-1);
                break;
            case Function::Gamma:
            case Function::LogGamma:
            case Function::Digamma:
                if (sign > 0) return infinite(1);
                if (zero(*at) && this->sign(argument) > 0)
                    return infinite(target == Function::Digamma ? -1 : 1);
                break;
            case Function::LambertW:
                if (sign > 0) return infinite(1);
                break;
            case Function::LambertWMinusOne:
                if (zero(*at) && this->sign(argument) < 0) return infinite(-1);
                break;
            case Function::Sign:
                if (sign) return known(take(integer(sign, context())));
                if (zero(*at)) {
                    const auto side = this->sign(argument);
                    if (side) return known(take(integer(side, context())));
                }
                break;
            case Function::Floor:
            case Function::Ceil:
            case Function::Round:
                if (sign) return infinite(sign);
                break;
            default: break;
            }
            if (!sign && continuous(expression)) {
                auto result = apply(*expression.function(), *at, context());
                if (!result) {
                    if (result.error().code == ErrorCode::Domain) return {};
                    throw result.error();
                }
                if (take(semantics::query(result.value(), Property::Real, context())).verdict() == Verdict::Proven)
                    return known(std::move(result).value());
            }
            return {};
        }
        if (expression.kind() == Kind::Negate) {
            auto result = run(take(expression.child(0)));
            if (const auto *at = value(result)) return known(take(negate(*at, context())));
            return absent(result) ? result : Conclusion{};
        }
        if (expression.kind() == Kind::Multiply || expression.kind() == Kind::Divide || expression.kind() == Kind::Power) {
            if (auto result = exponential_product(expression)) return result;
        }
        if (expression.kind() != Kind::Add && expression.kind() != Kind::Subtract &&
            expression.kind() != Kind::Multiply && expression.kind() != Kind::Divide) return {};
        const auto left = take(expression.child(0)), right = take(expression.child(1));
        if (expression.kind() == Kind::Subtract && take(structural_equal(left, right, execution_)) && continuous(left))
            return known(point_.at);
        if (expression.kind() == Kind::Divide && left.kind() == Kind::Multiply) {
            for (std::size_t i = 0; i < 2; ++i) {
                if (take(structural_equal(take(left.child(i)), right, execution_)) && continuous(right) && sign(right))
                    return run(take(left.child(1 - i)));
            }
        }
        const auto a = run(left), b = run(right);
        const auto *av = value(a), *bv = value(b);
         // A nonvanishing continuous multiplier, however small, preserves
         // the two unbounded sides of every pole on the tail.
         if (expression.kind() == Kind::Multiply || expression.kind() == Kind::Divide) {
             if (absent(a) && poles(left) && continuous(right) && sign(right)) return a;
             if (expression.kind() == Kind::Multiply && absent(b) && poles(right) && continuous(left) && sign(left))
                 return b;
         }
         if (expression.kind() == Kind::Multiply) {
             if ((av && zero(*av) && bounded(right, bv)) || (bv && zero(*bv) && bounded(left, av)))
                 return known(point_.at);
             if (av && infinity_sign(*av) && !bv) {
                 if (const int s = separated(right)) return infinite(infinity_sign(*av) * s);
             }
             if (bv && infinity_sign(*bv) && !av) {
                 if (const int s = separated(left)) return infinite(infinity_sign(*bv) * s);
             }
         }
         if (expression.kind() == Kind::Divide) {
             if (bv && infinity_sign(*bv) && bounded(left, av)) return known(point_.at);
             if (av && !bv && (zero(*av) || infinity_sign(*av))) {
                 if (const int s = separated(right)) {
                     if (zero(*av)) return known(point_.at);
                     if (bounded(right, bv)) return infinite(infinity_sign(*av) * s);
                 }
                 // A nonconvergent denominator is nonzero arbitrarily far
                 // along the tail. On the quotient's domain a weak sign suffices.
                 if (infinity_sign(*av) && absent(b) && bounded(right, bv)) {
                     const auto interval = take(semantics::bounds(right, context()));
                     if (interval) {
                         if (property(take(interval->child(0)), Property::Nonnegative)) return known(*av);
                         if (property(take(interval->child(1)), Property::Nonpositive))
                             return infinite(-infinity_sign(*av));
                     }
                 }
             }
         }
        if (av && bv) {
            const int ai = infinity_sign(*av), bi = infinity_sign(*bv);
            if ((!ai && !property(*av, Property::Real)) || (!bi && !property(*bv, Property::Real))) return {};
            if (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract) {
                const int directed = expression.kind() == Kind::Add ? bi : -bi;
                if (ai && directed && ai != directed) return {};
                return known(take(expression.kind() == Kind::Add ? add(*av, *bv, context()) : subtract(*av, *bv, context())));
            }
            if (expression.kind() == Kind::Multiply) {
                if ((ai && !finite_nonzero(*bv)) || (bi && !finite_nonzero(*av))) {
                    if (!(ai && bi)) return {};
                }
                return known(take(multiply(*av, *bv, context())));
            }
            if ((ai && bi) || (!bi && !finite_nonzero(*bv))) return {};
            return known(take(divide(*av, *bv, context())));
        }
        if (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract) {
            if ((absent(a) && bv && !infinity_sign(*bv)) || (absent(b) && av && !infinity_sign(*av)))
                return LimitResult{LimitDoesNotExist{}};
             if (av && infinity_sign(*av) && bounded(right, bv)) return known(*av);
             if (bv && infinity_sign(*bv) && bounded(left, av))
                return expression.kind() == Kind::Add ? known(*bv) : known(take(negate(*bv, context())));
        }
        if (expression.kind() == Kind::Multiply &&
            ((absent(a) && bv && finite_nonzero(*bv)) || (absent(b) && av && finite_nonzero(*av))))
            return LimitResult{LimitDoesNotExist{}};
        return {};
    }

     Conclusion oscillation(const Expression &expression) {
         // A continuous phase escaping to either infinity crosses each
         // angle modulo 2*pi arbitrarily near the endpoint. Keep sin and
         // cos correlated; distinct subsequential limits disprove a limit.
         const auto phase = escaping_phase(expression);
         if (!phase || !continuous(expression)) return {};
         if (expression.kind() == Kind::Multiply || expression.kind() == Kind::Divide) {
             // Collect the slow factors even when the oscillation separates
             // them, e.g. a growing power times a bounded wave times a decay.
             auto envelope = one_;
             bool removed = false;
             const auto collect = [&](auto &self, const Expression &factor, bool inverse) -> void {
                 Recursion recursion(execution_);
                 if (!recursion) throw recursion.error();
                 take(execution_.step());
                 if (factor.kind() == Kind::Multiply || factor.kind() == Kind::Divide) {
                     self(self, take(factor.child(0)), inverse);
                     self(self, take(factor.child(1)), inverse != (factor.kind() == Kind::Divide));
                 } else if (escaping_phase(factor) && (inverse ? separated(factor) != 0 : bounded(factor, nullptr))) {
                     removed = true;
                 } else {
                     envelope = take(inverse ? divide(envelope, factor, context()) : multiply(envelope, factor, context()));
                 }
             };
             collect(collect, expression, false);
             if (removed) {
                 auto limit = run(envelope);
                 if (!limit) limit = scaled(envelope);
                 if (const auto *at = value(limit); at && zero(*at)) return limit;
             }
         }
         const auto sine = take(apply(Function::Sin, *phase, context()));
         const auto cosine = take(apply(Function::Cos, *phase, context()));
         std::optional<Expression> previous;
         struct Direction { int sine, cosine, radius; };
         for (const auto &[s, c, r] : {Direction{0, 1, 1}, {1, 0, 1}, {0, -1, 1}, {-1, 0, 1}, {3, 4, 5}}) {
             const auto radius = take(integer(r, context()));
             const std::vector<Rule> rules{
                 take(rule(sine, take(divide(take(integer(s, context())), radius, context())), context())),
                 take(rule(cosine, take(divide(take(integer(c, context())), radius, context())), context()))};
             const auto restricted = take(substitute(expression, rules, context()));
             const auto result = run(restricted);
             const auto *at = value(result);
             if (!at || !property(*at, Property::ExtendedReal)) continue;
             if (previous) {
                 const auto order = take(compare_real_values(*previous, *at, execution_));
                 if (order && *order) return LimitResult{LimitDoesNotExist{}};
             } else previous = *at;
         }
         const auto reduced = take(algebra::simplify_trigonometric(expression, context()));
         if (reduced.kind() == ResultKind::Value && reduced.conditions().empty() &&
             !take(structural_equal(reduced.expression(), expression, execution_)))
             return run(reduced.expression());
         return {};
     }
 private:
     static bool poles(const Expression &expression) {
         const auto target = expression.function();
         return target == Function::Tan || target == Function::Cot ||
                target == Function::Sec || target == Function::Csc;
     }
    Context &context() { return execution_.context(); }
    Conclusion infinite(int sign) { return known(take(infinity(sign < 0 ? InfinitySign::Negative : InfinitySign::Positive, context()))); }
     bool property(const Expression &expression, Property property) {
         const auto proof = take(semantics::query(expression, property, context()));
         return proof.verdict() == Verdict::Proven && proof.conditions().empty();
     }
    bool finite_nonzero(const Expression &expression) {
        return property(expression, Property::Real) && property(expression, Property::Nonzero);
    }
    int sign(const Expression &expression) {
        if (property(expression, Property::Positive)) return 1;
        if (property(expression, Property::Real) && property(expression, Property::Nonzero) &&
            take(semantics::query(expression, Property::Nonnegative, context())).verdict() == Verdict::Disproven) return -1;
        const auto result = run(expression);
         if (absent(result)) return separated(expression);
        if (const auto *at = value(result)) {
            if (const int infinite = infinity_sign(*at)) return infinite;
            if (property(*at, Property::Positive)) return 1;
            if (property(*at, Property::Real) && property(*at, Property::Nonzero) &&
                take(semantics::query(*at, Property::Nonnegative, context())).verdict() == Verdict::Disproven) return -1;
            if (zero(*at)) {
                for (const auto operation : {RelationOp::Greater, RelationOp::Less}) {
                    const auto predicate = take(relations::relation(operation, expression, point_.at, context()));
                    if (take(predicate_near(predicate, point_, context())) == Verdict::Proven)
                        return operation == RelationOp::Greater ? 1 : -1;
                }
            }
        }
        return 0;
    }
    bool continuous(const Expression &expression) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!take(occurs_free(expression, point_.variable, execution_))) return property(expression, Property::Real);
        if (expression.kind() == Kind::Symbol) return true;
        if (expression.kind() == Kind::Piecewise) {
            const auto selected = take(select_piecewise_near(expression, point_, context()));
            return selected && continuous(take(expression.child(*selected)));
        }
        if (expression.kind() == Kind::Negate) return continuous(take(expression.child(0)));
        if (expression.kind() == Kind::Call && expression.function()) {
            const auto target = *expression.function();
            if (target == Function::Max || target == Function::Min) {
                for (std::size_t i = 0; i < expression.child_count(); ++i)
                    if (!continuous(take(expression.child(i)))) return false;
                return true;
            }
            if (target == Function::Beta || target == Function::Log || target == Function::Atan2) {
                const auto a = take(expression.child(0)), b = take(expression.child(1));
                if (!continuous(a) || !continuous(b)) return false;
                if (target == Function::Beta) return sign(a) > 0 && sign(b) > 0;
                if (target == Function::Log)
                    return sign(a) > 0 && sign(b) > 0 && sign(take(subtract(b, one_, context()))) != 0;
                return sign(a) != 0 || sign(b) > 0;
            }
            if (expression.child_count() != 1) return false;
            const auto argument = take(expression.child(0));
            if (!continuous(argument)) return false;
            switch (*expression.function()) {
            case Function::RealPart:
            case Function::ImagPart:
            case Function::Conjugate: return true;
            case Function::Arg: return sign(argument) != 0;
            case Function::Sin: case Function::Cos: case Function::Exp: case Function::Abs: return true;
            case Function::Atan: return true;
            case Function::Expm1:
            case Function::Sinh:
            case Function::Cosh:
            case Function::Tanh:
            case Function::Asinh: return true;
            case Function::Tan:
            case Function::Sec: {
                const auto denominator = take(apply(Function::Cos, argument, context()));
                return property(denominator, Property::Nonzero) || sign(denominator) != 0;
            }
            case Function::Cot:
            case Function::Csc: {
                const auto denominator = take(apply(Function::Sin, argument, context()));
                return property(denominator, Property::Nonzero) || sign(denominator) != 0;
            }
            case Function::Log1p: return sign(take(add(one_, argument, context()))) > 0;
            case Function::Acosh: return sign(take(subtract(argument, one_, context()))) > 0;
            case Function::Atanh:
                return sign(take(add(one_, argument, context()))) > 0 &&
                    sign(take(subtract(one_, argument, context()))) > 0;
            case Function::Asin:
            case Function::Acos: {
                const auto margin = take(subtract(one_, take(multiply(argument, argument, context())), context()));
                return sign(margin) > 0;
            }
            case Function::Ln: case Function::Log10: return sign(argument) > 0;
            case Function::Sqrt: return property(argument, Property::Nonnegative) || sign(argument) > 0;
            case Function::Erf: case Function::Erfc: case Function::Si: return true;
            case Function::Gamma: case Function::LogGamma: case Function::Digamma:
            case Function::E1:
            case Function::Ci: return sign(argument) > 0;
            case Function::Ei: case Function::Sign: return sign(argument) != 0;
            case Function::Li:
                return sign(argument) > 0 && sign(take(subtract(argument, one_, context()))) != 0;
            case Function::LambertW: return property(argument, Property::Nonnegative) || sign(argument) > 0;
            case Function::LambertWMinusOne: {
                const auto margin = take(add(argument, take(apply(Function::Exp,
                    take(integer(-1, context())), context())), context()));
                return sign(argument) < 0 && sign(margin) > 0;
            }
            // Being defined at one point does not certify a whole tail free
            // of integer jumps.
            case Function::Floor: case Function::Ceil: case Function::Round: return false;
            default: return false;
            }
        }
        if (expression.kind() < Kind::Add || expression.kind() > Kind::Power) return false;
        const auto a = take(expression.child(0)), b = take(expression.child(1));
        if (!continuous(a) || !continuous(b)) return false;
        if (expression.kind() == Kind::Divide) return property(b, Property::Nonzero) || sign(b) != 0;
        if (expression.kind() == Kind::Power) {
            const auto *exponent = number(b);
            if (exponent && exponent->is_integer() && !exponent->is_approximate())
                return (!exponent->is_negative() && !exponent->is_zero()) || property(a, Property::Nonzero) || sign(a) != 0;
            return sign(a) > 0;
        }
        return true;
    }
     std::optional<Expression> escaping_phase(const Expression &expression) {
         Recursion recursion(execution_);
         if (!recursion) throw recursion.error();
         take(execution_.step());
         if (!take(occurs_free(expression, point_.variable, execution_))) return {};
         if (expression.function() == Function::Sin || expression.function() == Function::Cos) {
             const auto phase = take(expression.child(0));
             const auto result = run(phase);
             if (const auto *at = value(result); at && infinity_sign(*at) && continuous(phase)) return phase;
         }
         for (std::size_t i = 0; i < expression.child_count(); ++i)
             if (auto phase = escaping_phase(take(expression.child(i)))) return phase;
         return {};
     }
     bool fixed(const Expression &endpoint) {
         return !take(occurs_free(endpoint, point_.variable, execution_)) && property(endpoint, Property::Real);
     }
     int separated(const Expression &expression) {
         if (!continuous(expression)) return 0;
         if (expression.function() == Function::Exp && bounded(take(expression.child(0)), nullptr)) return 1;
         const auto interval = take(semantics::bounds(expression, context()));
         if (!interval) return 0;
         const auto lower = take(interval->child(0)), upper = take(interval->child(1));
         if (fixed(lower) && property(lower, Property::Positive)) return 1;
         if (fixed(upper) && property(upper, Property::Negative)) return -1;
         return 0;
     }
     bool bounded(const Expression &expression, const Expression *at) {
         if (at) return property(*at, Property::Real);
         Recursion recursion(execution_);
         if (!recursion) throw recursion.error();
         take(execution_.step());
         if (!continuous(expression)) return false;
         if (!take(occurs_free(expression, point_.variable, execution_)) || property(expression, Property::Bounded))
             return true;
         if (expression.function() == Function::Sin || expression.function() == Function::Cos ||
             expression.function() == Function::Tanh || expression.function() == Function::Atan ||
             expression.function() == Function::Erf || expression.function() == Function::Erfc) return true;
         if (expression.function() == Function::Exp || expression.function() == Function::Abs ||
             expression.function() == Function::Sqrt || expression.kind() == Kind::Negate)
             return bounded(take(expression.child(0)), nullptr);
         const auto interval = take(semantics::bounds(expression, context()));
         if (interval && fixed(take(interval->child(0))) && fixed(take(interval->child(1)))) return true;
         if (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract || expression.kind() == Kind::Multiply)
             return bounded(take(expression.child(0)), nullptr) && bounded(take(expression.child(1)), nullptr);
         if (expression.kind() == Kind::Divide)
             return separated(take(expression.child(1))) && bounded(take(expression.child(0)), nullptr);
         if (expression.kind() == Kind::Power) {
             const auto exponent = take(expression.child(1));
             if (property(exponent, Property::PositiveInteger))
                 return bounded(take(expression.child(0)), nullptr);
         }
         return false;
     }
    void factors(const Expression &expression, bool denominator, Expression &factor, Expression &phase,
                 Expression &amplitude, bool &found) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (expression.kind() == Kind::Multiply || expression.kind() == Kind::Divide) {
            factors(take(expression.child(0)), denominator, factor, phase, amplitude, found);
            factors(take(expression.child(1)), denominator != (expression.kind() == Kind::Divide), factor, phase, amplitude, found);
            return;
        }
        std::optional<Expression> exponent;
        if (expression.function() == Function::Exp) exponent = take(expression.child(0));
        else if (expression.function() == Function::Sinh || expression.function() == Function::Cosh ||
                 expression.function() == Function::Expm1) {
            const auto argument = take(expression.child(0));
            const auto inner = run(argument);
            const auto *at = value(inner);
            const int direction = at ? infinity_sign(*at) : 0;
            if (direction && continuous(argument) &&
                (expression.function() != Function::Expm1 || direction > 0)) {
                exponent = direction > 0 ? argument : take(negate(argument, context()));
                auto decay = take(negate(*exponent, context()));
                if (expression.function() != Function::Expm1)
                    decay = take(multiply(take(integer(2, context())), decay, context()));
                auto residual = take(apply(Function::Exp, decay, context()));
                residual = take(expression.function() == Function::Cosh ?
                    add(one_, residual, context()) : subtract(one_, residual, context()));
                if (expression.function() != Function::Expm1)
                    residual = take(divide(residual, take(integer(2, context())), context()));
                if (expression.function() == Function::Sinh && direction < 0)
                    residual = take(negate(residual, context()));
                amplitude = take(denominator ? divide(amplitude, residual, context()) : multiply(amplitude, residual, context()));
            }
        }
        else if (expression.kind() == Kind::Power) {
            const auto base = take(expression.child(0)), power = take(expression.child(1));
            if (base.function() == Function::Exp && continuous(power))
                exponent = take(multiply(take(base.child(0)), power, context()));
            else if (take(occurs_free(power, point_.variable, execution_)) && sign(base) > 0)
                exponent = take(multiply(power, take(apply(Function::Ln, base, context())), context()));
        }
        if (exponent) {
            found = true;
            phase = take(denominator ? subtract(std::move(phase), *exponent, context()) : add(std::move(phase), *exponent, context()));
        } else factor = take(denominator ? divide(std::move(factor), expression, context()) : multiply(std::move(factor), expression, context()));
    }
    Conclusion exponential_product(const Expression &expression) {
        Expression factor = one_, phase = point_.at, amplitude = one_;
        bool found = false;
        factors(expression, false, factor, phase, amplitude, found);
        if (!found || !continuous(expression)) return {};
        if (!take(structural_equal(amplitude, one_, execution_))) {
            const auto limit = run(amplitude);
            const auto *coefficient = value(limit);
            if (!coefficient || !finite_nonzero(*coefficient)) return {};
            // A finite nonzero amplitude preserves the remaining product's limit.
            factor = take(multiply(*coefficient, factor, context()));
        }
        auto normalized = take(multiply(factor, take(apply(Function::Exp, phase, context())), context()));
        if (auto result = take(finite_limit(normalized, point_, context()))) return result;
        if (!take(structural_equal(normalized, expression, execution_)))
            if (auto result = take(analysis::series_detail::scale_limit(normalized, point_.variable, context())))
                return LimitResult{std::move(*result)};
        const auto factor_limit = run(factor);
        const auto *coefficient = value(factor_limit);
        const auto phase_limit = run(phase);
        if (const auto *at = value(phase_limit); at && property(*at, Property::Real) &&
            coefficient && property(*coefficient, Property::Real))
            return known(take(multiply(*coefficient, take(apply(Function::Exp, *at, context())), context())));
        const auto growth = take(power_log_growth(phase, point_, context()));
        if (!growth || !growth->power_divergence) return {};
        if (*growth->power_divergence == InfinitySign::Negative) {
            if (coefficient && property(*coefficient, Property::Real)) return known(point_.at);
            if (take(power_log_growth(factor, point_, context()))) return known(point_.at);
        } else {
            const int direction = sign(factor);
            if (direction && coefficient && finite_nonzero(*coefficient)) return infinite(direction);
            if (direction && take(power_log_growth(take(divide(one_, factor, context())), point_, context())))
                return infinite(direction);
        }
        return {};
    }
    Execution execution_;
    LimitPoint point_;
    Expression one_;
};


Conclusion side(const Expression &body, const LimitPoint &point, Context &context, bool tried = false) {
    Execution checked(context);
    Recursion recursion(checked);
    if (!recursion) throw recursion.error();
    if (body.kind() == Kind::Piecewise) {
        const auto selected = take(select_piecewise_near(body, point, context));
        return selected ? side(take(body.child(*selected)), point, context) : Conclusion{};
    }
    if (take(limit_has_rounding(body, checked))) return {};
    if (!tried)
        if (auto result = take(finite_limit(body, point, context))) return result;
    auto offset = point.direction == LimitDirection::FromAbove ? point.variable : take(negate(point.variable, context));
    auto shifted = take(substitute(body, take(rule(point.variable, take(add(point.at, std::move(offset), context)), context)), context));
    const std::vector<semantics::Condition> positive{{point.variable, Property::Positive}};
    AssumptionScope scope(context, positive);
    Escape work(point.variable, context);
    if (auto result = work.run(shifted, true)) return result;
    if (shifted.kind() == Kind::Piecewise) return {};
     if (auto result = work.oscillation(shifted)) return result;
    if (auto result = work.scaled(shifted)) return result;
    // The positive local coordinate certifies cancellation on this punctured side.
    const auto expanded = take(algebra::expand(shifted, context));
    if (!expanded.conditions().empty()) return {};
    Execution execution(context);
    if (take(structural_equal(shifted, expanded.expression(), execution))) return {};
    return work.run(expanded.expression());
}
} // namespace

Outcome<Conclusion> escape_limit(const Expression &body, const LimitPoint &point, Context &context) {
    return guarded([&]() -> Outcome<Conclusion> {
        try {
            Execution execution(context);
            if (point.domain != BindingDomain::Real ||
                (body.kind() != Kind::Piecewise && take(limit_has_rounding(body, execution)))) return Conclusion{};
            if (point.direction != LimitDirection::Both) return side(body, point, context, true);
            const auto below = side(body, {point.variable, point.at, point.domain, LimitDirection::FromBelow}, context);
            const auto above = side(body, {point.variable, point.at, point.domain, LimitDirection::FromAbove}, context);
            if (absent(below) || absent(above)) return Conclusion{LimitResult{LimitDoesNotExist{}}};
            const auto *a = value(below), *b = value(above);
            if (!a || !b) return Conclusion{};
            const auto ai = infinity_sign(*a), bi = infinity_sign(*b);
            if (ai || bi) return ai == bi ? below : Conclusion{LimitResult{LimitDoesNotExist{}}};
            const auto equal = take(semantics::equivalent(*a, *b, context));
            if (equal.verdict() == Verdict::Proven && equal.conditions().empty()) return below;
            const auto difference = take(subtract(*a, *b, context));
            if (take(semantics::query(difference, Property::Nonzero, context)).verdict() == Verdict::Proven)
                return Conclusion{LimitResult{LimitDoesNotExist{}}};
            return Conclusion{};
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::detail
