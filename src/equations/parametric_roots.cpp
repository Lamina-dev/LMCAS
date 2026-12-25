#include "parametric_roots.hpp"
#include "algebra/polynomial_internal.hpp"
#include <lmcas/complex_analysis.hpp>
#include <lmcas/rules.hpp>

namespace lmcas::solve::parametric_detail {
namespace {
using algebra::polynomial_detail::take;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;

Expression zero_subject(Expression value, detail::Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    auto &context = execution.context();
    for (;;) {
        take(execution.step());
        const auto kind = value.kind();
        if (kind == ExpressionKind::Negate) {
            value = take(value.child(0));
        } else if (kind == ExpressionKind::Power) {
            const auto n = take(value.child(1)).number_properties();
            if (!n || !n->integer || n->zero || n->signbit) break;
            value = take(value.child(0));
        } else if (kind == ExpressionKind::Multiply || kind == ExpressionKind::Divide) {
            auto left = take(value.child(0)), right = take(value.child(1));
            const auto unit = [&](const Expression &factor) {
                if (const auto n = factor.number_properties()) return n->finite && !n->zero;
                if (factor.function() != Function::Exp || factor.precision()) return false;
                const auto finite = take(semantics::query(take(factor.child(0)), Property::Finite, context));
                return finite.conditions().empty() && finite.verdict() == Verdict::Proven;
            };
            if (unit(right)) value = left;
            else if (kind == ExpressionKind::Divide) {
                // A finite quotient with a finite divisor retains its original
                // domain guard, which already excludes a zero divisor.
                const auto finite = [&](const Expression &v) {
                    const auto proof = take(semantics::query(v, Property::Finite, context));
                    return proof.conditions().empty() && proof.verdict() == Verdict::Proven;
                };
                if (!finite(right) || !finite(value)) break;
                value = left;
            } else if (unit(left)) value = right;
            else {
                auto a = zero_subject(left, execution), b = zero_subject(right, execution);
                if (!same_structure(a, left) || !same_structure(b, right))
                    return take(multiply(a, b, context));
                break;
            }
        } else break;
    }
    return value;
}
}

semantics::Verdict nonzero_test(Expression &subject, detail::Execution &execution) {
    const auto query = [&](const Expression &value) {
        auto proof = take(semantics::query(value, Property::Nonzero, execution.context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    };
    const auto verdict = query(subject);
    if (verdict != Verdict::Undetermined) return verdict;
    auto reduced = zero_subject(subject, execution);
    if (same_structure(reduced, subject)) return verdict;
    subject = std::move(reduced);
    return query(subject);
}

Expression normal(Expression value, Context &context) {
    if (value.number_properties()) return value;
    auto simplified = take(semantics::formal_simplify(value, context));
    return simplified.conditions().empty() ? simplified.expression() : value;
}

namespace {
class RootWork {
public:
    explicit RootWork(Context &context) : execution_(context) {}
    Context &context() { return execution_.context(); }
    Expression number(std::int64_t value) { return take(integer(value, context())); }
    Expression add(Expression a, Expression b) { return normal(take(lmcas::add(a, b, context())), context()); }
    Expression sub(Expression a, Expression b) { return normal(take(subtract(a, b, context())), context()); }
    Expression mul(Expression a, Expression b) { return normal(take(multiply(a, b, context())), context()); }
    Expression div(Expression a, Expression b) { return normal(take(divide(a, b, context())), context()); }
    Expression neg(Expression a) { return normal(take(negate(a, context())), context()); }
    Expression pow(Expression a, std::int64_t exponent) { return normal(take(power(a, number(exponent), context())), context()); }
    Expression sqrt(Expression a) { return take(apply(Function::Sqrt, a, context())); }

    template<class F>
    void split(Expression value, const std::vector<Condition> &conditions, F &&branch) {
        take(execution_.step());
        detail::AssumptionScope scope(context(), conditions);
        const auto proof = nonzero_test(value, execution_);
        if (proof != Verdict::Undetermined) { branch(proof == Verdict::Proven, conditions); return; }
        auto next = conditions;
        take(execution_.terms(next.size() + 1));
        next.push_back({value, Property::Nonzero, false});
        {
            detail::AssumptionScope zero_scope(context(), next);
            branch(false, next);
        }
        next.back().truth = true;
        detail::AssumptionScope nonzero_scope(context(), next);
        branch(true, next);
    }
    void append(std::vector<RootCase> &result, const std::vector<Condition> &conditions,
                std::vector<Expression> roots) {
        take(execution_.step());
        take(execution_.terms(result.size() + 1));
        for (const auto &root : roots) take(detail::measure(root, execution_));
        result.push_back({conditions, std::move(roots)});
    }

    std::optional<std::vector<RootCase>> real_quadratic(const std::vector<Expression> &c,
                                                        const std::vector<Condition> &conditions) {
        detail::AssumptionScope scope(context(), conditions);
        for (const auto &coefficient : c) {
            const auto proof = take(semantics::query(coefficient, Property::Real, context()));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return {};
        }
        std::vector<RootCase> result;
        split(c[2], conditions, [&](bool quadratic, const auto &branch) {
            if (quadratic) {
                quadratic_roots(c, branch, true, result);
                return;
            }
            auto b = c[1], d = c[0];
            // On an affine exceptional fibre specialize the other coefficients
            // before testing the degree again (e.g. a-1=0 also fixes 2*a).
            const auto parameters = take(free_variables(c[2], context()));
            if (parameters.size() == 1) {
                const auto &a = parameters.front();
                detail::AssumptionScope parameter(context(), a, BindingDomain::Complex);
                auto linear = take(algebra::coefficients(c[2], a, algebra::CoefficientDomain::Rational, context()));
                if (linear && linear->conditions.empty() && linear->coefficients.size() == 2) {
                    const auto binding = take(rule(a, div(neg(linear->coefficients[0]), linear->coefficients[1]), context()));
                    b = normal(take(substitute(b, binding, context())), context());
                    d = normal(take(substitute(d, binding, context())), context());
                }
            }
            split(b, branch, [&](bool linear, const auto &lower) {
                if (linear) append(result, lower, {div(neg(d), b)});
                else split(d, lower, [&](bool nonzero, const auto &constant) {
                    if (!nonzero) {
                        append(result, constant, {});
                        result.back().all = true;
                    }
                });
            });
        });
        return result;
    }
    std::vector<RootCase> solve(const std::vector<Expression> &c, const std::vector<Condition> &conditions) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        detail::AssumptionScope scope(context(), conditions);
        std::vector<RootCase> result;
        if (c.size() == 2) {
            append(result, conditions, {div(neg(c[0]), c[1])});
        } else if (c.size() == 3) {
            quadratic_roots(c, conditions, false, result);
        } else if (c.size() == 4) {
            cubic(c, conditions, result);
        } else {
            throw Failure{ErrorCode::InvalidArgument, "radical formula requires degree one through three"};
        }
        return result;
    }

private:
    void quadratic_roots(const std::vector<Expression> &c, const std::vector<Condition> &conditions,
                         bool real, std::vector<RootCase> &result) {
        auto discriminant = sub(pow(c[1], 2), mul(number(4), mul(c[2], c[0])));
        if (real && !discriminant.number_properties()) {
            auto expanded = take(algebra::expand(discriminant, context()));
            if (expanded.conditions().empty()) discriminant = normal(expanded.expression(), context());
        }
        const auto denominator = mul(number(2), c[2]);
        split(discriminant, conditions, [&](bool distinct, const auto &branch) {
            if (!distinct) {
                append(result, branch, {div(neg(c[1]), denominator)});
                result.back().multiplicity = 2;
                return;
            }
            auto guards = branch;
            if (real) {
                auto proof = take(semantics::query(discriminant, Property::Positive, context()));
                if (proof.conditions().empty() && proof.verdict() == Verdict::Disproven) return;
                if (!proof.conditions().empty() || proof.verdict() == Verdict::Undetermined) {
                    if (guards.size() > conditions.size()) guards.pop_back();
                    take(execution_.terms(guards.size() + 1));
                    guards.push_back({discriminant, Property::Positive});
                }
            }
            detail::AssumptionScope scope(context(), guards);
            const auto radical = sqrt(discriminant);
            append(result, guards, {div(sub(neg(c[1]), radical), denominator),
                div(add(neg(c[1]), radical), denominator)});
        });
    }
    void cubic(const std::vector<Expression> &c, const std::vector<Condition> &conditions,
               std::vector<RootCase> &result) {
        // With x=t-h the monic equation becomes t^3+p*t+q=0.
        const auto h = div(c[2], mul(number(3), c[3]));
        const auto b = div(c[1], c[3]);
        const auto p = sub(b, mul(number(3), pow(h, 2)));
        const auto q = add(sub(div(c[0], c[3]), mul(h, b)), mul(number(2), pow(h, 3)));
        const auto shift = h.number_properties();
        const auto simple = [&](Expression radicand, bool paired, const std::vector<Condition> &branch) {
            auto roots = take(analysis::nth_roots(std::move(radicand), 3, context()));
            for (auto &u : roots.values) {
                // Pair the cube roots via uv=-p/3, so the phases agree.
                // When p != 0 neither Cardano radicand can vanish.
                if (paired) {
                    auto v = take(divide(p, take(multiply(number(3), u, context())), context()));
                    u = take(subtract(u, std::move(v), context()));
                }
                if (!shift || !shift->zero)
                    u = take(subtract(std::move(u), h, context()));
            }
            auto guards = branch;
            guards.insert(guards.end(), roots.conditions.begin(), roots.conditions.end());
            append(result, guards, std::move(roots.values));
        };
        split(p, conditions, [&](bool linear, const auto &branch) {
            if (!linear) {
                split(q, branch, [&](bool constant, const auto &pure) {
                    if (constant) simple(neg(q), false, pure);
                    else append(result, pure, {neg(h)});
                });
                return;
            }
            const auto half = div(q, number(2));
            const auto delta = add(pow(half, 2), pow(div(p, number(3)), 3));
            split(delta, branch, [&](bool distinct, const auto &stratum) {
                if (distinct) simple(sub(sqrt(delta), half), true, stratum);
                else {
                    auto t = div(mul(number(3), q), p);
                    append(result, stratum, {sub(t, h), sub(div(t, number(-2)), h)});
                }
            });
        });
    }

    detail::Execution execution_;
};
}

Outcome<std::optional<std::vector<RootCase>>> real_quadratic(const std::vector<Expression> &coefficients,
    const std::vector<Condition> &conditions, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<std::vector<RootCase>>> { try {
        RootWork work(context);
        return work.real_quadratic(coefficients, conditions);
    } catch (const Failure &failure) { return failure; } });
}

Outcome<std::vector<RootCase>> radical_roots(const std::vector<Expression> &coefficients,
    const std::vector<Condition> &conditions, Context &context) {
    return detail::guarded([&]() -> Outcome<std::vector<RootCase>> { try {
        RootWork work(context);
        return work.solve(coefficients, conditions);
    } catch (const Failure &failure) { return failure; } });
}
} // namespace lmcas::solve::parametric_detail
