#include "parametric_roots.hpp"
#include "polynomial_internal.hpp"
#include <lmcas/complex_analysis.hpp>

namespace lmcas::solve::parametric_detail {
namespace {
using algebra::polynomial_detail::take;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;

class RootWork {
public:
    explicit RootWork(Context &context) : execution_(context) {}
    Context &context() { return execution_.context(); }
    Expression number(std::int64_t value) { return take(integer(value, context())); }
    Expression normal(Expression value) {
        auto simplified = take(semantics::formal_simplify(value, context()));
        return simplified.conditions().empty() ? simplified.expression() : value;
    }
    Expression add(Expression a, Expression b) { return normal(take(lmcas::add(a, b, context()))); }
    Expression sub(Expression a, Expression b) { return normal(take(subtract(a, b, context()))); }
    Expression mul(Expression a, Expression b) { return normal(take(multiply(a, b, context()))); }
    Expression div(Expression a, Expression b) { return normal(take(divide(a, b, context()))); }
    Expression neg(Expression a) { return normal(take(negate(a, context()))); }
    Expression pow(Expression a, std::int64_t exponent) { return normal(take(power(a, number(exponent), context()))); }
    Expression sqrt(Expression a) { return take(apply(Function::Sqrt, a, context())); }

    template<class F>
    void split(Expression value, const std::vector<Condition> &conditions, F &&branch) {
        take(execution_.step());
        detail::AssumptionScope scope(context(), conditions);
        // For exact polynomial coefficients, split c*t^n at t. This makes
        // the same zero available to the other coefficients of the cubic.
        for (;;) {
            const auto proof = take(semantics::query(value, Property::Nonzero, context())).verdict();
            if (proof != Verdict::Undetermined) { branch(proof == Verdict::Proven, conditions); return; }
            take(execution_.step());
            if (value.kind() == ExpressionKind::Negate) value = take(value.child(0));
            else if (value.kind() == ExpressionKind::Power) {
                const auto exponent = take(value.child(1)).number_properties();
                if (!exponent || !exponent->integer || exponent->zero || exponent->signbit) break;
                value = take(value.child(0));
            } else if (value.kind() == ExpressionKind::Multiply) {
                const auto scalar = take(value.child(0)).number_properties();
                if (!scalar || !scalar->finite || scalar->zero) break;
                value = take(value.child(1));
            } else break;
        }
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

    std::vector<RootCase> solve(const std::vector<Expression> &c, const std::vector<Condition> &conditions) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        detail::AssumptionScope scope(context(), conditions);
        std::vector<RootCase> result;
        if (c.size() == 2) {
            append(result, conditions, {div(neg(c[0]), c[1])});
        } else if (c.size() == 3) {
            auto discriminant = sub(pow(c[1], 2), mul(number(4), mul(c[2], c[0])));
            auto denominator = mul(number(2), c[2]);
            split(discriminant, conditions, [&](bool distinct, const std::vector<Condition> &branch) {
                if (!distinct) { append(result, branch, {div(neg(c[1]), denominator)}); return; }
                auto radical = sqrt(discriminant);
                append(result, branch, {div(sub(neg(c[1]), radical), denominator),
                    div(add(neg(c[1]), radical), denominator)});
            });
        } else if (c.size() == 4) {
            cubic(c, conditions, result);
        } else {
            throw Failure{ErrorCode::InvalidArgument, "radical formula requires degree one through three"};
        }
        return result;
    }

private:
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

Outcome<std::vector<RootCase>> radical_roots(const std::vector<Expression> &coefficients,
    const std::vector<Condition> &conditions, Context &context) {
    return detail::guarded([&]() -> Outcome<std::vector<RootCase>> { try {
        RootWork work(context);
        return work.solve(coefficients, conditions);
    } catch (const Failure &failure) { return failure; } });
}
} // namespace lmcas::solve::parametric_detail
