#include "zeilberger.hpp"
#include "gosper.hpp"
#include "shift.hpp"
#include "algebra/polynomial_resultant.hpp"
#include "algebra/sparse_polynomial.hpp"

#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>

#include <cstdlib>
#include <numeric>

namespace lmcas {
namespace {
namespace sparse = algebra::sparse_detail;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using Poly = algebra::polynomial_detail::Coefficients;
using KPoly = algebra::polynomial_detail::RingPolynomial; // Q[n][k], ascending powers
constexpr auto field = algebra::CoefficientDomain::Rational;

// Search limits, not nonexistence tests. In particular a proper term can
// require a higher order even when all its factorial arguments are linear.
constexpr int max_order = 5;
constexpr int max_degree = 64;

struct Factor {
    int n, k;
    Expression offset;
    int power;

    int shift(int order) const {
        return power > 0 ? std::min(0, n * order) : std::max(0, n * order);
    }
};

struct Equation {
    KPoly forward, backward;
    std::vector<KPoly> terms;
};

struct Solution {
    KPoly y;
    std::vector<Poly> coefficients;
};

class Telescoping {
public:
    detail::Execution execution;

    Telescoping(const Expression &index, const Expression &parameter, Context &context,
                const Expression *lower = nullptr)
        : execution(context), variables_{index, parameter}, sparse_(variables_, algebra::MonomialOrder::Lex, context),
          w_(parameter, field, context), lower_(lower), n_step_(w_.one()), k_step_(w_.one()),
          numerator_{{w_.one()}}, denominator_{{w_.one()}} {}

    void input(const Expression &body) {
        take(detail::measure(body, execution));
        if (!(body.shape() == Shape{}) || body.precision()) throw Unsupported{};
        try {
            sparse_.exact_tree(body);
            calculus::hypergeometric_factors(body, 1, *this);
        } catch (const sparse::Unsupported &) { throw Unsupported{}; }
    }

    void pochhammer(const Expression &base, const Expression &order, bool rising, std::int64_t power) {
        auto f = affine(order, power);
        auto domain = f;
        domain.power = 0;
        append(std::move(domain), true);
        if (!rising) exponential(number(-1), order, power);
        f.offset = minus(plus(f.offset, rising ? base : take(negate(base, context()))), w_.one());
        append(std::move(f), false);
    }
    void factorial(const Expression &arg, std::int64_t power) {
        append(affine(arg, power), true);
    }
    void binomial(const Expression &top, const Expression &bottom, std::int64_t power, bool nonzero) {
        append(affine(top, power), true);
        append(affine(bottom, -power), true);
        // For 0 <= top < bottom the reciprocal factorial is zero, not a
        // license to cancel the zero of a divisor in the original input.
        append(affine(take(subtract(top, bottom, context())), -power), nonzero);
    }
    void exponential(const Expression &base, const Expression &exponent, std::int64_t multiplicity) {
        const auto b = sparse_.recognize(base);
        if (b.size() != 1 || !sparse_.zero(sparse_.degree(b.front().powers))) throw Unsupported{};
        const auto f = affine(exponent, multiplicity);
        const auto step = [&](Expression &value, int slope) {
            if (slope && f.power)
                value = mul(value, take(power(b.front().coefficient, number(slope * f.power), context())));
        };
        step(n_step_, f.n);
        step(k_step_, f.k);
    }
    void rational(const Expression &arg, std::int64_t multiplicity, bool nonzero) {
        const auto terms = sparse_.recognize(arg);
        if (terms.empty()) throw Unsupported{};
        const auto power = small(multiplicity);
        if (terms.size() == 1 && sparse_.zero(sparse_.degree(terms.front().powers))) {
            const auto factor = take(lmcas::power(terms.front().coefficient, number(power), context()));
            numerator_ = times(numerator_, {{factor}});
            return;
        }
        if (nonzero && lower_ && !regular(terms)) throw Unsupported{};
        if (!power) return;
        auto &target = power > 0 ? numerator_ : denominator_;
        auto p = dense(terms);
        for (int i = std::abs(power); i; i >>= 1) {
            if (i & 1) target = times(target, p);
            if (i > 1) p = times(p, p);
        }
    }

    analysis::Telescoper pair() {
        for (int order = 1; order <= max_order; ++order) {
            auto equation = build(order);
            auto solution = solve(equation);
            if (!solution) continue;
            auto numerator = times(equation.backward, solution->y);
            auto &denominator = equation.terms.front();
            auto certificate = w_.zero();
            if (!numerator.empty()) certificate = take(divide(output(numerator), output(denominator), context()));
            w_.measure_output(certificate);
            analysis::Telescoper result{{}, std::move(certificate)};
            w_.storage(solution->coefficients.size());
            for (const auto &p : solution->coefficients) {
                auto value = w_.output(p);
                w_.measure_output(value);
                result.coefficients.push_back(std::move(value));
            }
            return result;
        }
        throw Unsupported{};
    }

    Expression sum(const Expression &body) {
        if (factors_.empty()) throw Unsupported{};
        for (int order = 1; order <= max_order; ++order) {
            const auto equation = build(order);
            auto solution = solve(equation);
            if (!solution) continue;
            if (auto first = homogeneous(equation, *solution))
                return initial_value_solution(body, std::move(solution->coefficients), *first);

            // A truncated lower edge may leave a forcing term. Extend only if
            // the original input is regular throughout the enlarged triangle.
            if (w_.is_zero(*lower_) || lower_->number_properties()->signbit) throw Unsupported{};
            const auto count = w_.exponent_size(*lower_);
            w_.storage(count);
            Telescoping full(index(), parameter(), context(), &w_.zero());
            full.input(body);
            auto first = full.homogeneous(equation, *solution);
            if (!first) throw Unsupported{};
            auto total = full.initial_value_solution(body, std::move(solution->coefficients), *first);
            for (std::size_t k = 0; k < count; ++k) {
                w_.step();
                auto term = take(substitute(body, take(rule(index(), take(numbers::from_unsigned(k, context())), context())), context()));
                total = minus(total, term);
            }
            return total;
        }
        throw Unsupported{};
    }

private:
    Context &context() { return execution.context(); }
    const Expression &index() const { return variables_[0]; }
    const Expression &parameter() const { return variables_[1]; }
    Expression number(std::int64_t n) { return take(integer(n, context())); }
    Expression mul(const Expression &a, const Expression &b) { return take(multiply(a, b, context())); }
    Expression plus(const Expression &a, const Expression &b) { return take(add(a, b, context())); }
    Expression minus(const Expression &a, const Expression &b) { return take(subtract(a, b, context())); }
    int small(std::int64_t n) {
        if (n < -max_degree || n > max_degree) throw Unsupported{};
        return static_cast<int>(n);
    }
    int small(const Expression &n) {
        const auto *value = detail::number(n);
        if (!value || !value->is_integer() || take(value->bit_length(execution)) > 7) throw Unsupported{};
        return small(take(value->to_i64(execution)));
    }
    Factor affine(const Expression &value, std::int64_t multiplicity) {
        Factor f{0, 0, w_.zero(), small(multiplicity)};
        for (const auto &term : sparse_.recognize(value)) {
            if (!term.coefficient.number_properties()->integer) throw Unsupported{};
            const int k = small(sparse_.power_at(term.powers, 0)), n = small(sparse_.power_at(term.powers, 1));
            if (k + n > 1) throw Unsupported{};
            if (k) f.k = small(term.coefficient);
            else if (n) f.n = small(term.coefficient);
            else f.offset = term.coefficient;
        }
        return f;
    }
    void append(Factor f, bool required) {
        if (!f.n && !f.k) {
            if (f.offset.number_properties()->integer && f.offset.number_properties()->signbit) throw Unsupported{};
            return;
        }
        // n = lower + u + v, k = lower + u, u,v >= 0.
        if (required && lower_ && (f.n < 0 || f.n + f.k < 0 ||
            plus(f.offset, mul(*lower_, number(f.n + f.k))).number_properties()->signbit)) throw Unsupported{};
        if (!f.power) return;
        for (auto &old : factors_) {
            w_.step();
            if (old.n == f.n && old.k == f.k && same_structure(old.offset, f.offset)) {
                old.power = small(old.power + f.power);
                return;
            }
        }
        w_.storage(w_.sum(factors_.size(), 1));
        factors_.push_back(std::move(f));
    }
    bool regular(const sparse::Polynomial &p) {
        // This also covers D(n,k+1) used by the common denominator at the
        // moving edge. Check original divisors even if they later cancel.
        if (lower_->number_properties()->signbit || !sparse_.zero(sparse_.degree(p.back().powers))) return false;
        for (const auto &term : p) {
            w_.step();
            if (term.coefficient.number_properties()->signbit != p.back().coefficient.number_properties()->signbit)
                return false;
        }
        return true;
    }
    KPoly dense(const sparse::Polynomial &terms) {
        KPoly p;
        for (const auto &term : terms) {
            const auto k = static_cast<std::size_t>(small(sparse_.power_at(term.powers, 0)));
            const auto n = static_cast<std::size_t>(small(sparse_.power_at(term.powers, 1)));
            if (p.size() <= k) { w_.storage(k + 1); p.resize(k + 1); }
            if (p[k].size() <= n) { w_.storage(n + 1); p[k].resize(n + 1, w_.zero()); }
            p[k][n] = term.coefficient;
        }
        return p;
    }
    void trim(KPoly &p) {
        while (!p.empty() && p.back().empty()) { w_.step(); p.pop_back(); }
    }
    KPoly times(const KPoly &a, const KPoly &b) {
        if (a.empty() || b.empty()) return {};
        const auto size = w_.sum(a.size(), b.size() - 1);
        if (size > max_degree + 1) throw Unsupported{};
        w_.storage(size);
        KPoly p(size);
        for (std::size_t i = 0; i < a.size(); ++i) {
            w_.step();
            if (a[i].empty()) continue;
            for (std::size_t j = 0; j < b.size(); ++j) {
                w_.step();
                if (b[j].empty()) continue;
                if (w_.sum(a[i].size(), b[j].size()) > max_degree + 2) throw Unsupported{};
                auto term = w_.convolution(a[i], b[j]);
                auto &coefficient = p[i + j];
                coefficient = coefficient.empty() ? std::move(term) : w_.combined(std::move(coefficient), term);
            }
        }
        return p;
    }
    KPoly shifted(const KPoly &p, int shift) {
        w_.storage(p.size());
        KPoly q;
        q.reserve(p.size());
        for (const auto &term : p) q.push_back(calculus::shift::translate(term, shift, w_));
        return q;
    }
    KPoly translate_k(const KPoly &p, std::int64_t shift) {
        KPoly q;
        const KPoly linear{{number(shift)}, {w_.one()}};
        for (auto it = p.rbegin(); it != p.rend(); ++it) {
            w_.step();
            if (q.empty()) q.push_back(w_.copy(*it));
            else {
                q = times(q, linear);
                q.front() = w_.combined(std::move(q.front()), *it);
            }
        }
        return q;
    }
    Poly at(const KPoly &p, const Poly &k) {
        Poly value;
        for (auto it = p.rbegin(); it != p.rend(); ++it)
            value = w_.combined(w_.convolution(value, k), *it);
        return value;
    }
    Expression output(const KPoly &p) {
        std::vector<Expression> terms;
        w_.storage(p.size());
        for (std::size_t i = 0; i < p.size(); ++i) {
            w_.step();
            if (p[i].empty()) continue;
            auto term = w_.output(p[i]);
            if (i) {
                auto monomial = i == 1 ? index() : take(power(index(), number(i), context()));
                term = same_structure(term, w_.one()) ? std::move(monomial) : mul(term, monomial);
            }
            terms.push_back(std::move(term));
        }
        return take(add(std::move(terms), context()));
    }

    void factorial_ratio(KPoly &p, const Factor &f, int from, int to) {
        for (int d = std::min(from, to) + 1; d <= std::max(from, to); ++d) {
            Poly constant{plus(f.offset, number(d))};
            if (f.n) constant.push_back(number(f.n));
            w_.trim(constant);
            KPoly linear{std::move(constant)};
            if (f.k) linear.push_back({number(f.k)});
            for (int i = 0; i < std::abs(f.power); ++i) p = times(p, linear);
        }
    }

    sparse::Polynomial sparse_terms(const KPoly &p) {
        sparse::Polynomial terms;
        for (std::size_t k = p.size(); k--;) {
            for (std::size_t n = p[k].size(); n--;) {
                if (w_.is_zero(p[k][n])) continue;
                auto powers = sparse_.identity();
                sparse_.set_power(powers, 0, number(k));
                sparse_.set_power(powers, 1, number(n));
                sparse_.push_term(terms, {std::move(powers), p[k][n]});
            }
        }
        return terms;
    }

    Poly specialize(const KPoly &p, const Expression &n) {
        auto image = w_.blank(p.size());
        for (std::size_t k = 0; k < p.size(); ++k)
            image[k] = w_.evaluated(p[k], n);
        return image;
    }

    void normal_form(Equation &eq) {
        auto &a = eq.forward, &b = eq.backward;
        if (a.size() == 1 || b.size() == 1) return;
        // Any integral shift in Q(n)[k] survives specialization preserving
        // both k-degrees (resultant criterion). Discard spurious candidates
        // by taking the actual bivariate gcd, never by numerical sampling.
        auto n = w_.zero();
        while (w_.is_zero(w_.evaluated(a.back(), n)) || w_.is_zero(w_.evaluated(b.back(), n)))
            n = plus(n, w_.one());
        auto left = specialize(a, n);
        auto right = calculus::shift::translate(specialize(b, n), 1, w_);
        for (const auto h : calculus::shift::dispersion(left, right, w_)) {
            w_.step();
            if (h > max_degree || a.size() == 1 || b.size() == 1) continue;
            const auto distance = static_cast<std::int64_t>(h) + 1;
            const auto common = sparse_.monic_gcd(sparse_terms(a), sparse_terms(translate_k(b, distance)));
            if (common.empty() || sparse_.zero(common.front().powers, 0)) continue;
            // Removing a shared zero of both sides of the shift identity
            // would lose a support break. Keep the unshortened identity then.
            if (lower_ && !regular(common)) continue;
            const auto factor = dense(common);
            KPoly c{{w_.one()}};
            bool valid = true;
            for (std::int64_t j = 1; j < distance; ++j) {
                auto term = translate_k(factor, -j);
                if (lower_ && !regular(sparse_terms(term))) { valid = false; break; }
                c = times(c, term);
            }
            if (!valid) continue;
            // d(k)/d(k-h) = C(k+1)/C(k), C = product_{j=1}^h d(k-j).
            // B here is already translated by -1 relative to Gosper's B.
            a = dense(sparse_.quotient(sparse_terms(a), common));
            b = dense(sparse_.quotient(sparse_terms(b), sparse_terms(translate_k(factor, -distance))));
            if (h) for (auto &term : eq.terms) term = times(term, c);
        }
    }

    Equation build(int order) {
        // Write F(n+j,k) = H(n,k) P_j(n,k)/Q_j(n,k). For each factorial
        // choose the smallest numerator or largest denominator argument over
        // all j; the remaining ratios P_j are polynomials, even at zeros.
        KPoly a{{k_step_}}, b{{w_.one()}};
        for (const auto &f : factors_) {
            w_.step();
            const int s = f.shift(order);
            if (f.power * f.k > 0) factorial_ratio(a, f, s, s + f.k);
            else if (f.power * f.k < 0) factorial_ratio(b, f, s - f.k, s);
        }
        // A(k) H(k) = B(k+1) H(k+1). Replacing H by H/D, D = product
        // Q_j, multiplies both A and B by D and clears the term denominators.
        KPoly d{{w_.one()}};
        std::vector<KPoly> divisors;
        if (denominator_.size() != 1 || denominator_.front().size() != 1) {
            w_.storage(order + 1);
            for (int j = 0; j <= order; ++j) {
                divisors.push_back(shifted(denominator_, j));
                d = times(d, divisors.back());
            }
            a = times(a, d);
            b = times(b, d);
        }
        Equation eq{std::move(a), std::move(b), {}};
        w_.storage(order + 1);
        auto weight = w_.one();
        for (int j = 0; j <= order; ++j) {
            auto p = shifted(numerator_, j);
            if (j && !same_structure(n_step_, w_.one())) {
                weight = mul(weight, n_step_);
                p = times(p, {{weight}});
            }
            for (const auto &f : factors_) {
                w_.step();
                if (f.power) factorial_ratio(p, f, f.shift(order), j * f.n);
            }
            for (std::size_t i = 0; i < divisors.size(); ++i)
                if (i != static_cast<std::size_t>(j)) p = times(p, divisors[i]);
            eq.terms.push_back(std::move(p));
        }
        normal_form(eq);
        return eq;
    }

    std::size_t unknowns(const Equation &eq) {
        const auto &a = eq.forward, &b = eq.backward;
        const auto size = std::max(a.size(), b.size());
        std::size_t rhs = 0;
        for (const auto &p : eq.terms) rhs = std::max(rhs, p.size());
        // A Y(k+1) - B Y(k) has degree deg(Y)+max(deg A,deg B),
        // except for leading cancellation. Then the next coefficient is
        // lc(Y) (deg(Y) lc(A) + A[d-1] - B[d-1]). (A=B, ch. 5-6.)
        if (a.size() != b.size() || !w_.combined(w_.copy(a.back()), b.back(), true).empty())
            return rhs >= size ? rhs - size + 1 : 0;
        std::size_t count = rhs + 2 > size ? rhs + 2 - size : 0;
        if (size > 1) {
            auto difference = w_.combined(w_.copy(b[size - 2]), a[size - 2], true);
            auto division = w_.division(std::move(difference), a.back(), false, field);
            if (division.remainder.empty() && division.quotient.size() <= 1) {
                const auto &d = division.quotient.empty() ? w_.zero() : division.quotient.front();
                if (d.number_properties()->integer && !d.number_properties()->signbit)
                    count = std::max(count, static_cast<std::size_t>(small(d) + 1));
            }
        }
        return count;
    }
    Poly quotient(Poly p, const Poly &d) {
        auto division = w_.division(std::move(p), d, false, field);
        if (!division.remainder.empty())
            throw Failure{ErrorCode::InternalInvariant, "inexact telescoper polynomial division"};
        return std::move(division.quotient);
    }
    // Column elimination over Q(n). Cross-multiply only the reduced ratio
    // of the two pivots, keeping the relation in Q[n] throughout.
    void subtract_multiple(KPoly &a, const Poly &left, const KPoly &b, const Poly &right) {
        w_.storage(std::max(a.size(), b.size()));
        a.resize(std::max(a.size(), b.size()));
        for (std::size_t i = 0; i < a.size(); ++i) {
            w_.step();
            if (left.size() != 1 || !same_structure(left.front(), w_.one())) a[i] = w_.convolution(a[i], left);
            if (i < b.size() && !b[i].empty())
                a[i] = w_.combined(std::move(a[i]), w_.convolution(b[i], right), true);
            if (a[i].size() > 4 * max_degree) throw Unsupported{};
        }
        trim(a);
    }
    void primitive(KPoly &relation) {
        auto common = w_.copy(relation.back());
        for (const auto &p : relation) {
            if (common.size() == 1) break;
            if (!p.empty()) common = w_.gcd(std::move(common), w_.copy(p), field);
        }
        auto numerator = w_.zero(), denominator = w_.one();
        for (auto &p : relation) {
            if (common.size() > 1) p = quotient(std::move(p), common);
            for (const auto &entry : p) {
                w_.step();
                const auto parts = take(numbers::rational_parts(entry, context()));
                numerator = take(numbers::gcd(numerator, parts.numerator, context()));
                denominator = take(numbers::lcm(denominator, parts.denominator, context()));
            }
        }
        if (relation.back().back().number_properties()->signbit) numerator = take(negate(numerator, context()));
        const auto factor = take(divide(numerator, denominator, context()));
        if (!same_structure(factor, w_.one()))
            for (auto &p : relation) p = w_.scale_divide(std::move(p), factor, field);
    }
    std::optional<Solution> solve(const Equation &eq) {
        const auto count = unknowns(eq);
        const auto width = w_.sum(count, eq.terms.size());
        struct Column { KPoly value, relation; };
        std::vector<Column> pivots;
        auto forward = eq.forward, backward = eq.backward;
        const Poly unit{w_.one()};
        for (std::size_t i = 0; i < width; ++i) {
            w_.storage(i + 1);
            Column col{{}, KPoly(i + 1)};
            col.relation.back() = unit;
            if (i < count) {
                col.value = backward;
                subtract_multiple(col.value, unit, forward, unit);
                if (i + 1 < count) {
                    forward = times(forward, {{w_.one()}, {w_.one()}});
                    w_.storage(w_.sum(backward.size(), 1));
                    backward.insert(backward.begin(), Poly{});
                }
            } else col.value = eq.terms[i - count];
            while (!col.value.empty()) {
                const auto size = col.value.size();
                if (pivots.size() < size) { w_.storage(size); pivots.resize(size); }
                auto &pivot = pivots[size - 1];
                if (pivot.value.empty()) break;
                const auto &a = col.value.back(), &b = pivot.value.back();
                auto division = w_.division(w_.copy(a), b, false, field);
                if (division.remainder.empty()) {
                    subtract_multiple(col.relation, unit, pivot.relation, division.quotient);
                    subtract_multiple(col.value, unit, pivot.value, division.quotient);
                } else {
                    auto g = w_.gcd(w_.copy(b), std::move(division.remainder), field);
                    auto left = quotient(w_.copy(b), g), right = quotient(w_.copy(a), g);
                    subtract_multiple(col.relation, left, pivot.relation, right);
                    subtract_multiple(col.value, left, pivot.value, right);
                }
            }
            if (i + 1 != width) {
                if (!col.value.empty()) pivots[col.value.size() - 1] = std::move(col);
                continue;
            }
            if (!col.value.empty()) return {};
            primitive(col.relation);
            Solution solution;
            w_.storage(width);
            for (std::size_t j = 0; j < width; ++j)
                (j < count ? solution.y : solution.coefficients).push_back(std::move(col.relation[j]));
            trim(solution.y);
            auto residual = times(eq.forward, translate_k(solution.y, 1));
            subtract_multiple(residual, unit, times(eq.backward, solution.y), unit);
            for (std::size_t j = 0; j < eq.terms.size(); ++j)
                subtract_multiple(residual, unit, eq.terms[j], solution.coefficients[j]);
            if (!residual.empty()) throw Failure{ErrorCode::InternalInvariant, "invalid telescoping certificate"};
            return solution;
        }
        return {};
    }

    std::optional<Expression> homogeneous(const Equation &eq, const Solution &solution) {
        const Poly lo = w_.is_zero(*lower_) ? Poly{} : Poly{*lower_};
        if (!at(eq.backward, lo).empty() && !at(solution.y, lo).empty()) return {};

        // Extend all rows to n+r. At k=n+i only rows j>=i belong to the
        // sum. The omitted rows must cancel in the polynomial envelope;
        // evaluating a rational certificate at a support zero is unsound.
        const int order = static_cast<int>(eq.terms.size()) - 1;
        std::optional<Expression> support_end;
        for (int i = 0; i <= order; ++i) {
            const auto previous = support_end;
            for (const auto &f : factors_) {
                w_.step();
                if (!f.power || !f.offset.number_properties()->integer) continue;
                const int slope = f.n + f.k;
                const auto edge = plus(f.offset, number(f.shift(order) + i * f.k));
                const auto value = plus(edge, mul(number(slope), *lower_));
                if (f.power > 0 && (slope < 0 || value.number_properties()->signbit))
                    return previous;
                if (f.power > 0 || slope > 0 || f.k > 0) continue;
                // A vanishing reciprocal factorial here also kills all
                // remaining tails. Keep exceptional earlier rows as data.
                if (value.number_properties()->signbit) support_end = *lower_;
                else if (slope < 0) {
                    auto rows = take(numbers::divmod(value, number(-slope), context())).quotient;
                    auto first = plus(*lower_, plus(rows, w_.one()));
                    if (!support_end || take(numeric_compare(first, *support_end, context())) < 0)
                        support_end = std::move(first);
                }
            }
            if (support_end && same_structure(*support_end, *lower_)) return support_end;
            if (!i) continue;
            const Poly edge{number(i), w_.one()};
            Poly omitted;
            for (int j = 0; j < i; ++j) {
                if (solution.coefficients[j].empty()) continue;
                omitted = w_.combined(std::move(omitted),
                    w_.convolution(solution.coefficients[j], at(eq.terms[j], edge)));
            }
            if (!omitted.empty()) return support_end;
            // G(n+r+1) = A(n+r) Y(n+r+1) H(n+r), without extending H
            // past the last legal factorial argument.
            if (i == order && !at(eq.forward, edge).empty() &&
                !at(solution.y, {number(i + 1), w_.one()}).empty()) return support_end;
        }
        return *lower_;
    }

    Expression initial(const Expression &body, const Expression &n) {
        const auto row = take(substitute(body, take(rule(parameter(), n, context())), context()));
        auto value = w_.zero();
        for (auto k = *lower_;; k = plus(k, w_.one())) {
            w_.step();
            auto item = take(substitute(row, take(rule(index(), k, context())), context()));
            const auto term = take(semantics::simplify(item, context()));
            if (!term.conditions().empty() || !term.expression().number_properties()) throw Unsupported{};
            value = plus(value, term.expression());
            if (take(numeric_equal(k, n, context()))) return value;
        }
    }

    Expression initial_value_solution(const Expression &body, std::vector<Poly> coefficients, Expression first) {
        auto &p = coefficients.front(), &q = coefficients.back();
        const int order = static_cast<int>(coefficients.size()) - 1;
        // Check the leading coefficient *before* cancelling common factors:
        // a singular row gives no information about the next initial value.
        if (w_.is_zero(q.front()) || lower_->number_properties()->signbit ||
            std::any_of(q.begin(), q.end(), [](const Expression &x) { return x.number_properties()->signbit; })) {
            for (const auto &root : calculus::shift::integer_roots(q, w_))
                if (take(numeric_compare(root, first, context())) >= 0) first = plus(root, w_.one());
        }
        std::vector<PiecewiseBranch> prefix;
        const auto save = [&](const Expression &n, Expression value) {
            w_.storage(w_.sum(prefix.size(), 1));
            prefix.push_back({std::move(value), take(relations::relation(RelationOp::Equal, parameter(), n, context()))});
        };
        for (auto n = *lower_; take(numeric_compare(n, first, context())) < 0; n = plus(n, w_.one())) {
            save(n, initial(body, n));
        }
        auto value = w_.zero();
        if (std::any_of(coefficients.begin() + 1, coefficients.end() - 1,
                        [](const Poly &c) { return !c.empty(); })) {
            // The recurrence solver uses lags at n, not shifts at n-r.
            std::vector<Expression> lags, values;
            w_.storage(2 * order);
            for (int i = 0; i < order; ++i) {
                auto a = std::move(coefficients[order - 1 - i]);
                if (a.empty()) lags.push_back(w_.zero());
                else {
                    auto b = w_.copy(q);
                    w_.cancel_common(a, b, field);
                    const auto numerator = w_.output(calculus::shift::translate(a, -order, w_));
                    const auto denominator = w_.output(calculus::shift::translate(b, -order, w_));
                    lags.push_back(take(divide(take(negate(numerator, context())), denominator, context())));
                }
                values.push_back(initial(body, plus(first, number(i))));
            }
            const auto solution = take(analysis::linear_recurrence(lags, w_.zero(), values, first, parameter(), context()));
            if (!solution) throw Unsupported{};
            const auto distance = take(semantics::simplify(minus(parameter(), first), context()));
            for (const auto &condition : solution->conditions)
                if (!condition.truth || condition.property != semantics::Property::Natural ||
                    !distance.conditions().empty() || !same_structure(condition.subject, distance.expression()))
                    throw Unsupported{};
            value = solution->value;
        } else if (p.empty()) {
            for (int i = 0; i < order; ++i) {
                auto n = plus(first, number(i));
                save(n, initial(body, n));
            }
        } else {
            // L(n) S(n+r) = P(n) S(n) splits into r hypergeometric
            // sequences, one per residue class of n-first.
            for (auto &x : p) x = take(negate(x, context()));
            w_.cancel_common(p, q, field);
            const auto distance = w_.is_zero(first) ? parameter() : minus(parameter(), first);
            const auto step = number(order);
            const auto m = order == 1 ? distance :
                take(apply(Function::Floor, take(divide(distance, step, context())), context()));
            for (int i = 0; i < order; ++i) {
                auto n = plus(first, number(i));
                value = initial(body, n);
                if (!w_.is_zero(value)) {
                    try {
                        value = solve_product(p, q, n, step, m, value);
                    } catch (const Unsupported &) {
                        if (p.size() != q.size() || order != 1) throw;
                        // Remove the geometric part. A rational solution can
                        // telescope shifted irreducible factors without roots.
                        const auto base = take(divide(p.back(), q.back(), context()));
                        auto numerator = calculus::shift::translate(p, -1, w_);
                        numerator = w_.scale_divide(std::move(numerator), base, field);
                        auto ratio = take(divide(w_.output(numerator),
                            w_.output(calculus::shift::translate(q, -1, w_)), context()));
                        auto amplitude = calculus::rational_recurrence({ratio}, w_.zero(), {value},
                            first, parameter(), context());
                        if (!amplitude.conditions.empty()) throw Unsupported{};
                        value = same_structure(base, w_.one()) ? amplitude.value :
                            mul(amplitude.value, take(power(base, m, context())));
                    }
                }
                if (i + 1 < order) {
                    const auto remainder = take(apply(Function::Remainder, {distance, step}, context()));
                    w_.storage(w_.sum(prefix.size(), 1));
                    prefix.push_back({std::move(value),
                        take(relations::relation(RelationOp::Equal, remainder, number(i), context()))});
                }
            }
        }
        return prefix.empty() ? value : take(piecewise(std::move(prefix), std::move(value), context()));
    }

    Expression solve_product(const Poly &p, const Poly &q, const Expression &first, const Expression &step,
                             const Expression &m, Expression initial) {
        // Normalize (t+s)_m to (t)_m (m+t)_s/(t)_s with 0<t<=1.
        // Complete residue classes then give product_{j=1}^d (j/d)_m
        // = (dm)! / d^(dm). No summand-specific identities are needed.
        auto base = take(divide(p.back(), q.back(), context()));
        if (!same_structure(step, w_.one()) && p.size() != q.size()) {
            const auto degree = static_cast<std::int64_t>(p.size()) - static_cast<std::int64_t>(q.size());
            base = mul(base, take(power(step, number(degree), context())));
        }
        std::vector<std::vector<int>> counts;
        const auto collect = [&](const Poly &poly, int sign) {
            if (poly.size() == 1) return true;
            std::size_t degree = 0;
            for (const auto &root : w_.roots(w_.copy(poly), solve::RootDomain::Real)) {
                if (!root.value.number_properties()) return false;
                const auto offset = take(divide(minus(first, root.value), step, context()));
                if (take(numeric_compare(offset, w_.zero(), context())) <= 0) return false;
                const auto parts = take(numbers::rational_parts(offset, context()));
                auto division = take(numbers::divmod(minus(parts.numerator, w_.one()), parts.denominator, context()));
                const int d = small(parts.denominator);
                const int j = small(division.remainder) + 1;
                const int s = small(division.quotient);
                if (counts.size() <= static_cast<std::size_t>(d)) { w_.storage(d + 1); counts.resize(d + 1); }
                if (counts[d].empty()) { w_.storage(d + 1); counts[d].resize(d + 1); }
                const int power = sign * static_cast<int>(root.multiplicity);
                counts[d][j] += power;
                degree = w_.sum(degree, root.multiplicity);
                for (int i = 0; i < s; ++i) {
                    w_.step();
                    auto c = take(divide(number(i * d + j), number(d), context()));
                    auto ratio = take(divide(plus(m, c), c, context()));
                    initial = mul(initial, power == 1 ? ratio : take(lmcas::power(ratio, number(power), context())));
                }
            }
            return degree == poly.size() - 1;
        };
        if (!collect(p, 1) || !collect(q, -1)) throw Unsupported{};
        for (int d = static_cast<int>(counts.size()) - 1; d > 0; --d) {
            w_.step();
            if (counts[d].empty()) continue;
            int exponent = counts[d][1];
            for (int j = 2; j <= d && exponent; ++j)
                if (std::gcd(j, d) == 1 && counts[d][j] != exponent) exponent = 0;
            // The multiplication theorem handles complete residue classes.
            // Keep the unpaired rising factorials instead of rejecting them.
            for (int j = 1; j <= d; ++j) {
                if (std::gcd(j, d) != 1 || counts[d][j] == exponent) continue;
                auto offset = take(divide(number(j), number(d), context()));
                auto factor = take(apply(Function::Rising, {std::move(offset), m}, context()));
                const int delta = counts[d][j] - exponent;
                if (std::abs(delta) != 1) factor = take(power(factor, number(std::abs(delta)), context()));
                initial = delta < 0 ? take(divide(initial, factor, context())) : mul(initial, factor);
            }
            if (!exponent) continue;
            for (int h = 1; h < d; ++h) {
                if (d % h) continue;
                if (counts[h].empty()) { w_.storage(h + 1); counts[h].resize(h + 1); }
                for (int j = 1; j <= h; ++j) {
                    w_.step();
                    if (std::gcd(j, h) == 1) counts[h][j] -= exponent;
                }
            }
            if (d > 1) base = mul(base, take(power(number(d), number(-d * exponent), context())));
            auto factorial = take(apply(Function::Factorial, d == 1 ? m : mul(number(d), m), context()));
            auto factor = std::abs(exponent) == 1 ? factorial :
                take(power(factorial, number(std::abs(exponent)), context()));
            if (exponent < 0) initial = take(divide(initial, factor, context()));
            else initial = same_structure(initial, w_.one()) ? factor : mul(initial, factor);
        }
        if (!same_structure(base, w_.one())) {
            auto exponential = take(power(base, m, context()));
            initial = same_structure(initial, w_.one()) ? exponential : mul(initial, exponential);
        }
        return initial;
    }

    std::vector<Expression> variables_;
    sparse::SparseWork sparse_;
    PolynomialWork w_;
    const Expression *lower_;
    Expression n_step_, k_step_;
    KPoly numerator_, denominator_;
    std::vector<Factor> factors_;
};
} // namespace

namespace analysis {
Outcome<std::optional<Telescoper>> zeilberger(const Expression &body, const Expression &index,
                                              const Expression &parameter, Context &context) {
    return algebra::polynomial_detail::recognized<Telescoper>([&] {
        detail::Execution execution(context);
        take(detail::measure(index, execution));
        take(detail::measure(parameter, execution));
        if (index.symbol_domain() != SymbolDomain::Complex || parameter.symbol_domain() != SymbolDomain::Complex ||
            same_structure(index, parameter))
            throw Failure{ErrorCode::InvalidArgument, "telescoping requires distinct index and parameter symbols"};
        detail::AssumptionScope k(context, index, BindingDomain::Integer);
        detail::AssumptionScope n(context, parameter, BindingDomain::Integer);
        Telescoping work(index, parameter, context);
        work.input(body);
        return work.pair();
    });
}
} // namespace analysis

namespace calculus {
std::optional<Expression> zeilberger_sum(const Expression &body, const IntegerRange &range, Context &context) {
    if (!range.lower.number_properties() || same_structure(range.variable, range.upper)) return {};
    try {
        if (range.upper.kind() != ExpressionKind::Symbol) {
            // Use the integer upper endpoint as the recurrence variable.
            // Reproject every term after the change of variables, so that
            // e.g. an unproved half-integral factorial is not admitted.
            const auto variables = take(free_variables(range.upper, context));
            if (variables.size() != 1 || same_structure(variables.front(), range.variable)) return {};
            const auto &n = variables.front();
            const auto bound = take(algebra::coefficients(range.upper, n, field, context));
            if (!bound || !bound->conditions.empty() || bound->coefficients.size() != 2) return {};
            detail::Execution execution(context);
            const auto endpoint = take(detail::fresh_variable("__endpoint",
                {&range.variable, &range.upper, &body}, execution));
            auto inverse = take(subtract(endpoint, bound->coefficients.front(), context));
            inverse = take(divide(inverse, bound->coefficients.back(), context));
            auto transformed = take(substitute(body, take(rule(n, inverse, context)), context));
            auto result = zeilberger_sum(transformed, {range.variable, range.lower, endpoint}, context);
            if (!result) return {};
            return take(substitute(*result, take(rule(endpoint, range.upper, context)), context));
        }
        if (range.upper.symbol_domain() != SymbolDomain::Complex) return {};
        detail::AssumptionScope k(context, range.variable, BindingDomain::Integer);
        detail::AssumptionScope n(context, range.upper, BindingDomain::Integer);
        Telescoping work(range.variable, range.upper, context, &range.lower);
        work.input(body);
        return work.sum(body);
    } catch (const Unsupported &) { return {}; }
}
} // namespace calculus
} // namespace lmcas
