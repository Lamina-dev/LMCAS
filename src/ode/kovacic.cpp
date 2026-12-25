#include <lmcas/calculus.hpp>
#include <lmcas/factorization.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>

#include "first_order_internal.hpp"
#include "algebra/rational_projection.hpp"

namespace lmcas::ode::strategy_detail {
namespace {
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::Fraction;
using algebra::polynomial_detail::PolynomialWork;
using semantics::Property;
using Kind = ExpressionKind;
constexpr auto rational = algebra::CoefficientDomain::Rational;

struct Expansion {
    Coefficients numerator;
    Expression residue;
};

struct Pole {
    Coefficients denominator;
    std::vector<Expansion> choices;
};

// Kovacic (1986), Riccati solutions over algebraic extensions of Q(x).
// Conjugate poles of a rational logarithmic derivative are treated together.
class Kovacic {
public:
    Kovacic(PolynomialWork &w, ConditionalWork &work)
        : w(w), work(work), context(work.context()), x(w.variable()), two(take(integer(2, context))) {}

    LinearFamily solve(const Fraction &r, const Expression &h, const std::optional<Expression> &point) {
        if (r.numerator.empty()) throw Unsupported{};
        try {
            return case_one(r, h);
        } catch (const Unsupported &) {
            // Failure to split over Q(x) does not rule out a quadratic extension.
        }
        try {
            return case_two(r, h, point);
        } catch (const Unsupported &) {
            return case_three(r, h, point);
        }
    }

private:
    LinearFamily case_one(const Fraction &r, const Expression &h) {
        const auto infinity = at_infinity(r);
        std::vector<Pole> poles;
        Coefficients a{w.one()};
        w.square_free_factors(w.copy(r.denominator), [&](Coefficients f, std::size_t order) {
            if (order > 1 && order % 2) throw Unsupported{};
            const auto append = [&](const Coefficients &factor) {
                work.require(w.output(factor), Property::Nonzero);
                auto pole = principal_parts(r, factor, order);
                a = w.convolution(a, pole.denominator);
                w.storage(w.sum(poles.size(), 1));
                poles.push_back(std::move(pole));
            };
            if (order == 1 || f.size() == 2) return append(f);
            for (const auto &factor : factors(f)) append(w.monic(w.input(factor.expression), rational));
        });
        const auto ar = w.convolution(quotient(square(a), r.denominator), r.numerator);
        return candidates(a, poles, infinity, [&](const Coefficients &b, std::size_t degree) -> std::optional<LinearFamily> {
            // u = P exp(int b/a); a P'' + 2 b P' + c P = 0.
            auto c = w.combined(square(b), w.convolution(b, w.differentiated(a)), true);
            c = w.combined(w.differentiated(b), quotient(w.combined(std::move(c), ar, true), a));
            const auto p = polynomial(a, b, c, degree);
            if (p.empty()) return std::nullopt;
            // A zero at a pole belongs to the other local exponent, which
            // is enumerated separately with a smaller polynomial degree.
            if (w.gcd(w.copy(p), w.copy(a), rational).size() > 1) return std::nullopt;
            return family(p, a, b, h);
        });
    }

    PolynomialWork &w;
    ConditionalWork &work;
    Context &context;
    const Expression &x;
    Expression two;

    Coefficients square(const Coefficients &p) { return w.convolution(p, p); }
    Coefficients mod(Coefficients p, const Coefficients &f) {
        return w.division(std::move(p), f, false, rational).remainder;
    }
    Coefficients quotient(Coefficients p, const Coefficients &f) {
        auto divided = w.division(std::move(p), f, false, rational);
        if (!divided.remainder.empty()) throw Unsupported{};
        return std::move(divided.quotient);
    }
    std::vector<algebra::PolynomialFactor> factors(const Coefficients &p) {
        auto result = take(algebra::factor_polynomial(w.output(p), x, context));
        if (!result || result->completeness != algebra::FactorizationCompleteness::Complete) throw Unsupported{};
        for (const auto &condition : result->factorization.conditions) work.append(condition);
        return std::move(result->factorization.factors);
    }
    std::optional<Expression> root(const Expression &value) {
        auto number = take(detail::number(value)->exact_square_root(work.execution()));
        if (!number) return std::nullopt;
        return take(detail::make_number(std::move(*number), work.execution()));
    }

    // Compute sqrt(d) in K = Q[x]/f. In K[t]/(t^2-d) a separating
    // element k*x+t has two degree-n factors exactly when d is a square.
    // Substitution in either factor then gives a linear equation for t.
    Coefficients field_root(const Coefficients &d, const Coefficients &f) {
        if (d.empty()) return {};
        if (d.size() == 1) {
            if (auto value = root(d.front())) return {*value};
            if (f.size() == 2) throw Unsupported{};
        }
        const auto n = f.size() - 1, size = w.product(2, n);
        for (std::size_t k = 1; ; k = w.sum(k, 1)) {
            const Coefficients shift{w.zero(), take(numbers::from_unsigned(k, context))};
            auto entries = w.blank(w.product(size, size));
            auto first = shift, second = w.copy(d);
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t i = 0; i < first.size(); ++i) {
                    entries[i * size + j] = first[i];
                    entries[(i + n) * size + j + n] = first[i];
                }
                for (std::size_t i = 0; i < second.size(); ++i) entries[i * size + j + n] = second[i];
                entries[(j + n) * size + j] = w.one();
                if (j + 1 < n) {
                    first = mod(w.convolution(first, {w.zero(), w.one()}), f);
                    second = mod(w.convolution(second, {w.zero(), w.one()}), f);
                }
            }
            auto action = take(matrix(size, size, std::move(entries), context));
            auto norm = take(linear_algebra::characteristic_polynomial(std::move(action), x, context));
            if (!norm) throw Unsupported{};
            const auto polynomial = w.input(*norm);
            if (w.gcd(w.copy(polynomial), w.differentiated(polynomial), rational).size() > 1) continue;
            const auto split = factors(polynomial);
            if (split.size() != 2) throw Unsupported{};
            const auto factor = w.input(split.front().expression);
            Coefficients u, v;
            for (auto it = factor.rbegin(); it != factor.rend(); ++it) {
                auto next = w.combined(w.convolution(shift, u), w.convolution(d, v));
                v = mod(w.combined(w.convolution(shift, v), u), f);
                u = mod(w.combined(std::move(next), {*it}), f);
            }
            auto result = mod(w.convolution(u, w.inverse_modulo(std::move(v), f, rational)), f);
            if (!mod(w.combined(square(result), d, true), f).empty()) throw Unsupported{};
            return result;
        }
    }

    Pole principal_parts(const Fraction &r, const Coefficients &f, std::size_t order) {
        if (order == 1) return {f, {{w.differentiated(f), take(numbers::from_unsigned(f.size() - 1, context))}}};
        // For a pole of order 2v, F=f^v and w=G/F+O(1), the Riccati
        // equation gives (2G-F')^2 = F'^2 + 4 F^2 r (mod F).
        const auto v = order / 2;
        auto block = w.copy(f);
        for (std::size_t i = 1; i < v; ++i) block = w.convolution(block, f);
        auto rest = quotient(w.copy(r.denominator), square(block));
        const auto local = mod(w.convolution(r.numerator, w.inverse_modulo(std::move(rest), block, rational)), block);
        const auto derivative = w.differentiated(block);
        const auto delta = mod(w.combined(square(derivative), w.convolution({take(integer(4, context))}, local)), block);
        auto lifted = field_root(mod(w.copy(delta), f), f);
        if (v > 1) {
            const auto inverse = w.inverse_modulo(w.convolution({two}, lifted), f, rational);
            auto power = w.copy(f);
            for (std::size_t i = 1; i < v; ++i) {
                const auto error = quotient(w.combined(w.copy(delta), square(lifted), true), power);
                lifted = w.combined(std::move(lifted), w.convolution(power, mod(w.convolution(error, inverse), f)));
                if (i + 1 < v) power = w.convolution(power, f);
            }
        }
        Pole pole{std::move(block), {}};
        for (bool minus : {false, true}) {
            auto g = w.scale_divide(w.combined(w.copy(derivative), lifted, minus), two, rational);
            const auto residue = g.size() + 1 == pole.denominator.size() ? g.back() : w.zero();
            pole.choices.push_back({std::move(g), residue});
            if (lifted.empty()) break;
        }
        return pole;
    }

    std::vector<Expansion> at_infinity(const Fraction &r) {
        const auto &num = r.numerator, &den = r.denominator;
        const auto leading = take(divide(num.back(), den.back(), context));
        if (num.size() < den.size()) {
            const auto order = den.size() - num.size();
            if (order == 1) throw Unsupported{};
            if (order > 2) return {{{}, w.zero()}, {{}, w.one()}};
            const auto delta = root(take(add(w.one(), take(multiply(take(integer(4, context)), leading, context)), context)));
            if (!delta) throw Unsupported{};
            std::vector<Expansion> result{{{}, take(divide(take(subtract(w.one(), *delta, context)), two, context))}};
            if (!w.is_zero(*delta)) result.push_back({{}, take(divide(take(add(w.one(), *delta, context)), two, context))});
            return result;
        }
        const auto degree = num.size() - den.size();
        if (degree % 2) throw Unsupported{};
        const auto top = root(leading);
        if (!top) throw Unsupported{};
        // Match S^2 to r down through degree m, then match S' + S^2
        // + 2 rho S/x at degree m-1 to obtain the total finite residue.
        const auto m = degree / 2;
        const auto divided = w.division(w.copy(num), den, false, rational);
        auto s = w.blank(m + 1);
        s[m] = *top;
        const auto twice = take(multiply(two, *top, context));
        for (std::size_t i = m; i; --i) {
            auto coefficient = divided.quotient[m + i - 1];
            for (std::size_t j = i; j < m; ++j)
                coefficient = take(subtract(coefficient, take(multiply(s[j], s[m + i - 1 - j], context)), context));
            s[i - 1] = take(divide(coefficient, twice, context));
        }
        auto tail = w.zero();
        if (m) {
            tail = divided.quotient[m - 1];
            for (std::size_t j = 0; j < m; ++j)
                tail = take(subtract(tail, take(multiply(s[j], s[m - 1 - j], context)), context));
        } else if (divided.remainder.size() + 1 == den.size() && !divided.remainder.empty()) {
            tail = take(divide(divided.remainder.back(), den.back(), context));
        }
        const auto offset = take(divide(take(numbers::from_unsigned(m, context)), two, context));
        const auto residue = take(divide(tail, twice, context));
        auto negative = w.combined({}, s, true);
        std::vector<Expansion> result;
        result.push_back({std::move(s), take(subtract(residue, offset, context))});
        result.push_back({std::move(negative), take(negate(take(add(residue, offset, context)), context))});
        return result;
    }

    Coefficients polynomial(const Coefficients &a, const Coefficients &b, const Coefficients &c, std::size_t n) {
        if (!n) return c.empty() ? Coefficients{w.one()} : Coefficients{};
        // x^2 L(x^k) = x^k (k(k-1)a + 2k x b + x^2 c). Descend
        // from the monic term. A second indicial root gives one free
        // coefficient, to be fixed by the remaining low-degree rows.
        const auto width = std::max({a.size(), w.sum(b.size(), 1), w.sum(c.size(), 2)});
        auto p = w.blank(w.sum(n, 1)), residual = w.blank(w.sum(n, width));
        Coefficients free, change;
        auto column = w.blank(width);
        for (std::size_t k = n;; --k) {
            const auto index = take(numbers::from_unsigned(k, context));
            const auto first = take(multiply(two, index, context));
            const auto second = take(multiply(index, take(subtract(index, w.one(), context)), context));
            for (std::size_t j = 0; j < width; ++j) {
                auto value = j < a.size() ? take(multiply(second, a[j], context)) : w.zero();
                if (j && j - 1 < b.size()) value = take(add(value, take(multiply(first, b[j - 1], context)), context));
                if (j >= 2 && j - 2 < c.size()) value = take(add(value, c[j - 2], context));
                column[j] = std::move(value);
            }
            const auto row = k + width - 1;
            if (k == n) {
                p[k] = w.one();
            } else if (w.is_zero(column.back())) {
                if (!w.is_zero(residual[row]) || !free.empty()) return {};
                free = w.blank(p.size());
                change = w.blank(residual.size());
                free[k] = w.one();
            } else {
                const auto pivot = take(negate(column.back(), context));
                p[k] = take(divide(residual[row], pivot, context));
                if (!free.empty()) free[k] = take(divide(change[row], pivot, context));
            }
            const auto accumulate = [&](Coefficients &out, const Expression &scale) {
                if (w.is_zero(scale)) return;
                for (std::size_t j = 0; j < width; ++j)
                    out[k + j] = take(add(out[k + j], take(multiply(scale, column[j], context)), context));
            };
            accumulate(residual, p[k]);
            if (!free.empty()) accumulate(change, free[k]);
            if (!k) break;
        }
        w.trim(change);
        if (!change.empty()) {
            const auto scale = take(divide(residual[change.size() - 1], change.back(), context));
            p = w.combined(std::move(p), w.convolution({scale}, free), true);
            residual = w.combined(std::move(residual), w.convolution({scale}, change), true);
        } else w.trim(residual);
        if (!residual.empty()) return {};
        return p;
    }

    // Twice the local exponent of v = u1 u2. At a double pole the
    // exponents are 1, 1 +/- sqrt(1+4 beta), beta = lim (x-c)^2 r.
    Coefficients double_exponents(const Coefficients &beta) {
        Coefficients result{two};
        if (beta.size() != 1) return result;
        const auto delta = root(take(add(w.one(), take(multiply(take(integer(4, context)), beta[0], context)), context)));
        if (!delta || w.is_zero(*delta)) return result;
        const auto shift = take(multiply(two, *delta, context));
        if (shift.number_properties()->integer) {
            result.push_back(take(subtract(two, shift, context)));
            result.push_back(take(add(two, shift, context)));
        }
        return result;
    }

    LinearFamily case_two(const Fraction &r, const Expression &h, const std::optional<Expression> &point) {
        const auto &num = r.numerator, &den = r.denominator;
        Coefficients infinity;
        if (den.size() > num.size() && den.size() - num.size() >= 2) {
            if (den.size() - num.size() == 2)
                infinity = double_exponents({take(divide(num.back(), den.back(), context))});
            else infinity = {w.zero(), two, take(integer(4, context))};
        } else {
            infinity = {take(subtract(take(numbers::from_unsigned(den.size(), context)),
                take(numbers::from_unsigned(num.size(), context)), context))};
        }
        Coefficients a{w.one()};
        std::vector<Pole> poles;
        w.square_free_factors(w.copy(den), [&](Coefficients f, std::size_t order) {
            const auto append = [&](Coefficients factor) {
                work.require(w.output(factor), Property::Nonzero);
                const auto df = w.differentiated(factor);
                Coefficients exponents;
                if (order == 2) {
                    auto rest = quotient(w.copy(den), square(factor));
                    auto inverse = w.inverse_modulo(w.convolution(rest, square(df)), factor, rational);
                    exponents = double_exponents(mod(w.convolution(num, inverse), factor));
                } else exponents = {take(numbers::from_unsigned(order == 1 ? 4 : order, context))};
                const auto degree = take(numbers::from_unsigned(factor.size() - 1, context));
                a = w.convolution(a, factor);
                Pole pole{std::move(factor), {}};
                for (const auto &e : exponents) {
                    const auto residue = take(divide(e, two, context));
                    pole.choices.push_back({w.convolution({residue}, df), take(multiply(residue, degree, context))});
                }
                w.storage(w.sum(poles.size(), 1));
                poles.push_back(std::move(pole));
            };
            if (order != 2 || f.size() == 2) return append(std::move(f));
            for (const auto &factor : factors(f)) append(w.monic(w.input(factor.expression), rational));
        });
        std::vector<Expansion> limits;
        for (const auto &e : infinity) limits.push_back({{}, take(divide(e, two, context))});
        return candidates(a, poles, limits, [&](const Coefficients &b, std::size_t degree) {
            return symmetric_square(r, a, b, degree, h, point);
        });
    }

    template<class Solve>
    LinearFamily candidates(const Coefficients &a, std::vector<Pole> &poles,
        const std::vector<Expansion> &infinity, Solve solve) {
        // Put all principal parts over a; the remaining residue at
        // infinity is the degree of the polynomial factor.
        for (auto &pole : poles) {
            const auto multiplier = quotient(w.copy(a), pole.denominator);
            for (auto &part : pole.choices) part.numerator = w.convolution(part.numerator, multiplier);
        }
        auto lower = w.blank(w.sum(poles.size(), 1));
        for (std::size_t i = poles.size(); i; --i) {
            const auto &choices = poles[i - 1].choices;
            auto minimum = choices.front().residue;
            for (std::size_t j = 1; j < choices.size(); ++j)
                if (take(numeric_compare(choices[j].residue, minimum, context)) < 0) minimum = choices[j].residue;
            lower[i - 1] = take(add(lower[i], minimum, context));
        }
        const auto search = [&](const auto &self, std::size_t index, const Coefficients &b,
                                const Expression &degree) -> std::optional<LinearFamily> {
            detail::Recursion recursion(work.execution());
            if (!recursion) throw recursion.error();
            work.step();
            if (take(numeric_compare(degree, lower[index], context)) < 0) return std::nullopt;
            if (index < poles.size()) {
                for (const auto &part : poles[index].choices) {
                    auto result = self(self, index + 1, w.combined(w.copy(b), part.numerator),
                        take(subtract(degree, part.residue, context)));
                    if (result) return result;
                }
                return std::nullopt;
            }
            if (!degree.number_properties()->integer) return std::nullopt;
            return solve(b, w.exponent_size(degree));
        };
        for (const auto &part : infinity) {
            auto result = search(search, 0, w.convolution(a, part.numerator), part.residue);
            if (result) return std::move(*result);
        }
        throw Unsupported{};
    }

    // A polynomial in the kernel of a symmetric power, with prescribed
    // degree. Lower-degree kernel vectors alone do not realize this chart.
    template<class Column>
    Coefficients kernel_polynomial(std::size_t n, std::size_t rows, Column image) {
        const auto columns = w.sum(n, 1);
        auto entries = w.blank(w.product(rows, columns));
        auto p = w.blank(columns);
        for (std::size_t k = 0; k < columns; ++k) {
            p.resize(k + 1, w.zero());
            p[k] = w.one();
            auto column = image(p);
            for (std::size_t j = 0; j < column.size(); ++j) entries[j * columns + k] = std::move(column[j]);
            p[k] = w.zero();
        }
        const auto matrix_value = take(matrix(rows, columns, std::move(entries), context));
        const auto kernel = take(linear_algebra::nullspace(matrix_value, context));
        if (!kernel) return {};
        const auto count = kernel->shape()->cols;
        for (std::size_t j = 0; j < count; ++j) {
            if (w.is_zero(take(kernel->child(n * count + j)))) continue;
            for (std::size_t i = 0; i < columns; ++i) p[i] = take(kernel->child(i * count + j));
            return p;
        }
        return {};
    }

    // A finite projective orbit consists of distinct solution lines.
    // At a regular singularity at most one of them has the larger
    // exponent. At infinity at most one has the smaller growth rate.
    // These are the square-free possibilities in Kovacic's E sets.
    Coefficients orbit_exponents(const Expression &delta, int n, bool infinity) {
        Coefficients result;
        const auto half = take(integer(n / 2, context));
        for (int j : {0, 1}) {
            const auto shift = take(multiply(take(integer(n / 2 - j, context)), delta, context));
            const auto exponent = infinity ? take(add(half, shift, context)) : take(subtract(half, shift, context));
            const auto e = take(multiply(take(integer(12 / n, context)), exponent, context));
            if (e.number_properties()->integer) result.push_back(exponent);
        }
        return result;
    }

    LinearFamily case_three(const Fraction &r, const Expression &h, const std::optional<Expression> &point) {
        const auto &num = r.numerator, &den = r.denominator;
        if (den.size() < w.sum(num.size(), 2)) throw Unsupported{};
        const auto difference = [&](const Expression &beta) {
            auto delta = root(take(add(w.one(), take(multiply(take(integer(4, context)), beta, context)), context)));
            if (!delta || w.is_zero(*delta)) throw Unsupported{};
            return *delta;
        };
        const auto infinity = den.size() == num.size() + 2 ?
            difference(take(divide(num.back(), den.back(), context))) : w.one();
        Coefficients a{w.one()}, differences;
        std::vector<Pole> poles;
        w.square_free_factors(w.copy(den), [&](Coefficients f, std::size_t order) {
            // A genuine simple pole forces a logarithm (unipotent monodromy).
            if (order != 2) throw Unsupported{};
            a = w.convolution(a, f);
            const auto append = [&](Coefficients factor) {
                const auto rest = quotient(w.copy(den), square(factor));
                const auto inverse = w.inverse_modulo(w.convolution(rest, square(w.differentiated(factor))), factor, rational);
                const auto beta = mod(w.convolution(num, inverse), factor);
                if (beta.size() != 1) throw Unsupported{};
                w.storage(w.sum(poles.size(), 1));
                differences.push_back(difference(beta.front()));
                poles.push_back({std::move(factor), {}});
            };
            if (f.size() == 2) return append(std::move(f));
            for (const auto &factor : factors(f)) append(w.monic(w.input(factor.expression), rational));
        });
        const auto ar = w.convolution(quotient(square(a), den), num);
        for (int n : {4, 6, 12}) {
            std::vector<Expansion> limits;
            for (const auto &exponent : orbit_exponents(infinity, n, true)) limits.push_back({{}, exponent});
            if (limits.empty()) continue;
            bool possible = true;
            for (std::size_t i = 0; i < poles.size(); ++i) {
                auto &pole = poles[i];
                pole.choices.clear();
                const auto df = w.differentiated(pole.denominator);
                const auto degree = take(numbers::from_unsigned(df.size(), context));
                for (const auto &exponent : orbit_exponents(differences[i], n, false))
                    pole.choices.push_back({w.convolution({exponent}, df), take(multiply(exponent, degree, context))});
                if (pole.choices.empty()) {
                    possible = false;
                    break;
                }
            }
            if (!possible) continue;
            try {
                return candidates(a, poles, limits, [&](const Coefficients &b, std::size_t degree) {
                    return finite_orbit(a, ar, b, n, degree, h, point);
                });
            } catch (const Unsupported &) {
                // The next orbit degree has a different exponent lattice.
            }
        }
        throw Unsupported{};
    }

    std::optional<LinearFamily> finite_orbit(const Coefficients &a, const Coefficients &ar,
        const Coefficients &b, int n, std::size_t degree, const Expression &h, const std::optional<Expression> &point) {
        // Q(t) = sum C_j t^(n-j), t = a u'/u. The Riccati flow gives
        // C_j = P_(n-j)/j! in Kovacic's recurrence. C_(n+1) must vanish.
        const auto da = w.differentiated(a);
        std::vector<Coefficients> c(n + 1);
        const auto residual = [&](const Coefficients &p) {
            c[0] = w.copy(p);
            for (int j = 0;; ++j) {
                auto shift = w.combined(w.convolution({take(integer(j, context))}, da), b, true);
                auto next = w.combined(w.convolution(shift, c[j]), w.convolution(a, w.differentiated(c[j])), true);
                if (j) {
                    auto term = w.convolution({take(integer(n - j + 1, context))}, c[j - 1]);
                    next = w.combined(std::move(next), w.convolution(ar, term), true);
                }
                if (j == n) return next;
                c[j + 1] = w.scale_divide(std::move(next), take(integer(j + 1, context)), rational);
            }
        };
        Coefficients p{w.one()};
        if (degree) {
            const auto rows = w.sum(w.sum(degree, 1), w.product(n + 1, a.size() - 2));
            p = kernel_polynomial(degree, rows, residual);
            if (p.empty()) return std::nullopt;
        }
        if (!residual(p).empty()) return std::nullopt;

        // Riccati transport is projectively invertible at ordinary points:
        // a single exact square-free fiber certifies distinct lines throughout.
        auto fiber = w.blank(n + 1);
        for (std::size_t i = 0;; i = w.sum(i, 1)) {
            const auto at = take(numbers::from_unsigned(i, context));
            if (w.is_zero(w.evaluated(a, at)) || w.is_zero(w.evaluated(p, at))) continue;
            for (int j = 0; j <= n; ++j) fiber[n - j] = w.evaluated(c[j], at);
            break;
        }
        if (w.gcd(w.copy(fiber), w.differentiated(fiber), rational).size() > 1) return std::nullopt;

        // At a zero of P use z = 1/(t-k), Y = a u' - k u. Choose
        // a rational k missing the orbit at the requested ordinary point.
        const bool reciprocal = point && w.is_zero(w.evaluated(p, *point));
        int k = 0;
        if (reciprocal) {
            if (w.is_zero(w.evaluated(a, *point))) return std::nullopt;
            while (w.is_zero(w.evaluated(c.back(), *point))) {
                if (k == n) return std::nullopt;
                ++k;
                // Q(t+1) by synthetic division.
                for (int i = n; i > 0; --i)
                    for (int j = 1; j <= i; ++j) c[j] = w.combined(std::move(c[j]), c[j - 1]);
            }
            std::reverse(c.begin(), c.end());
        }
        const auto leading = w.output(c.front());
        work.require(leading, Property::Nonzero);
        Coefficients arguments{w.zero()};
        for (int i = n; i > 0; --i)
            arguments.push_back(take(divide(w.output(c[i]), leading, context)));
        const auto z = take(apply(Function::RootOf, std::move(arguments), context));
        const auto s = w.output(a);
        auto rate = z, density = w.one();
        if (reciprocal) {
            const auto shift = take(integer(k, context));
            const auto offset = w.combined(w.copy(da), {shift}, true);
            auto slope = w.combined(w.convolution({shift}, offset), ar);
            const auto coefficient = w.output(slope);
            rate = take(add(w.output(offset), take(multiply(coefficient, z, context)), context));
            density = take(negate(coefficient, context));
        }
        return orbit_basis(z, take(divide(rate, s, context)), density, s, reciprocal, h);
    }

    LinearFamily orbit_basis(const Expression &z, const Expression &rate, const Expression &density,
        const Expression &s, bool reciprocal, const Expression &h) {
        // root_of labels a local simple germ, not a global sorting of roots.
        // A real germ stays real, and a conjugate pair cannot coalesce.
        const auto integral = [&](const Expression &value) {
            return take(lmcas::primitive(value, {x, x, BindingDomain::Real}, context));
        };
        const auto re = [&](const Expression &value) { return take(apply(Function::RealPart, value, context)); };
        const auto im = [&](const Expression &value) { return take(apply(Function::ImagPart, value, context)); };
        const auto product = [&](const Expression &u, const Expression &v) { return take(multiply(u, v, context)); };
        const auto amplitude = take(apply(Function::Exp, integral(re(rate)), context));
        const auto phase = integral(im(rate));
        auto cosine = take(apply(Function::Cos, phase, context));
        auto sine = take(apply(Function::Sin, phase, context));
        auto real = amplitude;
        if (reciprocal) {
            const auto even = take(subtract(product(re(z), cosine), product(im(z), sine), context));
            sine = take(add(product(re(z), sine), product(im(z), cosine), context));
            cosine = even;
            real = product(re(z), amplitude);
        }
        // Real line: reduction of order with W=1. In the reciprocal
        // chart Y2=Y J, u2=u J-a/Y, J'=-a (d(Y')/du)/Y^2.
        auto second = product(real, integral(take(divide(density, take(power(amplitude, two, context)), context))));
        if (reciprocal) second = take(subtract(second, take(divide(s, amplitude, context)), context));
        const auto real_sheet = take(relations::relation(RelationOp::Equal, im(z), w.zero(), context));
        const auto gauge = work.function(Function::Exp, work.negative(primitive(h)));
        const auto solution = [&](const Expression &line, const Expression &projection) {
            auto value = take(piecewise({{line, real_sheet}}, product(amplitude, projection), context));
            return product(gauge, value);
        };
        Coefficients solutions{solution(real, cosine), solution(second, sine)};
        // All projections are real; requiring the underlying algebraic
        // sheet itself to be real would discard the conjugate branch.
        for (const auto &value : solutions) work.measure_output(value);
        work.measure_output(w.zero());
        return {std::move(solutions), w.zero(), {}};
    }

    // v = F P, F'/F = b/a. Write v^(j) = F U_j / a^j and solve
    // v''' - 4 r v' - 2 r' v = 0 over Q, including resonant degrees.
    std::optional<LinearFamily> symmetric_square(const Fraction &r, const Coefficients &a,
        const Coefficients &b, std::size_t n, const Expression &h, const std::optional<Expression> &point) {
        const auto &num = r.numerator, &den = r.denominator;
        const auto da = w.differentiated(a), a2 = square(a);
        const auto c = w.combined(w.copy(b), da, true), d = w.combined(w.copy(c), da, true);
        const auto next = [&](const Coefficients &u, const Coefficients &shift) {
            return w.combined(w.convolution(a, w.differentiated(u)), w.convolution(shift, u));
        };
        const auto four = take(integer(4, context));
        const auto ar = w.convolution(a2, w.convolution({four}, num));
        auto derivative = w.combined(w.convolution(a, w.differentiated(num)),
            w.convolution(num, quotient(w.convolution(a, w.differentiated(den)), den)), true);
        derivative = w.convolution(a2, w.convolution({two}, derivative));
        const auto image = [&](const Coefficients &monomial) {
            const auto u = next(monomial, b);
            auto column = w.combined(w.convolution(den, next(next(u, c), d)), w.convolution(ar, u), true);
            return w.combined(std::move(column), w.convolution(derivative, monomial), true);
        };
        Coefficients p{w.one()};
        if (n) {
            const auto rows = w.sum(w.sum(n, w.product(3, a.size() - 1)), std::max(den.size(), num.size()));
            p = kernel_polynomial(n, rows, image);
            if (p.empty()) return std::nullopt;
        } else if (!image(p).empty()) return std::nullopt;
        const auto u = next(p, b), t = next(u, c);
        // q = (v'^2 - 2 v v'' + 4 r v^2)/(4 F^2). Its numerator
        // before division by F^2 is constant. Zero gives a repeated line.
        auto delta = w.combined(square(u), w.convolution({two}, w.convolution(t, p)), true);
        delta = w.combined(w.convolution(den, delta), w.convolution(ar, square(p)));
        if (delta.empty()) return std::nullopt;
        auto divisor = w.convolution({four}, w.convolution(den, a2));
        w.cancel_common(delta, divisor, rational);
        return quadratic_family(r, a, p, u, t, {std::move(delta), std::move(divisor)}, h, point);
    }

    LinearFamily quadratic_family(const Fraction &r, const Coefficients &a, const Coefficients &p,
        const Coefficients &u, const Coefficients &t, const Fraction &discriminant,
        const Expression &h, const std::optional<Expression> &point) {
        const auto ratio = [&](const Coefficients &top, const Coefficients &bottom) {
            return work.arithmetic(Kind::Divide, w.output(top), w.output(bottom));
        };
        const auto q = ratio(discriminant.numerator, discriminant.denominator);
        const auto root = work.function(Function::Sqrt, work.function(Function::Abs, q));
        const auto polynomial = w.output(p);
        auto scale = polynomial, rate = root;
        std::optional<Expression> center;
        if (point && work.is_zero(w.evaluated(p, *point))) {
            // At a simple zero of P use z = u' + k u instead. The product
            // z1 z2/F = T/(2 a^2) + k U/a + (k^2-r) P cannot vanish
            // for both k=0 and k=1 since U/a=P' there.
            const auto half = w.convolution({two}, square(a));
            const auto k = work.is_zero(w.evaluated(t, *point)) ? w.one() : w.zero();
            const auto det = work.arithmetic(Kind::Subtract, k, ratio(r.numerator, r.denominator));
            const auto slope = ratio(u, a);
            const auto shifted = work.arithmetic(Kind::Multiply, k, polynomial);
            center = work.arithmetic(Kind::Add, work.arithmetic(Kind::Divide, slope, two), shifted);
            scale = work.arithmetic(Kind::Add, ratio(t, half), work.arithmetic(Kind::Add,
                work.arithmetic(Kind::Multiply, k, slope), work.arithmetic(Kind::Multiply, det, polynomial)));
            rate = work.arithmetic(Kind::Multiply, rate, det);
        }
        work.require(scale, Property::Nonzero);
        const auto phase = [&] {
            if (!center) {
                // For K = sqrt(|q|)/P we have K'/K = -U/(a P).
                // Integrate the exact differential d(a P K) before
                // introducing absolute values into a quadrature.
                const auto ap = w.convolution(a, p);
                const auto coefficient = w.combined(w.differentiated(ap), u, true);
                if (coefficient.size() <= 1) {
                    const auto product = work.arithmetic(Kind::Multiply, w.output(a), root);
                    if (!coefficient.empty()) return work.arithmetic(Kind::Divide, product, coefficient.front());
                    return work.arithmetic(Kind::Multiply, product,
                        primitive(work.arithmetic(Kind::Divide, w.one(), w.output(ap))));
                }
            }
            return primitive(work.arithmetic(Kind::Divide, rate, scale));
        }();
        const auto amplitude = work.arithmetic(Kind::Divide, work.function(Function::Exp, work.negative(primitive(h))),
            work.function(Function::Sqrt, root));
        const auto magnitude = work.function(Function::Sqrt, work.function(Function::Abs, scale));
        const auto envelope = work.arithmetic(center ? Kind::Divide : Kind::Multiply, amplitude, magnitude);
        const auto branch = [&](bool positive) {
            auto even = work.function(positive ? Function::Cosh : Function::Cos, phase);
            auto odd = work.function(positive ? Function::Sinh : Function::Sin, phase);
            if (center) {
                const auto odd_part = work.arithmetic(Kind::Multiply, root, odd);
                odd = work.arithmetic(Kind::Subtract, work.arithmetic(Kind::Multiply, *center, odd),
                    work.arithmetic(Kind::Multiply, root, even));
                even = work.arithmetic(positive ? Kind::Subtract : Kind::Add,
                    work.arithmetic(Kind::Multiply, *center, even), odd_part);
            }
            return Coefficients{work.arithmetic(Kind::Multiply, envelope, even),
                work.arithmetic(Kind::Multiply, envelope, odd)};
        };
        for (const auto sign : {Property::Positive, Property::Negative}) {
            const auto proof = take(semantics::query(q, sign, context));
            if (proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty())
                return basis(branch(sign == Property::Positive));
        }
        auto positive = branch(true);
        const auto negative = branch(false);
        const auto above = take(relations::relation(RelationOp::Greater, q, w.zero(), context));
        for (std::size_t i = 0; i < positive.size(); ++i)
            positive[i] = take(piecewise({{positive[i], above}}, negative[i], context));
        return basis(std::move(positive));
    }

    Expression primitive(const Expression &value) {
        if (w.is_zero(value)) return w.zero();
        detail::AssumptionScope scope(context, work.conditions());
        const auto task = take(lmcas::primitive(value, {x, x, BindingDomain::Real}, context));
        const auto result = take(calculus::antiderivative(task, context));
        // Keep a local quadrature rather than introduce a branch cut or a
        // pole of one particular closed form on the regular interval.
        if (!result.conditions().empty()) return task;
        return result.expression();
    }

    LinearFamily family(const Coefficients &p, const Coefficients &a, const Coefficients &b, const Expression &h) {
        // For E'/E=b/a, write u2=T/E+P E J. Choose T P'=-1 mod P
        // to remove the apparent poles at ordinary zeros of P. Exact
        // division gives J'=H/(a E^2) and certifies W(P E,u2)=1.
        Coefficients t;
        auto numerator = w.copy(a);
        if (p.size() > 1) {
            const auto dp = w.differentiated(p);
            t = w.inverse_modulo(w.combined({}, dp, true), p, rational);
            auto correction = w.combined(w.convolution(t, dp), w.convolution(p, w.differentiated(t)), true);
            numerator = w.combined(std::move(numerator), w.convolution(a, correction));
            const auto product = w.convolution(t, p);
            numerator = w.combined(std::move(numerator), w.convolution(w.convolution({two}, b), product));
            numerator = quotient(std::move(numerator), square(p));
        }
        const auto denominator = w.output(a);
        const auto ratio = [&](const Coefficients &values) {
            return work.arithmetic(Kind::Divide, w.output(values), denominator);
        };
        const auto phase = primitive(ratio(b)), gauge = primitive(h);
        const auto exponential = [&](const Expression &argument) { return work.function(Function::Exp, argument); };
        const auto first = work.arithmetic(Kind::Multiply, w.output(p),
            exponential(work.arithmetic(Kind::Subtract, phase, gauge)));
        const auto density = work.arithmetic(Kind::Multiply, ratio(numerator),
            exponential(work.arithmetic(Kind::Multiply, work.negative(two), phase)));
        auto second = work.arithmetic(Kind::Multiply, first, primitive(density));
        if (!t.empty()) second = work.arithmetic(Kind::Add, second, work.arithmetic(Kind::Multiply,
            w.output(t), exponential(work.negative(work.arithmetic(Kind::Add, phase, gauge)))));
        // Undoing the gauge multiplies the Wronskian by exp(-2 int h),
        // nonzero on every real component of the original regular domain.
        return basis({first, second});
    }

    LinearFamily basis(Coefficients solutions) {
        for (const auto &solution : solutions) {
            work.input(solution);
            work.measure_output(solution);
        }
        work.measure_output(w.zero());
        return {std::move(solutions), w.zero(), {}};
    }
};
} // namespace

LinearFamily kovacic(const Expression &r, const Expression &h, const Expression &x,
    const std::optional<Expression> &point, ConditionalWork &work) {
    algebra::polynomial_detail::RationalProjection projection(x, work.context());
    auto &w = projection.work();
    auto potential = projection.input(r);
    w.cancel_common(potential.numerator, potential.denominator, rational);
    projection.input(h);
    for (const auto &hole : projection.holes()) work.require(w.output(hole), Property::Nonzero);
    auto family = Kovacic(w, work).solve(potential, h, point);
    for (const auto &condition : w.premises()) work.append(condition);
    if (point) {
        if (work.depends(*point, x))
            throw Failure{ErrorCode::InvalidArgument, "initial point must be independent of the variable"};
        const auto at = take(rule(x, work.stored_input(*point), work.context()));
        try {
            specialize_conditions(work.conditions(), at, work);
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
            throw Unsupported{};
        }
    }
    work.measure_conditions();
    family.conditions = work.release_conditions();
    return family;
}
} // namespace lmcas::ode::strategy_detail
