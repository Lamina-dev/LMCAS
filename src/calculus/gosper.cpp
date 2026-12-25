#include "gosper.hpp"
#include "shift.hpp"
#include "algebra/rational_projection.hpp"

#include <lmcas/factorization.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/rules.hpp>
#include <algorithm>

namespace lmcas::calculus {
namespace {
using algebra::polynomial_detail::Fraction;
using algebra::polynomial_detail::RationalProjection;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using shift::Poly;
using shift::Work;
using shift::translate;
constexpr auto field = algebra::CoefficientDomain::Rational;

Poly quotient(Poly p, const Poly &divisor, Work &work) {
    if (divisor.size() == 1) {
        if (take(numeric_equal(divisor.front(), work.one(), work.context()))) return p;
        return work.scale_divide(std::move(p), divisor.front(), field);
    }
    auto result = work.division(std::move(p), divisor, false, field);
    if (!result.remainder.empty()) throw Unsupported{};
    return std::move(result.quotient);
}

// Gosper pairs nearest factors first, transporting each common divisor h
// steps. Abramov pairs the outermost first and includes both endpoints.
enum class ShiftProduct { Gosper, Abramov };
Poly shift_product(Poly &a, Poly &b, ShiftProduct kind, Work &work) {
    Poly product{work.one()};
    auto shifts = shift::dispersion(a, b, work);
    if (kind == ShiftProduct::Abramov) std::reverse(shifts.begin(), shifts.end());
    for (const auto h : shifts) {
        work.step();
        if (a.size() == 1 || b.size() == 1) break;
        const auto distance = static_cast<std::int64_t>(h);
        const auto divisor = work.gcd(work.copy(a), translate(b, distance, work), field);
        if (divisor.size() == 1) continue;
        a = quotient(std::move(a), divisor, work);
        b = quotient(std::move(b), translate(divisor, -distance, work), work);
        const auto count = kind == ShiftProduct::Gosper ? h : work.sum(h, 1);
        work.storage(work.sum(product.size(), work.product(count, divisor.size() - 1)));
        for (std::size_t i = 0; i < count; ++i)
            product = work.convolution(product, translate(divisor, static_cast<std::int64_t>(i) - distance, work));
    }
    return product;
}

// Write sum p_j E^j = sum b_i Delta^i by translating E = 1 + Delta.
// On k^d the highest possible power is d+s, s=max(deg b_i-i), and its
// coefficient is the indicial polynomial sum lc(b_i) d^(falling i).
std::size_t coefficient_count(const std::vector<Poly> &p, const Poly &rhs, Work &work) {
    work.storage(p.size());
    std::vector<Poly> b;
    b.reserve(p.size());
    for (const auto &term : p) b.push_back(work.copy(term));
    for (std::size_t i = 1; i < b.size(); ++i)
        for (std::size_t j = b.size() - 1; j >= i; --j)
            b[j - 1] = work.combined(std::move(b[j - 1]), b[j]);

    // Offset s by p.size() so negative degree changes need no signed arithmetic.
    std::size_t leading = 0;
    for (std::size_t i = 0; i < b.size(); ++i)
        if (!b[i].empty()) leading = std::max(leading, work.sum(b[i].size(), b.size() - 1 - i));
    Poly indicial;
    for (std::size_t i = b.size(); i-- > 0;) {
        if (!indicial.empty()) {
            const auto offset = take(negate(take(numbers::from_unsigned(i, work.context())), work.context()));
            indicial = work.convolution(indicial, {offset, work.one()});
        }
        if (!b[i].empty() && work.sum(b[i].size(), b.size() - 1 - i) == leading)
            indicial = work.combined(std::move(indicial), {b[i].back()});
    }
    const auto size = work.sum(rhs.size(), b.size());
    std::size_t count = !rhs.empty() && size > leading ? size - leading : 0;
    for (const auto &root : shift::integer_roots(indicial, work))
        if (!root.number_properties()->signbit) count = std::max(count, work.sum(work.exponent_size(root), 1));
    return count;
}

// Each column is L(k^j). Gosper needs only a particular solution; Hyper
// needs every independent polynomial multiplier for the same ratio.
Poly polynomial_solution(std::vector<Poly> p, Poly rhs, Work &work,
                         std::vector<Poly> *basis = nullptr) {
    auto &context = work.context();
    const auto count = coefficient_count(p, rhs, work);
    if (!count) {
        if (!rhs.empty()) throw Unsupported{};
        return {};
    }
    std::size_t size = rhs.size();
    for (const auto &term : p) size = std::max(size, work.sum(term.size(), count - 1));
    auto entries = work.blank(work.product(size, count));
    for (std::size_t i = 0; i < p.size(); ++i) {
        auto &term = p[i];
        if (term.empty()) continue;
        const Poly factor{take(numbers::from_unsigned(i, context)), work.one()};
        for (std::size_t j = 0; j < count; ++j) {
            for (std::size_t k = 0; k < term.size(); ++k) {
                if (work.is_zero(term[k])) continue;
                auto &entry = entries[k * count + j];
                entry = take(add(entry, term[k], context));
            }
            if (j + 1 < count) term = work.convolution(term, factor);
        }
    }
    work.storage(size);
    rhs.resize(size, work.zero());
    const auto solution = take(linear_algebra::solve(take(matrix(size, count, std::move(entries), context)),
        take(vector(std::move(rhs), context)), context));
    if (!solution || std::holds_alternative<linear_algebra::InconsistentSolution>(*solution)) throw Unsupported{};
    const auto *unique = std::get_if<linear_algebra::UniqueSolution>(&*solution);
    if (!unique && basis) {
        const auto &space = std::get<linear_algebra::ParametricSolution>(*solution);
        const auto width = space.free_columns.size();
        work.storage(width);
        for (std::size_t j = 0; j < width; ++j) {
            auto column = work.blank(count);
            for (std::size_t i = 0; i < count; ++i) column[i] = take(space.basis.child(i * width + j));
            work.trim(column);
            basis->push_back(std::move(column));
        }
    }
    const auto &result = unique ? unique->values : std::get<linear_algebra::ParametricSolution>(*solution).particular;
    auto coefficients = work.blank(count);
    for (std::size_t i = 0; i < count; ++i) coefficients[i] = take(result.child(i));
    work.trim(coefficients);
    return coefficients;
}

void regular(const Poly &p, const Expression &lower, const Expression &upper, Work &work) {
    if (p.empty()) throw Unsupported{};
    for (const auto &root : shift::integer_roots(p, work))
        if (!shift::excludes(root, lower, upper, work)) throw Unsupported{};
}

std::vector<Poly> clear_denominators(std::vector<Fraction> terms, Work &work) {
    Poly common{work.one()};
    for (auto &term : terms) {
        if (term.numerator.empty()) continue;
        work.cancel_common(term.numerator, term.denominator, field);
        if (term.denominator.size() <= 1) continue;
        const auto gcd = work.gcd(work.copy(common), work.copy(term.denominator), field);
        common = work.convolution(quotient(std::move(common), gcd, work), term.denominator);
    }
    work.storage(terms.size());
    std::vector<Poly> result;
    result.reserve(terms.size());
    for (auto &term : terms) {
        work.step();
        if (term.numerator.empty()) result.emplace_back();
        else if (common.size() == 1) result.push_back(quotient(std::move(term.numerator), term.denominator, work));
        else result.push_back(work.convolution(term.numerator, quotient(work.copy(common), term.denominator, work)));
    }
    return result;
}

Poly universal_denominator(const std::vector<Poly> &p, const Expression &first, Work &work) {
    auto denominator = work.copy(p.front());
    if (p.size() > 1) {
        auto a = translate(p.back(), -static_cast<std::int64_t>(p.size() - 1), work);
        denominator = shift_product(a, denominator, ShiftProduct::Abramov, work);
    }
    // The universal denominator may have removable poles even at initial
    // indices. A regular solution cannot need any of these linear factors.
    const auto infinity = take(lmcas::infinity(InfinitySign::Positive, work.context()));
    for (const auto &root : shift::integer_roots(denominator, work)) {
        if (shift::excludes(root, first, infinity, work)) continue;
        const Poly factor{take(negate(root, work.context())), work.one()};
        do {
            denominator = quotient(std::move(denominator), factor, work);
        } while (work.is_zero(work.evaluated(denominator, root)));
    }
    return denominator;
}

struct RecurrenceTerm {
    Fraction weight;
    Fraction ratio;
};

class HypergeometricTerm : public RationalProjection {
public:
    HypergeometricTerm(const IntegerRange &range, Context &context)
        : RationalProjection(range.variable, context), execution(execution_), range_(range),
          weight_{one(), one()}, ratio_{one(), one()}, kernel_(work_.one()) {}

    void rational(const Expression &value, std::int64_t m, bool nonzero) {
        detail::AssumptionScope binding(context(), variable_, BindingDomain::Integer);
        auto factor = input(value);
        if (nonzero) exclude(factor.numerator);
        include(weight_, std::move(factor), m);
    }
    void pochhammer(const Expression &base, const Expression &order, bool rising, std::int64_t m) {
        auto a = affine(order);
        require_natural(a);
        // A fractional offset never crosses a gamma pole at an integer index.
        if (a.size() == 2) {
            const auto start = rising ? base : take(negate(base, context()));
            a.front() = take(add(a.front(), take(subtract(start, work_.one(), context())), context()));
            factorial_ratio(a, m);
            if (!rising && m % 2 && !take(numbers::divmod(a[1], take(integer(2, context())), context()))
                                        .remainder.number_properties()->zero)
                ratio_.numerator = work_.combined({}, ratio_.numerator, true);
        }
        retain(take(apply(rising ? Function::Rising : Function::Falling, {base, order}, context())), m);
    }
    void factorial(const Expression &argument, std::int64_t m) {
        const auto a = affine(argument);
        require_natural(a);
        factorial_ratio(a, m);
        retain(take(apply(Function::Factorial, argument, context())), m);
    }
    void binomial(const Expression &top, const Expression &bottom, std::int64_t m, bool nonzero) {
        const auto a = affine(top), b = affine(bottom);
        require_natural(a);
        require_natural(b);
        const auto difference = work_.combined(work_.copy(a), b, true);
        if (!natural(difference)) {
            // Binomial is zero for bottom > top. Intersect its support only
            // after checking both arguments on the whole original interval.
            if (nonzero) throw Unsupported{};
            if (difference.size() == 1) {
                weight_.numerator.clear();
                return;
            }
            const bool decreasing = difference[1].number_properties()->signbit;
            const auto slope = decreasing ? take(negate(difference[1], context())) : difference[1];
            auto division = take(numbers::divmod(difference.front(), slope, context()));
            auto bound = std::move(division.quotient);
            if (division.remainder.number_properties()->signbit)
                bound = take(subtract(bound, work_.one(), context()));
            if (!decreasing) bound = take(negate(bound, context()));
            auto &limit = decreasing ? last_ : first_;
            if (!limit || (decreasing ? take(numeric_compare(bound, *limit, context())) < 0
                                      : take(numeric_compare(bound, *limit, context())) > 0))
                limit = std::move(bound);
        }
        factorial_ratio(a, m);
        factorial_ratio(b, -m);
        factorial_ratio(difference, -m);
        retain(take(apply(Function::Binomial, {top, bottom}, context())), m);
    }
    void exponential(const Expression &base, const Expression &exponent, std::int64_t m) {
        const auto a = affine(exponent);
        detail::AssumptionScope binding(context(), variable_, BindingDomain::Integer);
        const auto scalar = work_.input(base);
        if (scalar.size() != 1) throw Unsupported{};
        if (a.size() == 2 && m) {
            const auto step = take(multiply(a[1], take(integer(m, context())), context()));
            ratio_.numerator = work_.convolution(ratio_.numerator, {take(power(scalar.front(), step, context()))});
        }
        retain(take(power(scalar.front(), exponent, context())), m);
    }

    Expression sum() {
        for (const auto &hole : holes()) regular(hole, range_.lower, range_.upper, work_);
        if (!work_.premises().empty()) throw Unsupported{};
        auto &p = weight_.numerator, &q = weight_.denominator;
        if (p.empty()) return work_.zero();
        const auto lower = endpoint(range_.lower, first_, RelationOp::Less);
        const auto upper = endpoint(range_.upper, last_, RelationOp::Greater);
        std::optional<Expression> empty;
        if (first_ || last_) {
            auto condition = take(relations::relation(RelationOp::Less, upper, lower, context()));
            const auto proof = take(relations::truth(condition, context()));
            if (proof.conditions().empty() && proof.verdict() == semantics::Verdict::Proven) return work_.zero();
            if (!proof.conditions().empty() || proof.verdict() != semantics::Verdict::Disproven)
                empty = std::move(condition);
        }
        work_.cancel_common(p, q, field);

        // For t = p H / q, normalize the ratio of H/q. Keeping p on the
        // right avoids artificial poles of a certificate at zeros of t.
        auto &a = ratio_.numerator, &b = ratio_.denominator;
        if (q.size() > 1) {
            a = work_.convolution(a, q);
            b = work_.convolution(b, translate(q, 1, work_));
        }
        work_.cancel_common(a, b, field);
        const auto c = shift_product(a, b, ShiftProduct::Gosper, work_);
        b = translate(b, -1, work_);
        auto rhs = work_.convolution(c, p);
        auto x = polynomial_solution({work_.combined({}, b, true), a}, work_.copy(rhs), work_);
        auto left = work_.convolution(b, x);
        auto right = work_.combined(std::move(rhs), left);
        auto denominator = work_.convolution(q, c);
        // Evaluate G(upper+1) as G(upper)+t(upper), never outside the
        // original factorial domain. Cancel before specialising endpoints.
        const auto start = boundary(std::move(left), work_.copy(denominator), lower);
        const auto end = boundary(std::move(right), std::move(denominator), upper);
        auto result = take(subtract(end, start, context()));
        if (empty) result = take(piecewise({{work_.zero(), *empty}}, std::move(result), context()));
        return result;
    }

    // Normalize the forcing kernel to one at the first recurrence step.
    // Its rational weight may vanish; only the kernel must be nonzero.
    RecurrenceTerm forcing_term() {
        for (const auto &hole : holes()) regular(hole, range_.lower, range_.upper, work_);
        if (!work_.premises().empty() || first_ || last_) throw Unsupported{};
        if (!weight_.numerator.empty()) {
            auto value = take(substitute(kernel_, take(rule(variable_, range_.lower, context())), context()));
            if (!value.number_properties()) value = work_.normal(std::move(value));
            if (!value.number_properties() || value.precision() || work_.is_zero(value) ||
                !work_.premises().empty()) throw Unsupported{};
            weight_.numerator = work_.convolution(weight_.numerator, {value});
            work_.cancel_common(ratio_.numerator, ratio_.denominator, field);
        }
        return {std::move(weight_), std::move(ratio_)};
    }

    detail::Execution &execution;
private:
    Context &context() { return work_.context(); }
    Poly affine(const Expression &argument) {
        detail::AssumptionScope binding(context(), variable_, BindingDomain::Integer);
        auto result = work_.input(argument);
        if (result.size() > 2) throw Unsupported{};
        for (const auto &entry : result) if (!entry.number_properties()->integer) throw Unsupported{};
        return result;
    }
    bool natural(const Poly &a) {
        if (a.empty()) return true;
        if (a.size() == 1) return !a.front().number_properties()->signbit;
        const auto &point = a[1].number_properties()->signbit ? range_.upper : range_.lower;
        const auto proof = take(semantics::query(work_.output(a, point), semantics::Property::Nonnegative, context()));
        return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
    }
    void require_natural(const Poly &a) {
        if (!natural(a)) throw Unsupported{};
    }
    void include(Fraction &target, Fraction factor, std::int64_t m) {
        if (!m) return;
        if (m < 0) {
            m = -m;
            std::swap(factor.numerator, factor.denominator);
        }
        if (static_cast<std::uint64_t>(m) > std::numeric_limits<std::size_t>::max()) throw Unsupported{};
        const auto times = static_cast<std::size_t>(m);
        target.numerator = work_.convolution(target.numerator, powered(std::move(factor.numerator), times));
        target.denominator = work_.convolution(target.denominator, powered(std::move(factor.denominator), times));
    }
    void factorial_ratio(const Poly &a, std::int64_t m) {
        if (a.size() < 2 || !m) return;
        const bool reverse = a[1].number_properties()->signbit;
        const auto steps = work_.exponent_size(reverse ? take(negate(a[1], context())) : a[1]);
        work_.storage(work_.sum(steps, 1));
        auto product = one();
        auto offset = a.front();
        for (std::size_t i = 0; i < steps; ++i) {
            if (!reverse) offset = take(add(offset, work_.one(), context()));
            product = work_.convolution(product, {offset, a[1]});
            if (reverse) offset = take(subtract(offset, work_.one(), context()));
        }
        include(ratio_, {std::move(product), one()}, reverse ? -m : m);
    }
    void retain(Expression factor, std::int64_t m) {
        if (!m) return;
        if (m != 1) factor = take(power(std::move(factor), take(integer(m, context())), context()));
        kernel_ = take(multiply(kernel_, std::move(factor), context()));
    }
    Expression endpoint(const Expression &point, const std::optional<Expression> &bound, RelationOp outside) {
        if (!bound) return point;
        const auto condition = take(relations::relation(outside, point, *bound, context()));
        const auto proof = take(relations::truth(condition, context()));
        if (!proof.conditions().empty() || proof.verdict() == semantics::Verdict::Undetermined)
            return take(piecewise({{*bound, condition}}, point, context()));
        return proof.verdict() == semantics::Verdict::Proven ? *bound : point;
    }
    Expression boundary(Poly numerator, Poly denominator, const Expression &point) {
        if (numerator.empty()) return work_.zero();
        work_.cancel_common(numerator, denominator, field);
        regular(denominator, first_ ? *first_ : range_.lower, last_ ? *last_ : range_.upper, work_);
        auto value = take(divide(work_.output(numerator, point), work_.output(denominator, point), context()));
        auto term = take(substitute(kernel_, take(rule(variable_, point, context())), context()));
        value = take(multiply(std::move(value), std::move(term), context()));
        auto result = take(semantics::simplify(value, context()));
        return result.conditions().empty() ? result.expression() : value;
    }

    const IntegerRange &range_;
    Fraction weight_, ratio_;
    Expression kernel_;
    std::optional<Expression> first_, last_;
};

// For y = H R, divide through by H(k) and accumulate H(k+i)/H(k).
// The final entry is the transformed right hand side.
std::vector<Poly> twisted(const std::vector<Poly> &p, const Fraction &ratio, Fraction rhs, Work &work) {
    work.storage(work.sum(p.size(), 1));
    std::vector<Fraction> terms;
    terms.reserve(p.size() + 1);
    Fraction product{{work.one()}, {work.one()}};
    for (std::size_t i = 0; i < p.size(); ++i) {
        if (i) {
            const auto h = static_cast<std::int64_t>(i - 1);
            product.numerator = work.convolution(product.numerator, translate(ratio.numerator, h, work));
            product.denominator = work.convolution(product.denominator, translate(ratio.denominator, h, work));
            work.cancel_common(product.numerator, product.denominator, field);
        }
        terms.push_back({work.convolution(p[i], product.numerator), work.copy(product.denominator)});
    }
    terms.push_back(std::move(rhs));
    return clear_denominators(std::move(terms), work);
}

Fraction abramov(std::vector<Poly> p, const Expression &first, Work &work, std::vector<Poly> *basis) {
    auto rhs = std::move(p.back());
    p.pop_back();
    auto denominator = universal_denominator(p, first, work);
    if (denominator.size() > 1) {
        work.storage(work.sum(p.size(), 1));
        std::vector<Fraction> terms;
        terms.reserve(p.size() + 1);
        for (std::size_t i = 0; i < p.size(); ++i)
            terms.push_back({std::move(p[i]), translate(denominator, static_cast<std::int64_t>(i), work)});
        terms.push_back({std::move(rhs), {work.one()}});
        p = clear_denominators(std::move(terms), work);
        rhs = std::move(p.back());
        p.pop_back();
    }
    return {polynomial_solution(std::move(p), std::move(rhs), work, basis), std::move(denominator)};
}

// Two kernels are similar iff their quotient has a rational antidifference
// in the multiplicative sense. Pair translates in both directions to obtain
// U/V with (U/V)(k+1)/(U/V)(k) equal to the quotient of their ratios.
std::optional<Fraction> similar(const Fraction &a, const Fraction &b, const Expression &first, Work &work) {
    auto top = work.convolution(a.numerator, b.denominator);
    auto bottom = work.convolution(a.denominator, b.numerator);
    auto &context = work.context();
    if (top.size() != bottom.size() || !take(numeric_equal(top.back(), bottom.back(), context))) return {};
    work.cancel_common(top, bottom, field);
    auto u = shift_product(top, bottom, ShiftProduct::Gosper, work);
    auto v = shift_product(bottom, top, ShiftProduct::Gosper, work);
    if (top.size() != 1 || bottom.size() != 1) return {};
    work.cancel_common(u, v, field);
    const auto scale = take(divide(work.evaluated(v, first), work.evaluated(u, first), context));
    return Fraction{work.convolution(u, {scale}), std::move(v)};
}

std::vector<RecurrenceTerm> forcing_terms(const Expression &forcing, const IntegerRange &range, Work &work) {
    using Kind = ExpressionKind;
    std::vector<RecurrenceTerm> groups{{{{}, {work.one()}}, {{work.one()}, {work.one()}}}};
    detail::Execution execution(work.context());
    const auto collect = [&](const auto &self, const Expression &value, bool negative) -> void {
        detail::Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        work.step();
        if (value.kind() == Kind::Negate) return self(self, take(value.child(0)), !negative);
        if (value.kind() == Kind::Add || value.kind() == Kind::NaryAdd || value.kind() == Kind::Subtract) {
            for (std::size_t i = 0; i < value.child_count(); ++i)
                self(self, take(value.child(i)), negative != (i && value.kind() == Kind::Subtract));
            return;
        }
        HypergeometricTerm term(range, work.context());
        hypergeometric_factors(value, 1, term);
        auto part = term.forcing_term();
        auto &weight = part.weight;
        if (weight.numerator.empty()) return;
        if (negative) weight.numerator = work.combined({}, weight.numerator, true);
        for (auto &group : groups) {
            auto factor = similar(part.ratio, group.ratio, range.lower, work);
            if (!factor) continue;
            auto &sum = group.weight;
            auto denominator = work.convolution(weight.denominator, factor->denominator);
            auto numerator = work.convolution(weight.numerator, factor->numerator);
            sum.numerator = work.combined(work.convolution(sum.numerator, denominator),
                                          work.convolution(numerator, sum.denominator));
            sum.denominator = work.convolution(sum.denominator, denominator);
            work.cancel_common(sum.numerator, sum.denominator, field);
            return;
        }
        work.storage(work.sum(groups.size(), 1));
        groups.push_back(std::move(part));
    };
    collect(collect, forcing, false);
    return groups;
}

std::vector<Poly> divisors(const Poly &p, const Expression &first, Work &work) {
    std::vector<Poly> result{{work.one()}};
    if (p.size() == 1) return result;
    auto factors = take(algebra::factor_polynomial(work.output(p), work.variable(), work.context()));
    if (!factors || factors->completeness != algebra::FactorizationCompleteness::Complete) throw Unsupported{};
    const auto infinity = take(lmcas::infinity(InfinitySign::Positive, work.context()));
    for (const auto &factor : factors->factorization.factors) {
        const auto f = work.input(factor.expression);
        if (f.size() == 2) {
            const auto root = take(negate(f.front(), work.context()));
            if (root.number_properties()->integer && !shift::excludes(root, first, infinity, work)) continue;
        }
        const auto count = result.size();
        const auto size = work.product(count, work.sum(factor.multiplicity, 1));
        work.storage(size);
        result.reserve(size);
        for (std::size_t j = count; j < size; ++j)
            result.push_back(work.convolution(result[j - count], f));
    }
    return result;
}

// Petkovsek's normal form H(k+1)/H(k) = z A(k)/B(k), y(k) = H(k) C(k).
// A | p_0 and B | p_r(k-r+1); the top degree determines z before solving
// the polynomial equation for C. The rational class was handled by Abramov.
void hyper(const std::vector<Poly> &p, const Expression &first, std::vector<RecurrenceTerm> &basis, Work &work) {
    const auto r = p.size() - 1;
    if (basis.size() >= r) return;
    const auto numerators = divisors(p.front(), first, work);
    const auto denominators = divisors(translate(p.back(), 1 - static_cast<std::int64_t>(r), work), first, work);
    for (const auto &a : numerators) for (const auto &b : denominators) {
        work.step();
        std::size_t highest = 0, ties = 0;
        auto characteristic = work.blank(p.size());
        for (std::size_t i = 0; i <= r; ++i) {
            if (p[i].empty()) continue;
            const auto degree = work.sum(p[i].size(), work.sum(work.product(i, a.size() - 1),
                                                               work.product(r - i, b.size() - 1)));
            if (degree > highest) {
                highest = degree;
                ties = 0;
                std::fill(characteristic.begin(), characteristic.begin() + i, work.zero());
            }
            if (degree == highest) {
                characteristic[i] = p[i].back();
                ++ties;
            }
        }
        if (ties < 2 || !shift::dispersion(a, b, work).empty()) continue;
        work.trim(characteristic);
        auto roots = work.roots(work.square_free(std::move(characteristic)), solve::RootDomain::Real, true);
        for (const auto &root : roots) {
            const auto &z = root.value;
            if (!z.number_properties() || work.is_zero(z)) continue;
            if (a.size() == 1 && b.size() == 1 && take(numeric_equal(z, work.one(), work.context()))) continue;
            Fraction ratio{work.convolution(a, {z}), work.copy(b)};
            auto q = twisted(p, ratio, {{}, {work.one()}}, work);
            q.pop_back();
            std::vector<Poly> kernel;
            polynomial_solution(std::move(q), {}, work, &kernel);
            for (auto &c : kernel) {
                work.storage(work.sum(basis.size(), 1));
                basis.push_back({{std::move(c), {work.one()}}, {work.copy(ratio.numerator), work.copy(b)}});
            }
        }
    }
}

Expression factorial_product(Poly p, const Expression &first, Work &work, bool &terminates) {
    auto &context = work.context();
    const auto &n = work.variable();
    auto result = work.one();
    for (const auto &root : shift::integer_roots(p, work)) {
        const auto offset = take(add(root, work.one(), context));
        const auto start = take(subtract(first, offset, context));
        if (!start.number_properties()) continue;
        const auto factor = [&] {
            if (start.number_properties()->signbit && !start.number_properties()->zero) {
                // A factorial quotient would pass through a pole. The finite
                // product vanishes from the first zero factor onward.
                terminates = true;
                return take(apply(Function::Rising, {take(subtract(first, root, context)),
                    take(subtract(n, first, context))}, context));
            }
            auto end = take(subtract(n, offset, context));
            return take(divide(take(apply(Function::Factorial, end, context)),
                               take(apply(Function::Factorial, start, context)), context));
        }();
        const Poly linear{take(negate(root, context)), work.one()};
        do {
            p = quotient(std::move(p), linear, work);
            result = take(multiply(result, factor, context));
        } while (work.is_zero(work.evaluated(p, root)));
    }
    if (p.size() > 1) {
        const auto end = take(subtract(n, work.one(), context));
        auto rest = take(lmcas::product(work.output(p), {n, first, end}, context));
        result = take(multiply(result, std::move(rest), context));
    }
    return result;
}

Expression formula(RecurrenceTerm term, const Expression &first, Work &work, bool &terminates) {
    auto &context = work.context();
    auto &f = term.weight;
    work.cancel_common(f.numerator, f.denominator, field);
    auto value = take(divide(work.output(f.numerator), work.output(f.denominator), context));
    auto &a = term.ratio.numerator, &b = term.ratio.denominator;
    const auto z = take(divide(a.back(), b.back(), context));
    if (!take(numeric_equal(z, work.one(), context))) {
        auto exponent = take(subtract(work.variable(), first, context));
        value = take(multiply(value, take(power(z, std::move(exponent), context)), context));
    }
    if (a.size() > 1)
        value = take(multiply(value, factorial_product(work.monic(std::move(a), field), first, work, terminates), context));
    if (b.size() > 1) {
        bool pole = false;
        auto divisor = factorial_product(work.monic(std::move(b), field), first, work, pole);
        if (pole) throw Unsupported{};
        value = take(divide(value, std::move(divisor), context));
    }
    return value;
}

Poly samples(const RecurrenceTerm &term, const Expression &first, std::size_t count, Work &work) {
    auto values = work.blank(count);
    auto &context = work.context();
    auto kernel = work.one();
    for (std::size_t i = 0; i < count; ++i) {
        const auto point = take(add(first, take(numbers::from_unsigned(i, context)), context));
        const auto at = [&](const Fraction &f) {
            return take(divide(work.evaluated(f.numerator, point), work.evaluated(f.denominator, point), context));
        };
        values[i] = take(multiply(kernel, at(term.weight), context));
        if (i + 1 < count) kernel = take(multiply(kernel, at(term.ratio), context));
    }
    return values;
}

std::optional<Expression> fit(const std::vector<RecurrenceTerm> &basis, const Poly &initial,
                              const Expression &first, Work &work) {
    if (basis.empty()) return {};
    auto &context = work.context();
    auto entries = work.blank(work.product(initial.size(), basis.size()));
    for (std::size_t j = 0; j < basis.size(); ++j) {
        auto column = samples(basis[j], first, initial.size(), work);
        for (std::size_t i = 0; i < initial.size(); ++i) entries[i * basis.size() + j] = std::move(column[i]);
    }
    auto solution = take(linear_algebra::solve(take(matrix(initial.size(), basis.size(), std::move(entries), context)),
        take(vector(work.copy(initial), context)), context));
    if (!solution || std::holds_alternative<linear_algebra::InconsistentSolution>(*solution)) return {};
    if (auto *unique = std::get_if<linear_algebra::UniqueSolution>(&*solution)) return std::move(unique->values);
    return std::move(std::get<linear_algebra::ParametricSolution>(*solution).particular);
}

// For an affine three-term recurrence, summing against z^j gives a
// first-order ODE for the ordinary generating function. If the constant
// term cancels, F/F(0) = (1-u*z)^(-a) (1-v*z)^(-b). Extract coefficients
// by the binomial expansion of Jacobi P, including negative parameters.
std::optional<Expression> jacobi_solution(const std::vector<Poly> &p, const Poly &initial,
                                          const Expression &first, Work &work) {
    if (p.size() != 3 || p[2].size() != 2 || p[0].size() != 2 || p[1].size() > 2 ||
        !first.number_properties() || !initial[0].number_properties() || !initial[1].number_properties() ||
        work.is_zero(initial[0])) return {};
    auto &context = work.context();
    const auto plus = [&](const Expression &a, const Expression &b) { return take(add(a, b, context)); };
    const auto minus = [&](const Expression &a, const Expression &b) { return take(subtract(a, b, context)); };
    const auto mul = [&](const Expression &a, const Expression &b) { return take(multiply(a, b, context)); };
    const auto div = [&](const Expression &a, const Expression &b) { return take(divide(a, b, context)); };
    const auto &scale = p[2].back();
    if (!take(numeric_equal(work.evaluated(p[2], first), plus(scale, scale), context))) return {};
    // j S_j = ((u+v)(j-1)+au+bv) S_{j-1} - uv(j-2+a+b) S_{j-2}.
    const auto linear = p[1].size() == 2 ? div(p[1][1], scale) : work.zero();
    const auto product = div(p[0][1], scale);
    const auto d = minus(linear, div(work.evaluated(p[1], first), scale));
    if (!take(numeric_equal(mul(initial[0], d), initial[1], context))) return {};
    const auto sum = div(work.evaluated(p[0], first), p[0][1]);
    const auto j = work.is_zero(first) ? work.variable() : minus(work.variable(), first);
    // Equal exponents give the Gegenbauer generating function. Scaling
    // the argument first avoids adjoining the two characteristic roots.
    if (!sum.number_properties()->signbit && !work.is_zero(sum) && !product.number_properties()->signbit &&
        work.is_zero(plus(plus(d, d), mul(linear, sum)))) {
        auto radius = work.normal(take(apply(Function::Sqrt, product, context)));
        if (radius.number_properties()) {
            auto alpha = div(minus(sum, work.one()), take(integer(2, context)));
            auto x = div(take(negate(linear, context)), plus(radius, radius));
            auto value = take(apply(Function::JacobiP, {j, alpha, alpha, x}, context));
            if (!work.is_zero(alpha)) {
                auto numerator = take(apply(Function::Rising, {sum, j}, context));
                auto denominator = take(apply(Function::Rising, {plus(alpha, work.one()), j}, context));
                value = mul(div(numerator, denominator), value);
            }
            if (!take(numeric_equal(radius, work.one(), context))) value = mul(take(power(radius, j, context)), value);
            return value;
        }
    }
    const auto roots = work.roots({product, linear, work.one()}, solve::RootDomain::Real);
    if (roots.size() != 2) return {};
    const auto &u = roots[0].value, &v = roots[1].value;
    if (!u.number_properties() || !v.number_properties()) return {};
    const auto gap = minus(v, u);
    if (work.is_zero(gap)) return {};
    const auto a = div(minus(mul(v, sum), d), gap);
    const auto b = minus(sum, a);
    auto polynomial = take(apply(Function::JacobiP, {j, minus(take(negate(a, context)), j),
        minus(take(negate(b, context)), j), div(linear, gap)}, context));
    if (!take(numeric_equal(gap, work.one(), context))) polynomial = mul(take(power(gap, j, context)), polynomial);
    return polynomial;
}

std::optional<Expression> term_limit(const RecurrenceTerm &term, Work &work) {
    const auto &a = term.ratio.numerator, &b = term.ratio.denominator;
    if (a.size() < b.size()) return work.zero();
    if (a.size() > b.size()) return {};
    auto &context = work.context();
    const auto z = take(divide(a.back(), b.back(), context));
    const auto magnitude = z.number_properties()->signbit ? take(negate(z, context)) : z;
    if (take(numeric_compare(magnitude, work.one(), context)) < 0) return work.zero();
    if (a.size() != 1 || !take(numeric_equal(z, work.one(), context))) return {};
    const auto &f = term.weight;
    if (f.numerator.size() < f.denominator.size()) return work.zero();
    if (f.numerator.size() > f.denominator.size()) return {};
    return take(divide(f.numerator.back(), f.denominator.back(), context));
}
} // namespace

std::optional<Expression> gosper_sum(const Expression &body, const IntegerRange &range, Context &context) {
    try {
        HypergeometricTerm term(range, context);
        hypergeometric_factors(body, 1, term);
        return term.sum();
    } catch (const Unsupported &) { return {}; }
}

analysis::RecurrenceSolution rational_recurrence(const std::vector<Expression> &coefficients,
    const Expression &forcing, const std::vector<Expression> &initial, const Expression &first,
    const Expression &index, Context &context) {
    RationalProjection projection(index, context);
    auto &work = projection.work();
    const auto start = take(add(first, take(numbers::from_unsigned(initial.size(), context)), context));
    const auto infinity = take(lmcas::infinity(InfinitySign::Positive, context));
    work.storage(work.sum(coefficients.size(), 1));
    std::vector<Fraction> terms;
    terms.reserve(coefficients.size() + 1);
    {
        detail::AssumptionScope binding(context, index, BindingDomain::Integer);
        for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it) {
            auto term = projection.input(*it);
            if (terms.empty() && term.numerator.empty()) continue;
            for (auto &entry : term.numerator) entry = take(negate(entry, context));
            terms.push_back(std::move(term));
        }
        terms.push_back({{work.one()}, {work.one()}});
    }
    if (!work.premises().empty()) throw Unsupported{};
    for (const auto &hole : projection.holes()) regular(hole, start, infinity, work);

    // Convert lag coefficients evaluated at n to forward shifts at k=n-r.
    auto p = clear_denominators(std::move(terms), work);
    const auto order = p.size() - 1;
    const auto offset = initial.size() - order;
    const auto base = take(add(first, take(numbers::from_unsigned(offset, context)), context));
    const auto shift = static_cast<std::int64_t>(order);
    for (auto &term : p) term = translate(term, shift, work);
    const bool constant = std::all_of(p.begin(), p.end(), [](const Poly &v) { return v.size() <= 1; });
    Poly residual(initial.begin() + offset, initial.end());
    std::vector<RecurrenceTerm> basis;
    auto value = work.zero();
    std::optional<Expression> limit = work.zero();
    const auto append = [&](RecurrenceTerm term, const Expression &scale) {
        if (work.is_zero(scale) || term.weight.numerator.empty()) return;
        auto tail = limit ? term_limit(term, work) : std::nullopt;
        bool terminates = false;
        auto part = formula(std::move(term), base, work, terminates);
        if (limit && !terminates) {
            if (tail) limit = take(add(*limit, take(multiply(scale, *tail, context)), context));
            else limit.reset();
        }
        value = take(add(value, take(multiply(scale, std::move(part), context)), context));
    };

    auto groups = forcing_terms(forcing, {index, start, infinity}, work);
    for (auto &term : groups) {
        const bool rational = &term == &groups.front();
        if (term.weight.numerator.empty() && (!rational || constant)) continue;
        // H(k) is the forcing kernel at k+r, not k. This never evaluates
        // factorials or rational forcing at the initial data.
        auto &ratio = term.ratio;
        ratio.numerator = translate(ratio.numerator, shift, work);
        ratio.denominator = translate(ratio.denominator, shift, work);
        Fraction rhs{work.convolution(p.back(), translate(term.weight.numerator, shift, work)),
                     translate(term.weight.denominator, shift, work)};
        std::vector<Poly> kernel;
        term.weight = abramov(twisted(p, ratio, std::move(rhs), work), base, work,
                              rational && !constant ? &kernel : nullptr);
        for (auto &c : kernel)
            basis.push_back({{std::move(c), work.copy(term.weight.denominator)}, {{work.one()}, {work.one()}}});
        if (term.weight.numerator.empty()) continue;
        auto particular = samples(term, base, order, work);
        for (std::size_t i = 0; i < order; ++i) residual[i] = take(subtract(residual[i], particular[i], context));
        append(std::move(term), work.one());
    }

    if (std::any_of(residual.begin(), residual.end(), [&](const Expression &v) { return !work.is_zero(v); })) {
        if (constant) {
            // The companion solver also covers algebraic and complex roots.
            auto lags = work.blank(order);
            for (std::size_t i = 0; i < order; ++i) {
                if (p[i].empty()) continue;
                auto coefficient = take(divide(p[i].front(), p.back().front(), context));
                lags[order - i - 1] = take(negate(coefficient, context));
            }
            const auto exponent = take(subtract(index, base, context));
            const std::vector<semantics::Condition> conditions{{exponent, semantics::Property::Natural, true}};
            detail::AssumptionScope tail(context, conditions);
            auto correction = analysis::series_detail::companion_recurrence(
                lags, work.zero(), residual, exponent, index, context);
            value = take(add(value, correction.value, context));
            if (limit && correction.limit) limit = take(add(*limit, *correction.limit, context));
            else limit.reset();
        } else if (order == 1 && basis.empty()) {
            // The first-order homogeneous multiplier is already explicit.
            // Hyper's nonvanishing-kernel restriction would lose finite tails.
            auto a = work.combined({}, p.front(), true);
            work.cancel_common(a, p.back(), field);
            append({{{work.one()}, {work.one()}}, {std::move(a), std::move(p.back())}}, residual.front());
        } else {
            auto weights = fit(basis, residual, base, work);
            if (!weights) {
                hyper(p, base, basis, work);
                weights = fit(basis, residual, base, work);
            }
            if (weights) {
                for (std::size_t i = 0; i < basis.size(); ++i)
                    append(std::move(basis[i]), take(weights->child(i)));
            } else {
                auto polynomial = jacobi_solution(p, residual, base, work);
                if (!polynomial) throw Unsupported{};
                auto correction = take(multiply(residual.front(), std::move(*polynomial), context));
                value = take(add(value, std::move(correction), context));
                limit.reset();
            }
        }
    }
    if (offset) {
        std::vector<PiecewiseBranch> prefix;
        prefix.reserve(offset);
        for (std::size_t i = 0; i < offset; ++i) {
            auto point = take(add(first, take(numbers::from_unsigned(i, context)), context));
            prefix.push_back({initial[i], take(relations::relation(RelationOp::Equal, index, point, context))});
        }
        value = take(piecewise(std::move(prefix), std::move(value), context));
    }
    if (!work.premises().empty()) throw Unsupported{};
    return {std::move(value), std::move(limit), {}};
}

} // namespace lmcas::calculus
