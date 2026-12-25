#pragma once

#include <lmcas/ideals.hpp>
#include <lmcas/numbers.hpp>

#include "core/expression_internal.hpp"
#include "core/profile.hpp"

#include <algorithm>
#include <cstdint>
#include <variant>

namespace lmcas::algebra::sparse_detail {

using detail::Execution;
using detail::Recursion;
using Kind = ExpressionKind;
struct Unsupported {};
// Keep the common case inline in the space used by the vector alternative.
// A monomial can outlive the work that created it (e.g. in a quotient basis).
class Monomial {
    using Exact = std::vector<Expression>;
    struct Small {
        std::uint16_t size;
        std::uint16_t powers[sizeof(Exact) / sizeof(std::uint16_t) - 1];
    };
    std::variant<Small, Exact> data_;
    friend class SparseWork;
public:
    Monomial() : data_(Small{}) {}
    std::size_t size() const {
        if (const auto *s = std::get_if<Small>(&data_)) return s->size;
        return std::get<Exact>(data_).size();
    }
    void swap_axes(std::size_t i, std::size_t j) {
        if (auto *s = std::get_if<Small>(&data_)) std::swap(s->powers[i], s->powers[j]);
        else {
            auto &v = std::get<Exact>(data_);
            std::swap(v[i], v[j]);
        }
    }
};
struct Term { Monomial powers; Expression coefficient; };
using Polynomial = std::vector<Term>;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
inline void take(Outcome<void> result) { if (!result) throw result.error(); }

class SparseWork {
public:
    SparseWork(const std::vector<Expression> &variables, MonomialOrder order, Context &context)
        : execution_(context), variables_(variables), order_(order),
          zero_(take(integer(0, context))), one_(take(integer(1, context))) {
        switch (order) {
        case MonomialOrder::Lex: case MonomialOrder::GradedLex: case MonomialOrder::GradedReverseLex: break;
        default: throw Failure{ErrorCode::InvalidArgument, "invalid monomial order"};
        }
        storage(variables.size());
        for (std::size_t i = 0; i < variables.size(); ++i) {
            take(detail::measure(variables[i], execution_));
            if (variables[i].kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "ideal variables must be symbols"};
            for (std::size_t j = 0; j < i; ++j) {
                step();
                if (take(detail::structural_equal(variables[i], variables[j], execution_)))
                    throw Failure{ErrorCode::InvalidArgument, "duplicate ideal variable"};
            }
        }
    }
    Context &context() { return execution_.context(); }
    void step(std::size_t count = 1) { take(execution_.step(count)); }
    void extent(std::size_t size) {
        take(execution_.terms(size));
        take(execution_.nodes(size));
    }
    void storage(std::size_t size) {
        extent(size);
        step(size);
    }
    std::size_t sum(std::size_t a, std::size_t b) {
        step();
        if (a > std::numeric_limits<std::size_t>::max() - b)
            throw Failure{ErrorCode::ResourceLimit, "ideal storage overflow"};
        return a + b;
    }
    std::size_t product(std::size_t a, std::size_t b) {
        step();
        if (b && a > std::numeric_limits<std::size_t>::max() / b)
            throw Failure{ErrorCode::ResourceLimit, "ideal storage overflow"};
        return a * b;
    }
    bool zero(const Expression &value) { step(); return detail::number(value)->is_zero(); }
    int compare(const Expression &a, const Expression &b) {
        const auto *x = detail::number(a), *y = detail::number(b);
        if (x == y) { step(); return 0; }
        const auto left = x->small_unsigned(), right = y->small_unsigned();
        if (left && right) {
            step();
            return *left < *right ? -1 : *left > *right ? 1 : 0;
        }
        return take(x->compare(*y, execution_));
    }
    Monomial identity() {
        storage(variables_.size());
        Monomial result;
        auto &s = std::get<Monomial::Small>(result.data_);
        if (variables_.size() <= std::size(s.powers)) s.size = static_cast<std::uint16_t>(variables_.size());
        else result.data_.emplace<Monomial::Exact>(variables_.size(), zero_);
        return result;
    }
    Expression power_at(const Monomial &m, std::size_t i) {
        if (const auto *s = std::get_if<Monomial::Small>(&m.data_)) {
            const auto n = s->powers[i];
            return n == 0 ? zero_ : n == 1 ? one_ : take(integer(n, context()));
        }
        return std::get<Monomial::Exact>(m.data_)[i];
    }
    void set_power(Monomial &m, std::size_t i, Expression value) {
        if (auto *s = std::get_if<Monomial::Small>(&m.data_)) {
            const auto n = detail::number(value)->small_unsigned();
            if (n && *n <= UINT16_MAX) {
                s->powers[i] = static_cast<std::uint16_t>(*n);
                return;
            }
            Monomial::Exact powers;
            powers.reserve(s->size);
            for (std::size_t j = 0; j < s->size; ++j)
                powers.push_back(i == j ? std::move(value) : power_at(m, j));
            m.data_ = std::move(powers);
        } else std::get<Monomial::Exact>(m.data_)[i] = std::move(value);
    }
    void increment(Monomial &m, std::size_t i) {
        auto *s = std::get_if<Monomial::Small>(&m.data_);
        if (s && s->powers[i] < UINT16_MAX && execution_.limits().max_integer_bits >= 16) {
            step(4);
            ++s->powers[i];
        } else set_power(m, i, take(add(power_at(m, i), one_, context())));
    }
    bool zero(const Monomial &m, std::size_t i) {
        if (const auto *s = std::get_if<Monomial::Small>(&m.data_)) { step(); return !s->powers[i]; }
        return zero(std::get<Monomial::Exact>(m.data_)[i]);
    }
    int compare(const Monomial &a, const Monomial &b, std::size_t i) {
        const auto *x = std::get_if<Monomial::Small>(&a.data_);
        const auto *y = std::get_if<Monomial::Small>(&b.data_);
        if (x && y) {
            step();
            return x->powers[i] < y->powers[i] ? -1 : x->powers[i] > y->powers[i] ? 1 : 0;
        }
        return compare(power_at(a, i), power_at(b, i));
    }
    Monomial copy(const Monomial &a) { storage(a.size()); return a; }
    Polynomial copy(const Polynomial &a) {
        storage(product(a.size(), sum(variables_.size(), 1)));
#ifdef LMCAS_KERNEL_PROFILE
        LMCAS_PROFILE_PEAK(PolynomialPeakTerms, a.size());
        for (const auto &term : a) LMCAS_PROFILE_COEFFICIENT(term.coefficient);
#endif
        return a;
    }
    Expression degree(const Monomial &a) {
        if (const auto *s = std::get_if<Monomial::Small>(&a.data_)) {
            std::uint64_t total = 0;
            std::size_t charge = s->size;
            for (std::size_t i = 0; i < s->size; ++i) {
                if (s->powers[i]) charge += 4;
                total += s->powers[i];
            }
            step(charge);
            return total == 0 ? zero_ : total == 1 ? one_ : take(numbers::from_unsigned(total, context()));
        }
        auto result = zero_;
        for (const auto &power : std::get<Monomial::Exact>(a.data_))
            if (!zero(power)) result = take(add(result, power, context()));
        return result;
    }
    int compare(const Monomial &a, const Monomial &b) {
        step();
        if (order_ == MonomialOrder::Lex) {
            for (std::size_t i = 0; i < a.size(); ++i)
                if (const auto c = compare(a, b, i)) return c;
            return 0;
        }
        // Common exponents cancel from the degree comparison. Record the lex
        // tie-break during the same pass, without constructing either full sum.
        struct Degree {
            std::uint64_t word = 0;
            std::optional<Expression> exact;
        };
        const auto bits = execution_.limits().max_integer_bits;
        const auto limit = bits < 64 ? (std::uint64_t{1} << bits) - 1 : std::numeric_limits<std::uint64_t>::max();
        const auto materialize = [&](const Degree &d) {
            if (d.exact) return *d.exact;
            return d.word ? take(numbers::from_unsigned(d.word, context())) : zero_;
        };
        const auto accumulate = [&](Degree &d, const Expression &power) {
            if (zero(power)) return;
            step();
            if (!d.exact) {
                const auto value = detail::number(power)->small_unsigned();
                if (value && *value <= limit - d.word) {
                    // Retain the charge for binary dispatch, addition, integer and leaf.
                    if (d.word) step(4);
                    d.word += *value;
                    return;
                }
                if (!d.word) {
                    d.exact = power;
                    return;
                }
            }
            d.exact = take(add(materialize(d), power, context()));
        };
        int tie = 0;
        Degree left, right;
        for (std::size_t i = 0; i < a.size(); ++i) {
            const auto word = [i](const Monomial &m) -> std::optional<std::uint64_t> {
                if (const auto *s = std::get_if<Monomial::Small>(&m.data_)) return s->powers[i];
                return detail::number(std::get<Monomial::Exact>(m.data_)[i])->small_unsigned();
            };
            const auto x = word(a), y = word(b);
            int c;
            if (x && y && !left.exact && !right.exact && *x <= limit - left.word && *y <= limit - right.word) {
                if (*x == *y) { step(); continue; }
                step(3 + (*x ? (left.word ? 5 : 1) : 0) + (*y ? (right.word ? 5 : 1) : 0));
                left.word += *x;
                right.word += *y;
                c = *x < *y ? -1 : 1;
            } else {
                c = compare(a, b, i);
                if (!c) continue;
                accumulate(left, power_at(a, i));
                accumulate(right, power_at(b, i));
            }
            if (order_ == MonomialOrder::GradedReverseLex) tie = -c;
            else if (!tie) tie = c;
        }
        if (!tie) return 0;
        if (left.exact || right.exact) {
            const auto c = compare(materialize(left), materialize(right));
            return c ? c : tie;
        }
        step();
        return left.word < right.word ? -1 : left.word > right.word ? 1 : tie;
    }
    bool divides(const Monomial &a, const Monomial &b) {
        for (std::size_t i = 0; i < a.size(); ++i)
            if (!zero(a, i) && compare(a, b, i) > 0) return false;
        return true;
    }
    Monomial lcm(const Monomial &a, const Monomial &b) {
        auto result = copy(a);
        auto *x = std::get_if<Monomial::Small>(&result.data_);
        const auto *y = std::get_if<Monomial::Small>(&b.data_);
        if (x && y) {
            step(2 * x->size);
            for (std::size_t i = 0; i < x->size; ++i) x->powers[i] = std::max(x->powers[i], y->powers[i]);
        } else {
            for (std::size_t i = 0; i < a.size(); ++i) {
                step();
                if (compare(a, b, i) < 0) set_power(result, i, power_at(b, i));
            }
        }
        return result;
    }
    Monomial difference(const Monomial &a, const Monomial &b) { return translate(a, b, true); }
    Monomial shifted(const Monomial &a, const Monomial &shift) { return translate(a, shift, false); }
private:
    Monomial translate(const Monomial &a, const Monomial &b, bool subtracting) {
        auto result = copy(a);
        auto *x = std::get_if<Monomial::Small>(&result.data_);
        const auto *y = std::get_if<Monomial::Small>(&b.data_);
        std::size_t i = 0;
        if (x && y) {
            const auto bits = execution_.limits().max_integer_bits;
            const auto limit = bits >= 16 ? UINT16_MAX : (1u << bits) - 1;
            // Charge the same zero tests and four arithmetic steps as the exact path.
            std::size_t charge = 0;
            for (; i < x->size; ++i) {
                const unsigned u = x->powers[i], v = y->powers[i];
                // Integration also takes signed degree differences. Promote
                // before storing a negative result or crossing the bit budget.
                const unsigned n = subtracting ? u - v : u + v;
                if (n > limit) break;
                charge += 1 + (v ? (subtracting ? 4 : u ? 5 : 1) : 0);
                x->powers[i] = static_cast<std::uint16_t>(n);
            }
            step(charge);
        }
        for (; i < a.size(); ++i) {
            if (zero(b, i)) continue;
            auto v = power_at(b, i);
            if (subtracting) v = take(subtract(power_at(a, i), v, context()));
            else if (!zero(a, i)) v = take(add(power_at(a, i), v, context()));
            set_power(result, i, std::move(v));
        }
        return result;
    }
public:
    void push_term(Polynomial &polynomial, Term &&term) {
        // Unlike middle insertion, appending moves just this term.
        extent(product(sum(polynomial.size(), 1), sum(variables_.size(), 1)));
        step();
        polynomial.push_back(std::move(term));
        LMCAS_PROFILE_PEAK(PolynomialPeakTerms, polynomial.size());
    }
    // A common shift preserves order. Merge the two remaining ranges, reusing
    // the previous buffer on the next reduction.
    void add_multiple(Polynomial &value, std::size_t begin, const Polynomial &source, std::size_t first,
                      const Monomial &shift, const Expression &scale, Polynomial &scratch) {
        scratch.clear();
        for (std::size_t i = first; i < source.size(); ++i) {
            auto powers = shifted(source[i].powers, shift);
            auto coefficient = take(multiply(scale, source[i].coefficient, context()));
            LMCAS_PROFILE_COEFFICIENT(coefficient);
            while (begin < value.size()) {
                const auto c = compare(value[begin].powers, powers);
                if (c < 0) break;
                if (!c) {
                    coefficient = take(add(value[begin++].coefficient, coefficient, context()));
                    LMCAS_PROFILE_COEFFICIENT(coefficient);
                    break;
                }
                push_term(scratch, std::move(value[begin++]));
            }
            if (!zero(coefficient)) push_term(scratch, {std::move(powers), std::move(coefficient)});
        }
        while (begin < value.size()) push_term(scratch, std::move(value[begin++]));
        value.swap(scratch);
    }
    void insert(Polynomial &polynomial, Monomial powers, Expression coefficient) {
        step();
        if (zero(coefficient)) return;
        LMCAS_PROFILE_COEFFICIENT(coefficient);
        const auto it = std::lower_bound(polynomial.begin(), polynomial.end(), powers,
            [&](const Term &term, const Monomial &value) { return compare(term.powers, value) > 0; });
        if (it != polynomial.end() && compare(powers, it->powers) == 0) {
            it->coefficient = take(add(it->coefficient, coefficient, context()));
            LMCAS_PROFILE_COEFFICIENT(it->coefficient);
            if (zero(it->coefficient)) {
                step(static_cast<std::size_t>(polynomial.end() - it));
                polynomial.erase(it);
            }
            return;
        }
        storage(product(sum(polynomial.size(), 1), sum(variables_.size(), 1)));
        polynomial.insert(it, Term{std::move(powers), std::move(coefficient)});
        LMCAS_PROFILE_PEAK(PolynomialPeakTerms, polynomial.size());
    }
    Polynomial constant(Expression coefficient) {
        Polynomial result;
        insert(result, identity(), std::move(coefficient));
        return result;
    }
    // Both operands use this variable order. Over Q the unit is fixed by the leading term.
    Polynomial monic_gcd(Polynomial a, Polynomial b);
    Polynomial partial(const Polynomial &value, std::size_t index) {
        Polynomial result;
        for (const auto &term : value) {
            step();
            const auto k = power_at(term.powers, index);
            if (zero(k)) continue;
            auto powers = copy(term.powers);
            set_power(powers, index, take(subtract(k, one_, context())));
            auto coefficient = take(multiply(term.coefficient, k, context()));
            LMCAS_PROFILE_COEFFICIENT(coefficient);
            // Lowering the same power preserves order and distinctness.
            push_term(result, {std::move(powers), std::move(coefficient)});
        }
        return result;
    }
    Polynomial multiply_polynomials(const Polynomial &a, const Polynomial &b) {
        Polynomial result, scratch;
        const auto &rows = a.size() < b.size() ? a : b;
        const auto &columns = a.size() < b.size() ? b : a;
        for (const auto &term : rows)
            add_multiple(result, 0, columns, 0, term.powers, term.coefficient, scratch);
        return result;
    }
    void exact_tree(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.precision() || value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult)
            throw Unsupported{};
        if (const auto properties = value.number_properties(); properties && !properties->finite) throw Unsupported{};
        for (std::size_t i = 0; i < value.child_count(); ++i) exact_tree(take(value.child(i)));
    }
    Polynomial input(const Expression &value) {
        take(detail::measure(value, execution_));
        exact_tree(value);
        return recognize(value);
    }
    Polynomial recognize(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.number_properties()) return constant(value);
        if (value.kind() == Kind::Symbol) {
            for (std::size_t i = 0; i < variables_.size(); ++i) {
                step();
                if (take(detail::structural_equal(value, variables_[i], execution_))) {
                    auto powers = identity(); set_power(powers, i, one_);
                    Polynomial result; insert(result, std::move(powers), one_); return result;
                }
            }
            throw Unsupported{};
        }
        switch (value.kind()) {
        case Kind::NaryAdd: case Kind::NaryMultiply: {
            const bool product = value.kind() == Kind::NaryMultiply;
            if (!value.child_count()) return product ? constant(one_) : Polynomial{};
            auto result = recognize(take(value.child(0)));
            for (std::size_t i = 1; i < value.child_count(); ++i) {
                step();
                auto child = recognize(take(value.child(i)));
                if (product) result = multiply_polynomials(result, child);
                else for (auto &term : child) {
                    step();
                    insert(result, std::move(term.powers), std::move(term.coefficient));
                }
            }
            return result;
        }
        case Kind::Add: case Kind::Subtract: {
            auto left = recognize(take(value.child(0)));
            auto right = recognize(take(value.child(1)));
            for (auto &term : right) {
                step();
                insert(left, std::move(term.powers), value.kind() == Kind::Add ? term.coefficient :
                    take(negate(term.coefficient, context())));
            }
            return left;
        }
        case Kind::Negate: {
            auto result = recognize(take(value.child(0)));
            for (auto &term : result) { step(); term.coefficient = take(negate(term.coefficient, context())); }
            return result;
        }
        case Kind::Multiply: {
            auto left = recognize(take(value.child(0))), right = recognize(take(value.child(1)));
            return multiply_polynomials(left, right);
        }
        case Kind::Divide: {
            auto left = recognize(take(value.child(0))), right = recognize(take(value.child(1)));
            if (right.size() != 1 || !zero(degree(right.front().powers))) throw Unsupported{};
            for (auto &term : left) {
                step(); term.coefficient = take(divide(term.coefficient, right.front().coefficient, context()));
                LMCAS_PROFILE_COEFFICIENT(term.coefficient);
            }
            return left;
        }
        case Kind::Power: {
            auto exponent = take(value.child(1));
            const auto properties = exponent.number_properties();
            if (!properties || !properties->integer || properties->signbit) throw Unsupported{};
            auto base = recognize(take(value.child(0)));
            if (zero(exponent)) {
                if (take(semantics::query(take(value.child(0)), semantics::Property::Nonzero, context())).verdict() !=
                    semantics::Verdict::Proven) throw Unsupported{};
                return constant(one_);
            }
            if (base.empty()) return {};
            if (base.size() == 1) {
                auto &powers = base.front().powers;
                for (std::size_t i = 0; i < powers.size(); ++i) {
                    step();
                    if (!zero(powers, i)) set_power(powers, i, take(multiply(power_at(powers, i), exponent, context())));
                }
                if (compare(base.front().coefficient, one_) != 0)
                    base.front().coefficient = take(power(base.front().coefficient, exponent, context()));
                LMCAS_PROFILE_COEFFICIENT(base.front().coefficient);
                return base;
            }
            auto result = constant(one_);
            const auto two = take(integer(2, context()));
            while (!zero(exponent)) {
                step();
                auto division = take(numbers::divmod(exponent, two, context()));
                if (!zero(division.remainder)) result = multiply_polynomials(result, base);
                exponent = std::move(division.quotient);
                if (!zero(exponent)) base = multiply_polynomials(base, base);
            }
            return result;
        }
        default: throw Unsupported{};
        }
    }
    Monomial monomial(const Expression &value) {
        auto polynomial = input(value);
        if (polynomial.size() != 1 || compare(polynomial.front().coefficient, one_) != 0) throw Unsupported{};
        return std::move(polynomial.front().powers);
    }
    Expression binary(Kind kind, const Expression &a, const Expression &b) {
        if (!(a.shape() == Shape{}) || !(b.shape() == Shape{}) ||
            detail::ExpressionAccess::get(a)->has_quantity ||
            detail::ExpressionAccess::get(b)->has_quantity ||
            (take(detail::numeric_parts(a, execution_)).real &&
             take(detail::numeric_parts(b, execution_)).real))
            return take(detail::binary(kind, a, b, execution_));
        // Exact monomials retain the scalar ring domain during reconstruction.
        return take(detail::make_compound(kind, {a, b}, 0, 0, 0, execution_));
    }
    Expression expression(const Monomial &powers, std::size_t first_variable = 0) {
        std::optional<Expression> result;
        for (std::size_t i = first_variable; i < powers.size(); ++i) {
            step();
            if (zero(powers, i)) continue;
            const auto exponent = power_at(powers, i);
            auto factor = compare(exponent, one_) == 0 ? variables_[i] : binary(Kind::Power, variables_[i], exponent);
            if (result) result = binary(Kind::Multiply, *result, factor);
            else result = std::move(factor);
        }
        return result ? std::move(*result) : one_;
    }
    Expression expression(const Polynomial &polynomial, std::size_t begin, std::size_t end,
                          std::size_t first_variable = 0) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (begin == end) return zero_;
        if (end - begin == 1) {
            const auto &term = polynomial[begin];
            auto monomial = expression(term.powers, first_variable);
            if (compare(term.coefficient, one_) == 0) return monomial;
            if (monomial.number_properties()) return term.coefficient;
            return binary(Kind::Multiply, term.coefficient, monomial);
        }
        const auto middle = begin + (end - begin) / 2;
        auto left = expression(polynomial, begin, middle, first_variable);
        auto right = expression(polynomial, middle, end, first_variable);
        return binary(Kind::Add, left, right);
    }
    Expression expression(const Polynomial &polynomial) {
        return expression(polynomial, 0, polynomial.size());
    }
    void output(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        output_nodes_ = sum(output_nodes_, 1);
        take(execution_.nodes(output_nodes_));
        for (std::size_t i = 0; i < value.child_count(); ++i) output(take(value.child(i)));
    }
    std::uint64_t support(const Monomial &powers) {
        std::uint64_t mask = 0;
        // Collisions only admit extra divisibility checks.
        for (std::size_t i = 0; i < powers.size(); ++i)
            if (!zero(powers, i)) mask |= std::uint64_t{1} << (i % 64);
        return mask;
    }
    struct Reducer {
        Expression excess;
        std::uint64_t support;
    };
    struct Sugar {
        Expression degree;
        const std::vector<Reducer> &reducers;
    };
    Expression total_degree(const Polynomial &polynomial) {
        auto result = degree(polynomial.front().powers);
        if (order_ == MonomialOrder::Lex) {
            for (std::size_t i = 1; i < polynomial.size(); ++i) {
                auto d = degree(polynomial[i].powers);
                if (compare(d, result) > 0) result = std::move(d);
            }
        }
        return result;
    }
    Polynomial s_pair(const Polynomial &a, const Polynomial &b, const Monomial &common) {
        // Both divisors are monic; their leading terms cancel.
        Polynomial result, scratch;
        if (a.size() > 1) {
            auto shift = difference(common, a.front().powers);
            for (std::size_t i = 1; i < a.size(); ++i)
                push_term(result, {shifted(a[i].powers, shift), a[i].coefficient});
        }
        if (b.size() > 1)
            add_multiple(result, 0, b, 1, difference(common, b.front().powers), take(negate(one_, context())), scratch);
        return result;
    }
    Polynomial remainder(Polynomial dividend, const std::vector<Polynomial> &basis,
                         std::size_t skip = std::numeric_limits<std::size_t>::max(), Sugar *sugar = nullptr) {
        if (basis.empty()) return dividend;
        Polynomial result, scratch;
        std::size_t begin = 0;
        while (begin < dividend.size()) {
            step();
            auto &lead = dividend[begin++];
            const auto mask = sugar ? support(lead.powers) : 0;
            std::size_t i = 0;
            for (; i < basis.size(); ++i) {
                step();
                if (sugar && (sugar->reducers[i].support & ~mask)) continue;
                if (i != skip && !basis[i].empty() && divides(basis[i].front().powers, lead.powers)) break;
            }
            if (i == basis.size()) {
                push_term(result, std::move(lead));
                continue;
            }
            if (sugar && !zero(sugar->reducers[i].excess)) {
                auto lifted = take(add(degree(lead.powers), sugar->reducers[i].excess, context()));
                if (compare(lifted, sugar->degree) > 0) sugar->degree = std::move(lifted);
            }
            const auto &divisor = basis[i];
            if (divisor.size() == 1) continue;
            auto shift = difference(lead.powers, divisor.front().powers);
            const auto &lc = divisor.front().coefficient;
            auto scale = take(negate(detail::number(lc)->is_exact_one() ? lead.coefficient :
                take(divide(lead.coefficient, lc, context())), context()));
            add_multiple(dividend, begin, divisor, 1, shift, scale, scratch);
            begin = 0;
        }
        return result;
    }
    std::optional<std::size_t> variable_index(const Expression &variable) {
        take(detail::measure(variable, execution_));
        if (variable.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "polynomial variable must be a symbol"};
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            step();
            if (take(detail::structural_equal(variable, variables_[i], execution_))) return i;
        }
        return std::nullopt;
    }
    Polynomial quotient(Polynomial dividend, const Polynomial &divisor) {
        if (divisor.empty()) throw Failure{ErrorCode::Domain, "exact division by zero polynomial"};
        Polynomial result, scratch;
        std::size_t begin = 0;
        while (begin < dividend.size()) {
            step();
            const auto &lead = dividend[begin++];
            if (!divides(divisor.front().powers, lead.powers))
                throw Failure{ErrorCode::Domain, "polynomial division is not exact"};
            auto shift = difference(lead.powers, divisor.front().powers);
            auto coefficient = take(divide(lead.coefficient, divisor.front().coefficient, context()));
            if (divisor.size() > 1) {
                auto scale = take(negate(coefficient, context()));
                add_multiple(dividend, begin, divisor, 1, shift, scale, scratch);
                begin = 0;
            }
            LMCAS_PROFILE_COEFFICIENT(coefficient);
            push_term(result, {std::move(shift), std::move(coefficient)});
        }
        return result;
    }
    Expression content(const Polynomial &polynomial) {
        auto numerator = zero_, denominator = one_;
        for (const auto &term : polynomial) {
            step();
            auto parts = take(numbers::rational_parts(term.coefficient, context()));
            numerator = take(numbers::gcd(numerator, parts.numerator, context()));
            denominator = take(numbers::lcm(denominator, parts.denominator, context()));
        }
        return take(divide(numerator, denominator, context()));
    }
    Polynomial primitive(Polynomial polynomial) {
        if (polynomial.empty()) return polynomial;
        auto divisor = content(polynomial);
        if (polynomial.front().coefficient.number_properties()->signbit)
            divisor = take(negate(divisor, context()));
        for (auto &term : polynomial) {
            step(); term.coefficient = take(divide(term.coefficient, divisor, context()));
            LMCAS_PROFILE_COEFFICIENT(term.coefficient);
        }
        return polynomial;
    }
    void monic(Polynomial &polynomial) {
        if (polynomial.empty()) return;
        auto leading = polynomial.front().coefficient;
        for (auto &term : polynomial) {
            step(); term.coefficient = take(divide(term.coefficient, leading, context()));
            LMCAS_PROFILE_COEFFICIENT(term.coefficient);
        }
    }
protected:
    Execution execution_;
    const std::vector<Expression> &variables_;
    MonomialOrder order_;
    Expression zero_, one_;
    std::size_t output_nodes_ = 0;
};
template<class T, class F> Outcome<T> checked(F &&call) {
    return detail::guarded([&]() -> Outcome<T> {
        try { return call(); }
        catch (const Failure &failure) { return failure; }
    });
}
template<class T, class F> Outcome<std::optional<T>> recognized(F &&call) {
    return checked<std::optional<T>>([&]() -> std::optional<T> {
        try { return call(); }
        catch (const Unsupported &) { return std::nullopt; }
    });
}

} // namespace lmcas::algebra::sparse_detail
