#include <lmcas/multivariate.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/solve.hpp>

#include "expression_internal.hpp"
#include "semantics/internal.hpp"
#include "semantics/real_order.hpp"
#include "semantics/scope.hpp"

namespace lmcas::numbers {
namespace {
using detail::Execution;
using detail::Number;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

void require(Outcome<void> result) {
    if (!result) throw result.error();
}

template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    return detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Failure &failure) { return failure; }
    });
}

const Number &input(const Expression &value, Execution &execution) {
    require(execution.step());
    const auto parts = take(detail::numeric_parts(value, execution));
    if (!parts.real) {
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::Domain, "integer input must be scalar"};
        throw Failure{ErrorCode::InvalidArgument, "integer input must be a closed numeric value"};
    }
    if ((parts.imaginary && !parts.imaginary->is_zero()) ||
        !parts.real->is_finite() || !parts.real->is_integer())
        throw Failure{ErrorCode::Domain, "input must be a finite real integer"};
    return *parts.real;
}

bool concrete(const Expression &value, Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    require(execution.step());
    if (value.shape() && value.shape()->kind != ShapeKind::Scalar) return false;
    switch (value.kind()) {
    case ExpressionKind::Number: case ExpressionKind::AlgebraicRoot: return true;
    case ExpressionKind::Call:
        if (!value.function()) return false;
        break;
    case ExpressionKind::Complex: case ExpressionKind::Add: case ExpressionKind::Subtract:
    case ExpressionKind::Multiply: case ExpressionKind::Divide: case ExpressionKind::Power:
    case ExpressionKind::Negate: case ExpressionKind::Approximate: case ExpressionKind::RoundResult:
        break;
    default: return false;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!concrete(take(value.child(i)), execution)) return false;
    return true;
}

Expression resolve(Expression value, Execution &execution) {
    if (take(detail::numeric_parts(value, execution)).real) return value;
    auto simplified = take(semantics::simplify(value, execution.context()));
    if (simplified.conditions().empty()) value = simplified.expression();
    if (!take(detail::numeric_parts(value, execution)).real) {
        auto certified = take(detail::certify_real_value(value, execution));
        if (certified) value = std::move(*certified);
    }
    if (const auto *root = detail::algebraic(value); root && root->properties().integer)
        value = take(root->cartesian(execution))[0];
    return value;
}

const Number *machine_integer(Expression &value, Execution &execution) {
    require(execution.step());
    require(detail::measure(value, execution));
    if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
        throw Failure{ErrorCode::Domain, "integer input must be scalar"};
    value = resolve(std::move(value), execution);
    const auto parts = take(detail::numeric_parts(value, execution));
    if (!parts.real) {
        const auto proof = take(semantics::query(value, semantics::Property::Integer, execution.context()));
        if (proof.verdict() == semantics::Verdict::Disproven && proof.conditions().empty())
            throw Failure{ErrorCode::Domain, "input must be a finite real integer"};
        return nullptr;
    }
    const auto &number = *parts.real;
    if ((parts.imaginary && !parts.imaginary->is_zero()) || !number.is_finite() || !number.is_integer())
        throw Failure{ErrorCode::Domain, "input must be a finite real integer"};
    require(execution.integer_bits(take(number.bit_length(execution))));
    return &number;
}

void nonnegative(const Number &value) {
    if (value.is_negative() && !value.is_zero())
        throw Failure{ErrorCode::Domain, "combinatorial arguments must be nonnegative"};
}

// Split a falling factorial into products of comparable bit lengths. Only
// the number of factors is machine-sized; the top can be arbitrarily large.
Number falling_product(const Number &top, std::size_t offset, std::size_t count, Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    if (count <= 8) {
        auto factor = [&](std::size_t i) {
            return take(Number::subtract(top, take(Number::unsigned_integer(i, execution)), execution));
        };
        auto product = factor(offset);
        for (std::size_t i = 1; i < count; ++i)
            product = take(Number::multiply(product, factor(offset + i), execution));
        return product;
    }
    const auto half = count / 2;
    auto left = falling_product(top, offset, half, execution);
    auto right = falling_product(top, offset + half, count - half, execution);
    return take(Number::multiply(left, right, execution));
}

Number arrangements(const Number &total, const Number &selected, bool combinations, Execution &execution) {
    nonnegative(total);
    nonnegative(selected);
    const auto order = take(selected.compare(total, execution));
    if (order > 0) return take(Number::integer(0, execution));
    if (selected.is_zero() || (combinations && order == 0)) return take(Number::integer(1, execution));
    std::optional<Number> exact_total;
    const Number *n = &total;
    if (total.is_approximate()) {
        exact_total = take(total.exact_integer(execution));
        n = &*exact_total;
    }
    std::optional<Number> reduced;
    const Number *k = &selected;
    if (combinations) {
        reduced = take(selected.exact_integer(execution));
        auto complement = take(Number::subtract(*n, *reduced, execution));
        if (take(complement.compare(*reduced, execution)) < 0) reduced = std::move(complement);
        k = &*reduced;
    } else if (const auto bits = take(k->bit_length(execution)); bits >= 7) {
        if (bits > std::numeric_limits<std::size_t>::digits)
            throw Failure{ErrorCode::ResourceLimit, "combinatorial iteration budget exhausted"};
        const auto count = static_cast<std::size_t>(take(k->to_u64(execution)));
        require(execution.terms(count));
        return falling_product(*n, 0, count, execution);
    }
    auto one = take(Number::integer(1, execution));
    auto result = take(Number::integer(1, execution));
    auto index = take(Number::integer(0, execution));
    std::size_t iterations = 0;
    while (take(index.compare(*k, execution)) < 0) {
        require(execution.step());
        if (iterations == std::numeric_limits<std::size_t>::max())
            throw Failure{ErrorCode::ResourceLimit, "combinatorial iteration budget exhausted"};
        require(execution.terms(++iterations));
        auto factor = take(Number::subtract(*n, index, execution));
        index = take(Number::add(index, one, execution));
        if (combinations) {
            // Cancel the denominator before multiplying, so a fitting binomial
            // does not require a larger, subsequently cancelled intermediate.
            auto divisor = take(Number::integer_gcd(factor, index, execution));
            auto reduced_factor = take(Number::integer_divmod(factor, divisor, execution));
            auto reduced_index = take(Number::integer_divmod(index, divisor, execution));
            auto reduced_result = take(Number::integer_divmod(result, reduced_index[0], execution));
            if (!reduced_result[1].is_zero())
                throw Failure{ErrorCode::InternalInvariant, "nonintegral binomial recurrence"};
            result = take(Number::multiply(reduced_result[0], reduced_factor[0], execution));
        } else {
            result = take(Number::multiply(result, factor, execution));
        }
    }
    return result;
}

const Number &exact_input(const Expression &value, Execution &execution) {
    const auto &n = input(value, execution);
    if (value.kind() != ExpressionKind::Number || n.is_approximate())
        throw Failure{ErrorCode::InvalidArgument, "expected an exact integer"};
    require(n.check_exact(execution));
    return n;
}

std::optional<Expression> count_event(const Expression &event, const Expression *given,
    const std::vector<IntegerRange> &ranges, const std::vector<Expression> &groups, Execution &execution) {
    auto &context = execution.context();
    require(execution.step());
    if (!groups.empty() && groups.size() != ranges.size())
        throw Failure{ErrorCode::InvalidArgument, "group sizes must match integer ranges"};
    require(execution.terms(ranges.size()));
    std::vector<Rule> point;
    point.reserve(ranges.size());
    bool empty = false;
    for (std::size_t i = 0; i < ranges.size(); ++i) {
        const auto &axis = ranges[i];
        if (!axis.variable || axis.variable.kind() != ExpressionKind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "integer range requires a symbol"};
        for (const auto &entry : point)
            if (same_structure(entry.left(), axis.variable))
                throw Failure{ErrorCode::InvalidArgument, "duplicate integer range variable"};
        const auto &lower = exact_input(axis.lower, execution);
        exact_input(axis.upper, execution);
        if (!groups.empty()) {
            nonnegative(exact_input(groups[i], execution));
            nonnegative(lower);
            if (take(numeric_compare(axis.upper, groups[i], context)) > 0)
                throw Failure{ErrorCode::Domain, "selection range exceeds group size"};
        }
        if (take(numeric_compare(axis.lower, axis.upper, context)) > 0) empty = true;
        point.push_back(take(rule(axis.variable, axis.lower, context)));
    }
    auto truth = [&](const Expression &predicate) {
        auto instance = take(substitute(predicate, point, context));
        return take(semantics::resolve(take(relations::truth(std::move(instance), context)), context));
    };
    const auto one = take(integer(1, context));
    auto hits = take(integer(0, context)), mass = hits;
    std::size_t visited = 0;
    while (!empty) {
        require(execution.step());
        if (visited == Budget::unlimited)
            throw Failure{ErrorCode::ResourceLimit, "integer box exceeds iteration limit"};
        require(execution.terms(++visited));
        const auto include = given ? truth(*given) : semantics::Verdict::Proven;
        if (include == semantics::Verdict::Undetermined) return std::nullopt;
        if (include == semantics::Verdict::Proven) {
            if (given) mass = take(add(mass, one, context));
            const auto selected = truth(event);
            if (selected == semantics::Verdict::Undetermined) return std::nullopt;
            if (selected == semantics::Verdict::Proven) {
                auto weight = one;
                for (std::size_t i = 0; i < groups.size(); ++i) {
                    auto choices = take(combinations(groups[i], point[i].right(), context));
                    weight = take(multiply(weight, choices, context));
                }
                hits = take(add(hits, weight, context));
            }
        }
        std::size_t i = point.size();
        while (i && take(numeric_equal(point[i - 1].right(), ranges[i - 1].upper, context))) {
            --i;
            point[i] = take(rule(ranges[i].variable, ranges[i].lower, context));
        }
        if (!i) break;
        --i;
        auto next = take(add(point[i].right(), one, context));
        point[i] = take(rule(ranges[i].variable, std::move(next), context));
    }
    if (!given) return hits;
    if (mass.number_properties()->zero)
        throw Failure{ErrorCode::Domain, "conditioning event has zero probability"};
    return take(divide(hits, mass, context));
}
} // namespace

Outcome<Expression> from_unsigned(std::uint64_t value, Context &context) {
    Execution execution(context);
    return detail::make_number(Number::unsigned_integer(value, execution), execution);
}

Outcome<bool> is_concrete_scalar(Expression value, Context &context) {
    return guarded([&]() -> Outcome<bool> {
        Execution execution(context);
        require(detail::measure(value, execution));
        if (!concrete(value, execution)) return false;
        const auto finite = take(semantics::query(value, semantics::Property::Finite, context));
        if (finite.verdict() == semantics::Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "scalar must be finite"};
        return finite.verdict() == semantics::Verdict::Proven && finite.conditions().empty();
    });
}

Outcome<std::optional<std::int64_t>> to_int64(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<std::int64_t>> {
        Execution execution(context);
        const auto *number = machine_integer(value, execution);
        if (!number) return std::optional<std::int64_t>{};
        return std::optional<std::int64_t>{take(number->to_i64(execution))};
    });
}

Outcome<std::optional<std::uint64_t>> to_uint64(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<std::uint64_t>> {
        Execution execution(context);
        const auto *number = machine_integer(value, execution);
        if (!number) return std::optional<std::uint64_t>{};
        return std::optional<std::uint64_t>{take(number->to_u64(execution))};
    });
}

Outcome<RationalParts> rational_parts(Expression value, Context &context) {
    return guarded([&]() -> Outcome<RationalParts> {
        Execution execution(context);
        require(detail::measure(value, execution));
        value = resolve(std::move(value), execution);
        if (const auto *root = detail::algebraic(value); root && take(root->is_rational(execution)))
            value = take(root->cartesian(execution))[0];
        const auto parts = take(detail::numeric_parts(value, execution));
        if (!parts.real)
            throw Failure{ErrorCode::InvalidArgument, "ratio input must be a closed numeric value"};
        if (!parts.real->is_finite() || (parts.imaginary && !parts.imaginary->is_zero()))
            throw Failure{ErrorCode::Domain, "ratio input must be finite and real"};
        require(execution.nodes(2));
        if (value.kind() == ExpressionKind::Number && value.precision() == 0 && parts.real->is_integer()) {
            require(execution.integer_bits(take(parts.real->bit_length(execution))));
            return RationalParts{std::move(value), take(integer(1, context))};
        }
        auto ratio = take(parts.real->rational_parts(execution));
        auto numerator = take(detail::make_number(std::move(ratio[0]), execution));
        auto denominator = take(detail::make_number(std::move(ratio[1]), execution));
        return RationalParts{std::move(numerator), std::move(denominator)};
    });
}

Outcome<IntegerDivision> divmod(Expression dividend, Expression divisor, Context &context) {
    return guarded([&]() -> Outcome<IntegerDivision> {
        Execution execution(context);
        const auto &a = input(dividend, execution);
        const auto &b = input(divisor, execution);
        auto result = take(Number::integer_divmod(a, b, execution));
        auto quotient = take(detail::make_number(std::move(result[0]), execution));
        auto remainder = take(detail::make_number(std::move(result[1]), execution));
        return IntegerDivision{std::move(quotient), std::move(remainder)};
    });
}

Outcome<Expression> integer_sqrt(Expression value, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::make_number(input(value, execution).integer_sqrt(execution), execution);
    });
}

Outcome<Expression> gcd(Expression left, Expression right, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &a = input(left, execution);
        const auto &b = input(right, execution);
        return detail::make_number(Number::integer_gcd(a, b, execution), execution);
    });
}

Outcome<Expression> lcm(Expression left, Expression right, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &a = input(left, execution);
        const auto &b = input(right, execution);
        return detail::make_number(Number::integer_lcm(a, b, execution), execution);
    });
}

Outcome<Expression> power_mod(Expression base, Expression exponent, Expression modulus, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &b = input(base, execution);
        const auto &e = input(exponent, execution);
        const auto &m = input(modulus, execution);
        return detail::make_number(Number::integer_power_mod(b, e, m, execution), execution);
    });
}

Outcome<Expression> shift_left(Expression value, Expression count, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(value, execution);
        const auto &shift = input(count, execution);
        return detail::make_number(n.integer_shift(shift, true, execution), execution);
    });
}

Outcome<Expression> shift_right(Expression value, Expression count, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(value, execution);
        const auto &shift = input(count, execution);
        return detail::make_number(n.integer_shift(shift, false, execution), execution);
    });
}

Outcome<std::size_t> bit_length(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::size_t> {
        Execution execution(context);
        return input(value, execution).bit_length(execution);
    });
}

Outcome<std::size_t> trailing_zeros(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::size_t> {
        Execution execution(context);
        return input(value, execution).trailing_zeros(execution);
    });
}

Outcome<bool> is_perfect_square(Expression value, Context &context) {
    return guarded([&]() -> Outcome<bool> {
        Execution execution(context);
        const auto &n = input(value, execution);
        if (n.is_negative() && !n.is_zero()) return false;
        bool exact;
        take(n.integer_sqrt(execution, &exact));
        return exact;
    });
}

Outcome<semantics::Proof> is_prime(Expression value, Context &context) {
    return guarded([&]() -> Outcome<semantics::Proof> {
        Execution execution(context);
        const auto result = take(input(value, execution).integer_prime(execution));
        return semantics::detail::SemanticAccess::proof(!result ? semantics::Verdict::Undetermined :
            *result ? semantics::Verdict::Proven : semantics::Verdict::Disproven);
    });
}

Outcome<Expression> factorial(Expression value, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(value, execution);
        return detail::make_number(arrangements(n, n, false, execution), execution);
    });
}

Outcome<Expression> permutations(Expression total, Expression selected, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(total, execution);
        const auto &k = input(selected, execution);
        return detail::make_number(arrangements(n, k, false, execution), execution);
    });
}

Outcome<Expression> combinations(Expression total, Expression selected, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(total, execution);
        const auto &k = input(selected, execution);
        return detail::make_number(arrangements(n, k, true, execution), execution);
    });
}

Outcome<Expression> multinomial(Expression total, const std::vector<Expression> &groups, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(total, execution);
        nonnegative(n);
        require(execution.terms(groups.size()));
        // Historical multinomial accepts the empty product independently of n.
        if (groups.empty()) return detail::make_number(Number::integer(1, execution), execution);
        const Number *first = nullptr;
        std::optional<Number> sum;
        for (const auto &group : groups) {
            const auto &g = input(group, execution);
            nonnegative(g);
            if (g.is_zero()) continue;
            if (!first) { first = &g; continue; }
            if (!sum) sum = take(first->exact_integer(execution));
            auto exact = take(g.exact_integer(execution));
            *sum = take(Number::add(*sum, exact, execution));
        }
        if (!sum) {
            if (first ? take(first->compare(n, execution)) != 0 : !n.is_zero())
                throw Failure{ErrorCode::Domain, "multinomial groups must sum to the total"};
            return detail::make_number(Number::integer(1, execution), execution);
        }
        if (take(sum->compare(n, execution)) != 0)
            throw Failure{ErrorCode::Domain, "multinomial groups must sum to the total"};
        auto remaining = std::move(*sum);
        auto result = take(Number::integer(1, execution));
        for (const auto &group : groups) {
            const auto &g = input(group, execution);
            if (g.is_zero()) continue;
            if (take(g.compare(remaining, execution)) == 0) break;
            auto factor = arrangements(remaining, g, true, execution);
            result = take(Number::multiply(result, factor, execution));
            auto exact = take(g.exact_integer(execution));
            remaining = take(Number::subtract(remaining, exact, execution));
        }
        return detail::make_number(std::move(result), execution);
    });
}

Outcome<DivisorInfo> small_divisors(std::uint64_t value, Context &context) {
    return guarded([&]() -> Outcome<DivisorInfo> {
        Execution execution(context);
        require(execution.step());
        if (!value) return Failure{ErrorCode::Domain, "positive integer required"};
        DivisorInfo result{{}, 1};
        auto append = [&](std::uint64_t prime, unsigned exponent) {
            require(execution.terms(result.powers.size() + 1));
            result.powers.push_back({prime, exponent});
            result.count *= exponent + 1;
        };
        for (std::uint64_t d = 2; d <= value / d; d += d == 2 ? 1 : 2) {
            require(execution.step());
            unsigned exponent = 0;
            while (value % d == 0) {
                value /= d;
                ++exponent;
            }
            if (exponent) append(d, exponent);
            if ((d == 2 || exponent) && value > d * d) {
                const auto remaining = take(Number::unsigned_integer(value, execution));
                if (take(remaining.integer_prime(execution)) == true) break;
            }
        }
        if (value > 1) append(value, 1);
        return result;
    });
}

Outcome<std::size_t> radix_trailing_zeros(Expression value, std::uint64_t radix, Context &context) {
    return guarded([&]() -> Outcome<std::size_t> {
        Execution execution(context);
        const auto &n = input(value, execution);
        if (radix < 2 || n.is_zero())
            return Failure{ErrorCode::Domain, "nonzero integer and radix of at least two required"};
        if (radix == 2) return n.trailing_zeros(execution);
        const auto base = take(Number::unsigned_integer(radix, execution));
        std::optional<Number> quotient;
        std::size_t count = 0;
        for (;;) {
            require(execution.step());
            auto parts = take(Number::integer_divmod(quotient ? *quotient : n, base, execution));
            if (!parts[1].is_zero()) return count;
            quotient = std::move(parts[0]);
            ++count;
        }
    });
}

namespace {
struct IntegerLattice {
    std::vector<Expression> origin;
    std::vector<std::vector<Expression>> basis;
    IntegerBounds parameter;
};

Outcome<std::optional<IntegerLattice>> integer_lattice(const std::vector<std::vector<Expression>> &rows,
    const std::vector<IntegerBounds> &bounds, std::size_t parameters, Context &context) {
    return guarded([&]() -> Outcome<std::optional<IntegerLattice>> {
        Execution execution(context);
        require(execution.step());
        if (!rows.empty() && rows.front().size() < 2)
            return Failure{ErrorCode::InvalidArgument, "expected coefficients and a right-hand side"};
        const auto n = rows.empty() ? bounds.size() : rows.front().size() - 1;
        if (!n || (!bounds.empty() && bounds.size() != n))
            return Failure{ErrorCode::InvalidArgument, "invalid integer system dimensions"};
        if (parameters < n && rows.size() < n - parameters)
            return Failure{ErrorCode::InvalidArgument, "too few integer parameters"};
        for (const auto &row : rows) {
            if (row.size() != n + 1)
                return Failure{ErrorCode::InvalidArgument, "inconsistent integer row width"};
            for (const auto &value : row) exact_input(value, execution);
        }
        for (const auto &bound : bounds) {
            if (bound.lower) exact_input(*bound.lower, execution);
            if (bound.upper) exact_input(*bound.upper, execution);
        }
        if (n > Budget::unlimited / n)
            return Failure{ErrorCode::ResourceLimit, "integer basis exceeds storage limit"};
        require(execution.terms(n * n));
        require(execution.step(n * n));
        const auto zero = take(integer(0, context)), one = take(integer(1, context));
        using Column = std::vector<Expression>;
        Column origin(n, zero);
        std::vector<Column> basis(n, origin);
        for (std::size_t i = 0; i < n; ++i) basis[i][i] = one;
        auto shift = [&](Column &target, const Expression &factor, const Column &source) {
            if (factor.number_properties()->zero) return;
            for (std::size_t i = 0; i < n; ++i) {
                if (source[i].number_properties()->zero) continue;
                auto term = take(multiply(factor, source[i], context));
                target[i] = take(add(target[i], term, context));
            }
        };
        for (const auto &row : rows) {
            auto dot = [&](const Column &column) {
                require(execution.step(n));
                auto sum = zero;
                for (std::size_t i = 0; i < n; ++i) {
                    if (row[i].number_properties()->zero || column[i].number_properties()->zero) continue;
                    sum = take(add(sum, take(multiply(row[i], column[i], context)), context));
                }
                return sum;
            };
            auto rhs = take(subtract(row.back(), dot(origin), context));
            auto pivot = basis.empty() ? zero : dot(basis.back());
            // Euclidean column operations preserve the whole integer lattice.
            // The last column absorbs the gcd; all others lie in the row kernel.
            for (std::size_t j = 0; j + 1 < basis.size(); ++j) {
                auto coefficient = dot(basis[j]);
                while (!coefficient.number_properties()->zero) {
                    auto qr = take(divmod(pivot, coefficient, context));
                    shift(basis.back(), take(negate(qr.quotient, context)), basis[j]);
                    basis.back().swap(basis[j]);
                    pivot = std::move(coefficient);
                    coefficient = std::move(qr.remainder);
                }
            }
            if (pivot.number_properties()->zero) {
                if (!rhs.number_properties()->zero) return std::optional<IntegerLattice>{};
                continue;
            }
            auto qr = take(divmod(rhs, pivot, context));
            if (!qr.remainder.number_properties()->zero) return std::optional<IntegerLattice>{};
            shift(origin, qr.quotient, basis.back());
            basis.pop_back();
        }
        if (basis.size() > parameters)
            return Failure{ErrorCode::InvalidArgument, "too few integer parameters"};
        if (basis.size() > 1)
            return std::optional<IntegerLattice>{{std::move(origin), std::move(basis), {}}};

        IntegerBounds parameter;
        if (basis.empty()) parameter = {zero, zero};
        for (std::size_t i = 0; i < bounds.size(); ++i) {
            auto constrain = [&](const std::optional<Expression> &endpoint, bool lower) {
                if (!endpoint) return true;
                const auto sign = basis.empty() ? 0 : take(numeric_compare(basis.front()[i], zero, context));
                if (!sign) {
                    const auto order = take(numeric_compare(origin[i], *endpoint, context));
                    return lower ? order >= 0 : order <= 0;
                }
                if (sign < 0) lower = !lower;
                auto delta = take(subtract(*endpoint, origin[i], context));
                auto cut = take(divide(delta, basis.front()[i], context));
                auto rounded = take(detail::make_number(detail::number(cut)->integer_image(
                    lower ? Function::Ceil : Function::Floor, execution), execution));
                auto &bound = lower ? parameter.lower : parameter.upper;
                if (!bound || take(numeric_compare(rounded, *bound, context)) * (lower ? 1 : -1) > 0)
                    bound = std::move(rounded);
                return true;
            };
            if (!constrain(bounds[i].lower, true) || !constrain(bounds[i].upper, false))
                return std::optional<IntegerLattice>{};
        }
        if (parameter.lower && parameter.upper &&
            take(numeric_compare(*parameter.lower, *parameter.upper, context)) > 0)
            return std::optional<IntegerLattice>{};
        if (parameter.lower) {
            if (!basis.empty()) shift(origin, *parameter.lower, basis.front());
            if (parameter.upper) parameter.upper = take(subtract(*parameter.upper, *parameter.lower, context));
            parameter.lower = zero;
        } else if (parameter.upper) {
            shift(origin, *parameter.upper, basis.front());
            for (auto &entry : basis.front()) entry = take(negate(entry, context));
            parameter = {zero, std::nullopt};
        }
        require(execution.nodes(2 * n + parameter.lower.has_value() + parameter.upper.has_value()));
        return std::optional<IntegerLattice>{{std::move(origin), std::move(basis), std::move(parameter)}};
    });
}

Outcome<std::optional<solve::PolynomialSystemSolutions>> affine_system(const std::vector<Expression> &constraints,
    const std::vector<Expression> &variables, const std::vector<Expression> *parameters,
    solve::Conditions inherited, Context &context) {
    using Solutions = std::optional<solve::PolynomialSystemSolutions>;
    return guarded([&]() -> Outcome<Solutions> {
        Execution execution(context);
        require(execution.step());
        require(execution.terms(constraints.size()));
        if (variables.empty()) return Failure{ErrorCode::InvalidArgument, "expected integer coordinates"};
        for (const auto *list : {&variables, parameters}) {
            if (!list) continue;
            require(execution.terms(list->size()));
            for (std::size_t i = 0; i < list->size(); ++i) {
                const auto &name = (*list)[i];
                require(detail::measure(name, execution));
                if (name.kind() != ExpressionKind::Symbol)
                    return Failure{ErrorCode::InvalidArgument, "expected integer coordinate and parameter symbols"};
                auto duplicate = [&](const Expression &other) {
                    require(execution.step());
                    return other.symbol_name() == name.symbol_name();
                };
                if (std::any_of(list->begin(), list->begin() + i, duplicate) ||
                    (list == parameters && std::any_of(variables.begin(), variables.end(), duplicate)))
                    return Failure{ErrorCode::InvalidArgument, "duplicate integer coordinate or parameter"};
            }
        }
        auto [restrictions, premises] = take(solve::solution_conditions(variables, true, std::move(inherited), context));
        solve::PolynomialSystemSolutions result;
        result.conditions = std::move(premises);

        const auto zero = take(integer(0, context)), one = take(integer(1, context));
        std::vector<IntegerBounds> bounds(variables.size());
        std::vector<std::vector<Expression>> rows;
        rows.reserve(constraints.size());
        for (const auto &constraint : constraints) {
            require(detail::measure(constraint, execution));
            const bool scalar = constraint.shape() == Shape{};
            if (!scalar && (!constraint.relation_op() || constraint.relation_op() == RelationOp::NotEqual))
                return Solutions{};
            const auto op = scalar ? RelationOp::Equal : *constraint.relation_op();
            auto lhs = scalar ? constraint : take(constraint.child(0));
            auto rhs = scalar ? zero : take(constraint.child(1));
            if (op == RelationOp::Equal && rhs.function()) std::swap(lhs, rhs);
            const bool floor = op == RelationOp::Equal && lhs.function() == Function::Floor;
            const bool rem = op == RelationOp::Equal && lhs.function() == Function::Remainder;
            if ((floor || rem) && (!detail::number(rhs) || !detail::number(rhs)->is_integer() || rhs.precision()))
                return Solutions{};

            auto delta = take(subtract(floor || rem ? take(lhs.child(0)) : lhs, rhs, context));
            auto terms = take(algebra::multivariate_terms(delta, variables, algebra::MonomialOrder::Lex, context));
            if (!terms) return Solutions{};
            auto scale = one;
            for (const auto &term : *terms)
                if (!term.coefficient.number_properties()->integer)
                    scale = take(lcm(scale, take(rational_parts(term.coefficient, context)).denominator, context));

            const auto width = bounds.size() + 1 + (floor || rem || op != RelationOp::Equal);
            if (constraints.size() > Budget::unlimited / width)
                return Failure{ErrorCode::ResourceLimit, "integer system exceeds storage limit"};
            require(execution.terms(constraints.size() * width));
            auto &row = rows.emplace_back(width, zero);
            for (auto &term : *terms) {
                auto coefficient = same_structure(scale, one) ? std::move(term.coefficient)
                    : take(multiply(term.coefficient, scale, context));
                if (same_structure(term.monomial, one)) {
                    row.back() = take(negate(coefficient, context));
                    continue;
                }
                auto it = std::find_if(variables.begin(), variables.end(), [&](const auto &variable) {
                    return same_structure(variable, term.monomial);
                });
                if (it == variables.end()) return Solutions{};
                row[it - variables.begin()] = std::move(coefficient);
            }
            if (op == RelationOp::Equal && !floor && !rem) continue;

            // A bounded slack is the scaled affine difference. For a remainder
            // it is the quotient, whose sign follows truncation toward zero.
            auto &bound = bounds.emplace_back();
            auto divisor = one;
            if (rem) {
                divisor = take(lhs.child(1));
                if (!detail::number(divisor) || !detail::number(divisor)->is_integer() || divisor.precision())
                    return Solutions{};
                const auto &number = exact_input(divisor, execution);
                if (number.is_zero()) return Failure{ErrorCode::Domain, "remainder divisor is zero"};
                if (number.is_negative()) divisor = take(negate(divisor, context));
                const int sign = take(numeric_compare(rhs, zero, context));
                if (take(numeric_compare(sign < 0 ? take(negate(rhs, context)) : rhs, divisor, context)) >= 0)
                    return Solutions{std::move(result)};
                if (sign > 0) bound.lower = zero;
                if (sign < 0) bound.upper = zero;
                divisor = take(multiply(divisor, scale, context));
            } else if (floor) {
                bound = {zero, take(subtract(scale, one, context))};
            } else if (op == RelationOp::Greater || op == RelationOp::GreaterEqual) {
                bound.lower = op == RelationOp::Greater ? one : zero;
            } else {
                bound.upper = op == RelationOp::Less ? take(negate(one, context)) : zero;
            }
            row[width - 2] = take(negate(divisor, context));
        }
        for (auto &row : rows) row.insert(row.end() - 1, bounds.size() + 1 - row.size(), zero);
        auto lattice = take(integer_lattice(rows, bounds, parameters ? parameters->size() : Budget::unlimited, context));
        if (!lattice) return Solutions{std::move(result)};

        auto &values = lattice->origin;
        const auto &interval = lattice->parameter;
        const auto dimension = interval.upper && interval.upper->number_properties()->zero ? 0 : lattice->basis.size();
        solve::Conditions guards;
        if (dimension) {
            if (parameters) {
                result.parameters.assign(parameters->begin(), parameters->begin() + dimension);
            } else {
                detail::AssumptionScope outer(context, result.conditions);
                detail::AssumptionScope local(context, restrictions);
                const auto names = take(vector(variables, context));
                result.parameters.reserve(dimension);
                for (std::size_t i = 0; i < dimension; ++i)
                    result.parameters.push_back(take(detail::fresh_variable("k" + std::to_string(i + 1),
                        {&names}, execution)));
            }
            for (const auto &parameter : result.parameters)
                guards.push_back({parameter, semantics::Property::Integer});
            if (interval.lower) guards.push_back({result.parameters.front(), semantics::Property::Nonnegative});
            if (interval.upper)
                guards.push_back({take(relations::relation(RelationOp::LessEqual, result.parameters.front(),
                    *interval.upper, context)), semantics::Property::Truth});
            for (std::size_t i = 0; i < values.size(); ++i) {
                const bool slack = i >= variables.size();
                if (slack && (dimension == 1 || (!bounds[i].lower && !bounds[i].upper))) continue;
                require(execution.step(dimension));
                for (std::size_t j = 0; j < dimension; ++j) {
                    const auto &coefficient = lattice->basis[j][i];
                    if (coefficient.number_properties()->zero) continue;
                    auto offset = take(multiply(result.parameters[j], coefficient, context));
                    values[i] = take(add(values[i], offset, context));
                }
                if (!detail::number(values[i])) values[i] = take(semantics::normalize(std::move(values[i]), context));
                if (!slack) continue;
                // In several dimensions bounds constrain linear forms in the
                // parameters, not independent intervals on each parameter.
                auto retain = [&](const std::optional<Expression> &bound, RelationOp op) {
                    if (!bound) return true;
                    if (detail::number(values[i])) {
                        const auto order = take(numeric_compare(values[i], *bound, context));
                        return op == RelationOp::GreaterEqual ? order >= 0 : order <= 0;
                    }
                    require(execution.terms(guards.size() + 1));
                    guards.push_back({take(relations::relation(op, values[i], *bound, context)),
                        semantics::Property::Truth});
                    return true;
                };
                if (!retain(bounds[i].lower, RelationOp::GreaterEqual) ||
                    !retain(bounds[i].upper, RelationOp::LessEqual)) {
                    result.parameters.clear();
                    return Solutions{std::move(result)};
                }
            }
        }
        values.erase(values.begin() + variables.size(), values.end());
        if (!take(solve::constrain(variables, values, restrictions, guards, context))) {
            result.parameters.clear();
            return Solutions{std::move(result)};
        }
        std::size_t nodes = 0;
        for (const auto &value : values) {
            const auto count = detail::ExpressionAccess::get(value)->occurrences;
            if (count > Budget::unlimited - nodes)
                return Failure{ErrorCode::ResourceLimit, "integer solution size overflow"};
            nodes += count;
        }
        require(execution.nodes(nodes));
        for (const auto &guard : guards) require(semantics::detail::measure_condition(guard, execution, nodes));
        if (dimension) {
            auto &component = result.components.emplace_back();
            component.conditions = std::move(guards);
            component.values.push_back(std::move(values));
        } else {
            require(solve::append_conditions(result.conditions, std::move(guards), context));
            result.values.push_back(std::move(values));
        }
        return Solutions{std::move(result)};
    });
}
} // namespace

Outcome<std::optional<IntegerLine>> integer_line(const std::vector<std::vector<Expression>> &rows,
    const std::vector<IntegerBounds> &bounds, Context &context) {
    return guarded([&]() -> Outcome<std::optional<IntegerLine>> {
        auto lattice = take(integer_lattice(rows, bounds, 1, context));
        if (!lattice) return std::optional<IntegerLine>{};
        auto direction = lattice->basis.empty()
            ? std::vector<Expression>(lattice->origin.size(), take(integer(0, context)))
            : std::move(lattice->basis.front());
        return std::optional<IntegerLine>{{std::move(lattice->origin), std::move(direction), std::move(lattice->parameter)}};
    });
}

Outcome<std::optional<solve::PolynomialSystemSolutions>> integer_system(const std::vector<Expression> &equations,
    const std::vector<Expression> &variables, solve::Conditions inherited, Context &context) {
    return affine_system(equations, variables, nullptr, std::move(inherited), context);
}

Outcome<semantics::Result> integer_line(const std::vector<Expression> &constraints,
    const std::vector<Expression> &variables, const std::vector<Expression> &parameters,
    solve::Conditions inherited, Context &context) {
    return guarded([&]() -> Outcome<semantics::Result> {
        auto result = take(affine_system(constraints, variables, &parameters, std::move(inherited), context));
        if (!result) return Failure{ErrorCode::InvalidArgument, "expected exact rational affine constraints"};
        std::vector<Expression> values;
        if (!result->components.empty()) {
            auto &component = result->components.front();
            values = std::move(component.values.front());
            require(solve::append_conditions(result->conditions, std::move(component.conditions), context));
        } else if (!result->values.empty()) values = std::move(result->values.front());
        const auto kind = result->conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, take(vector(std::move(values), context)),
            std::move(result->conditions));
    });
}

Outcome<std::optional<Expression>> count_integer_points(Expression predicate,
    const std::vector<IntegerRange> &ranges, const std::vector<Expression> &group_sizes, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        Execution execution(context);
        return count_event(predicate, nullptr, ranges, group_sizes, execution);
    });
}

Outcome<std::optional<Expression>> conditional_probability(Expression event, Expression given,
    const std::vector<IntegerRange> &ranges, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        Execution execution(context);
        return count_event(event, &given, ranges, {}, execution);
    });
}

} // namespace lmcas::numbers
