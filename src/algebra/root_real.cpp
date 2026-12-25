#include "root_isolation.hpp"

namespace lmcas::algebra::root_detail {
using polynomial_detail::PolynomialWork;
using polynomial_detail::take;

struct RealRootData {
    RemainderChain chain;
};

namespace {
constexpr auto rational_domain = CoefficientDomain::Rational;

PolynomialWork work_for(Context &context) {
    return PolynomialWork(take(symbol("_root", context)), rational_domain, context);
}

void rational_point(const Expression &point, PolynomialWork &work) {
    detail::Execution execution(work.context());
    take(detail::measure(point, execution));
    const auto properties = point.number_properties();
    if (!properties || !properties->finite || point.precision() != 0)
        throw Failure{ErrorCode::InvalidArgument, "root isolation requires exact rational values"};
}

Polynomial coefficients(Polynomial values, PolynomialWork &work) {
    for (const auto &value : values) {
        work.step();
        rational_point(value, work);
    }
    return work.explicit_coefficients(std::move(values));
}

int sign_at(const Polynomial &values, const Expression &point, PolynomialWork &work) {
    return work.integer_sign_at(values, point);
}

Polynomial positive_scale(Polynomial values, PolynomialWork &work) {
    if (values.empty()) return values;
    auto denominator = work.one();
    for (const auto &value : values) {
        work.step();
        if (!value.number_properties()->integer)
            denominator = take(numbers::lcm(denominator,
                take(numbers::rational_parts(value, work.context())).denominator, work.context()));
    }
    if (!take(numeric_equal(denominator, work.one(), work.context())))
        for (auto &value : values) {
            work.step(); value = take(multiply(value, denominator, work.context()));
        }
    const auto content = work.content(values, CoefficientDomain::Integer);
    if (take(numeric_equal(content, work.one(), work.context()))) return values;
    return work.scale_divide(std::move(values), content, CoefficientDomain::Integer);
}

RemainderChain chain_for(Polynomial first, Polynomial second, PolynomialWork &work) {
    RemainderChain chain;
    std::size_t entries = 0;
    const auto append = [&](Polynomial value) {
        entries = work.sum(entries, value.size());
        work.storage(work.sum(entries, work.sum(chain.size(), 1)));
        chain.push_back(std::move(value));
    };
    if (first.empty() && second.empty()) return chain;
    append(positive_scale(std::move(first), work));
    if (second.empty()) return chain;
    append(positive_scale(std::move(second), work));
    while (true) {
        work.step();
        auto division = work.division(work.copy(chain[chain.size() - 2]), chain.back(),
            true, CoefficientDomain::Integer);
        if (division.remainder.empty()) break;
        // Sturm needs a positive multiple of the negative field remainder.
        if (!division.multiplier.number_properties()->signbit) {
            for (auto &value : division.remainder) {
                work.step();
                value = take(negate(value, work.context()));
            }
        }
        append(positive_scale(std::move(division.remainder), work));
    }
    return chain;
}

std::size_t variations(const RemainderChain &chain, const Expression &point, PolynomialWork &work,
                       bool *endpoint = nullptr) {
    std::size_t result = 0;
    int previous = 0;
    for (const auto &values : chain) {
        work.step();
        const auto sign = sign_at(values, point, work);
        if (endpoint && &values == &chain.front()) *endpoint = !sign;
        if (!sign) continue;
        if (previous && sign != previous) ++result;
        previous = sign;
    }
    return result;
}

std::size_t open_count(const RemainderChain &chain, const Expression &lower,
                       const Expression &upper, PolynomialWork &work) {
    const auto order = take(numeric_compare(lower, upper, work.context()));
    if (order > 0) throw Failure{ErrorCode::InvalidArgument, "root interval bounds must be ordered"};
    if (!order || chain.front().size() < 2) return 0;
    const auto left = variations(chain, lower, work);
    bool endpoint = false;
    const auto right = variations(chain, upper, work, &endpoint);
    if (left < right || left - right < endpoint)
        throw Failure{ErrorCode::InternalInvariant, "negative Sturm root count"};
    return left - right - endpoint;
}

RemainderChain sturm_chain(const Polynomial &polynomial, PolynomialWork &work) {
    auto values = coefficients(work.copy(polynomial), work);
    if (values.empty())
        throw Failure{ErrorCode::Domain, "zero polynomial has infinitely many roots"};
    values = work.square_free(std::move(values));
    auto derivative = work.differentiated(values);
    return chain_for(std::move(values), std::move(derivative), work);
}

Expression root_bound(const Polynomial &values, PolynomialWork &work, bool reciprocal = false) {
    std::size_t first = 0;
    while (work.is_zero(values[first])) { work.step(); ++first; }
    const auto degree = values.size() - 1 - first;
    const auto leading_bits = take(numbers::bit_length(reciprocal ? values[first] : values.back(), work.context()));
    std::size_t exponent = 0;
    for (std::size_t distance = 1; distance <= degree; ++distance) {
        work.step();
        const auto &coefficient = reciprocal ? values[first + distance] : values[values.size() - 1 - distance];
        if (work.is_zero(coefficient)) continue;
        const auto bits = take(numbers::bit_length(coefficient, work.context()));
        if (bits < leading_bits) continue;
        const auto logarithm = work.sum(bits - leading_bits, 1);
        exponent = std::max(exponent, logarithm / distance + (logarithm % distance != 0));
    }
    // If |a_i/a_n| < M^(n-i), every |x| >= 2M makes the leading term
    // dominate the geometric sum of all lower terms. Reversal bounds 1/root.
    return take(numbers::shift_left(work.one(),
        take(numbers::from_unsigned(work.sum(exponent, 1), work.context())), work.context()));
}

Expression midpoint(const Expression &lower, const Expression &upper,
                    const Polynomial &polynomial, PolynomialWork &work) {
    const auto lower_sign = take(numeric_compare(lower, work.zero(), work.context()));
    const auto upper_sign = take(numeric_compare(upper, work.zero(), work.context()));
    if (lower_sign < 0 && upper_sign > 0) return work.zero();
    const bool negative = lower_sign < 0;
    const auto a = negative ? take(negate(upper, work.context())) : lower;
    const auto b = negative ? take(negate(lower, work.context())) : upper;
    std::optional<Expression> candidate;
    if (take(numeric_compare(a, work.one(), work.context())) < 0 &&
        take(numeric_compare(b, work.one(), work.context())) > 0)
        candidate = work.one();
    else if (work.is_zero(a))
        candidate = take(divide(work.one(), root_bound(polynomial, work, true), work.context()));
    else {
        const auto scale = [&](const Expression &value) {
            const auto parts = take(numbers::rational_parts(value, work.context()));
            return take(subtract(
                take(numbers::from_unsigned(take(numbers::bit_length(parts.numerator, work.context())), work.context())),
                take(numbers::from_unsigned(take(numbers::bit_length(parts.denominator, work.context())), work.context())),
                work.context()));
        };
        const auto left = scale(a), right = scale(b), two = take(integer(2, work.context()));
        if (take(numeric_compare(take(subtract(right, left, work.context())), two, work.context())) > 0) {
            const auto exponent = take(numbers::divmod(take(add(left, right, work.context())), two, work.context())).quotient;
            candidate = take(power(two, exponent, work.context()));
        }
    }
    // Dyadic scale splits separate widely spaced roots before local bisection.
    if (candidate && take(numeric_compare(*candidate, a, work.context())) > 0 &&
        take(numeric_compare(*candidate, b, work.context())) < 0)
        return negative ? take(negate(*candidate, work.context())) : std::move(*candidate);
    return take(divide(take(add(lower, upper, work.context())),
        take(integer(2, work.context())), work.context()));
}

void refine(RealRootInterval &root, PolynomialWork &work) {
    work.step();
    if (same_structure(root.lower, root.upper)) return;
    const auto &chain = root.data->chain;
    auto middle = midpoint(root.lower, root.upper, chain.front(), work);
    const auto middle_sign = sign_at(chain.front(), middle, work);
    if (!middle_sign) {
        root.lower = middle;
        root.upper = std::move(middle);
        return;
    }
    if (!root.lower_sign) {
        root.lower_sign = sign_at(chain.front(), root.lower, work);
        // The derivative gives the sign to the right of another endpoint root.
        if (!root.lower_sign) root.lower_sign = sign_at(chain[1], root.lower, work);
        if (!root.lower_sign)
            throw Failure{ErrorCode::InternalInvariant, "multiple root in square-free isolation"};
    }
    if (root.lower_sign == middle_sign) root.lower = std::move(middle);
    else root.upper = std::move(middle);
}

struct Interval { Expression lower; Expression upper; };

Interval interval_value(const Polynomial &values, const Expression &lower_numerator,
    const Expression &upper_numerator, const Expression &scale, PolynomialWork &work) {
    if (values.empty()) return {work.zero(), work.zero()};
    auto denominator = work.one();
    Interval result{values.back(), values.back()};
    const bool c_negative = lower_numerator.number_properties()->signbit;
    const bool d_negative = upper_numerator.number_properties()->signbit;
    const auto product = [&](const Expression &a, const Expression &b) {
        return take(multiply(a, b, work.context()));
    };
    for (std::size_t i = values.size() - 1; i; --i) {
        work.step();
        const bool a_negative = result.lower.number_properties()->signbit;
        const bool b_negative = result.upper.number_properties()->signbit;
        Expression lower = work.zero(), upper = work.zero();
        if (!c_negative) {
            lower = product(result.lower, a_negative ? upper_numerator : lower_numerator);
            upper = product(result.upper, b_negative ? lower_numerator : upper_numerator);
        } else if (d_negative) {
            lower = product(result.upper, b_negative ? upper_numerator : lower_numerator);
            upper = product(result.lower, a_negative ? lower_numerator : upper_numerator);
        } else if (!a_negative) {
            lower = product(result.upper, lower_numerator);
            upper = product(result.upper, upper_numerator);
        } else if (b_negative) {
            lower = product(result.lower, upper_numerator);
            upper = product(result.lower, lower_numerator);
        } else {
            lower = product(result.lower, upper_numerator);
            auto other = product(result.upper, lower_numerator);
            if (take(numeric_compare(other, lower, work.context())) < 0) lower = std::move(other);
            upper = product(result.lower, lower_numerator);
            other = product(result.upper, upper_numerator);
            if (take(numeric_compare(other, upper, work.context())) > 0) upper = std::move(other);
        }
        denominator = take(multiply(denominator, scale, work.context()));
        if (!work.is_zero(values[i - 1])) {
            const auto coefficient = take(multiply(values[i - 1], denominator, work.context()));
            lower = take(add(lower, coefficient, work.context()));
            upper = take(add(upper, coefficient, work.context()));
        }
        result = {std::move(lower), std::move(upper)};
    }
    return result;
}

Expression grid_bound(Expression numerator, Expression denominator,
    const Expression &scale, bool upper, PolynomialWork &work) {
    if (denominator.number_properties()->signbit) {
        numerator = take(negate(numerator, work.context()));
        denominator = take(negate(denominator, work.context()));
    }
    auto divided = take(numbers::divmod(take(multiply(numerator, scale, work.context())), denominator, work.context()));
    if (!divided.remainder.number_properties()->zero) {
        if (upper && !numerator.number_properties()->signbit)
            divided.quotient = take(add(divided.quotient, work.one(), work.context()));
        else if (!upper && numerator.number_properties()->signbit)
            divided.quotient = take(subtract(divided.quotient, work.one(), work.context()));
    }
    // One outward grid cell keeps the selected root strictly inside the interval.
    divided.quotient = upper ? take(add(divided.quotient, work.one(), work.context())) :
        take(subtract(divided.quotient, work.one(), work.context()));
    return take(divide(divided.quotient, scale, work.context()));
}

void contract(RealRootInterval &root, PolynomialWork &work) {
    work.step();
    if (same_structure(root.lower, root.upper)) return;
    const auto &polynomial = root.data->chain.front();
    const auto two = take(integer(2, work.context()));
    // Scale separation first gives interval Newton a bounded relative width.
    const bool wide = root.lower.number_properties()->signbit ?
        take(numeric_compare(root.lower, take(multiply(two, root.upper, work.context())), work.context())) < 0 :
        take(numeric_compare(root.upper, take(multiply(two, root.lower, work.context())), work.context())) > 0;
    if (wide) {
        refine(root, work);
        return;
    }
    const auto left = take(numbers::rational_parts(root.lower, work.context()));
    const auto right = take(numbers::rational_parts(root.upper, work.context()));
    const bool common = same_structure(left.denominator, right.denominator);
    const auto denominator = common ? left.denominator :
        take(numbers::lcm(left.denominator, right.denominator, work.context()));
    auto lower = common ? left.numerator :
        take(multiply(left.numerator, take(divide(denominator, left.denominator, work.context())), work.context()));
    auto upper = common ? right.numerator :
        take(multiply(right.numerator, take(divide(denominator, right.denominator, work.context())), work.context()));
    const auto middle = take(add(lower, upper, work.context()));
    const auto q = take(multiply(denominator, two, work.context()));
    lower = take(multiply(lower, two, work.context()));
    upper = take(multiply(upper, two, work.context()));
    const auto derivative = interval_value(work.differentiated(polynomial), lower, upper, q, work);
    if (take(numeric_compare(derivative.lower, work.zero(), work.context())) <= 0 &&
        take(numeric_compare(derivative.upper, work.zero(), work.context())) >= 0) {
        refine(root, work);
        return;
    }
    const auto evaluated = work.integer_evaluated(polynomial, middle, q);
    if (work.is_zero(evaluated.first)) {
        root.lower = take(divide(middle, q, work.context())); root.upper = root.lower;
        return;
    }
    const auto original = take(subtract(root.upper, root.lower, work.context()));
    const auto width_parts = take(numbers::rational_parts(original, work.context()));
    const auto numerator_bits = take(numbers::bit_length(width_parts.numerator, work.context()));
    const auto denominator_bits = take(numbers::bit_length(width_parts.denominator, work.context()));
    const auto bits = work.product(work.sum(denominator_bits > numerator_bits ?
        denominator_bits - numerator_bits : 0, 2), 2);
    const auto scale = take(numbers::shift_left(work.one(), take(numbers::from_unsigned(bits, work.context())), work.context()));
    const auto bound = [&](const Expression &slope, bool upper_bound) {
        auto numerator = take(subtract(take(multiply(middle, slope, work.context())), evaluated.first, work.context()));
        auto divisor = take(multiply(q, slope, work.context()));
        return grid_bound(std::move(numerator), std::move(divisor), scale, upper_bound, work);
    };
    const bool negative = evaluated.first.number_properties()->signbit;
    auto a = bound(negative ? derivative.upper : derivative.lower, false);
    auto b = bound(negative ? derivative.lower : derivative.upper, true);
    if (take(numeric_compare(a, root.lower, work.context())) < 0) a = root.lower;
    if (take(numeric_compare(b, root.upper, work.context())) > 0) b = root.upper;
    const auto width = take(subtract(b, a, work.context()));
    if (take(numeric_compare(take(multiply(width, two, work.context())),
                            original, work.context())) >= 0) {
        refine(root, work);
        return;
    }
    // Interval Newton contains the root by the mean-value theorem; outward
    // dyadic rounding controls coefficient growth while retaining the enclosure.
    root.lower = std::move(a); root.upper = std::move(b);
    root.lower_sign = derivative.lower.number_properties()->signbit ? 1 : -1;
}

} // namespace

RemainderChain signed_remainders(Polynomial first, Polynomial second, Context &context) {
    auto work = work_for(context);
    first = coefficients(std::move(first), work);
    second = coefficients(std::move(second), work);
    return chain_for(std::move(first), std::move(second), work);
}

std::size_t sign_variations(const RemainderChain &chain, const Expression &point, Context &context) {
    auto work = work_for(context);
    rational_point(point, work);
    return variations(chain, point, work);
}

std::size_t real_root_count(const Polynomial &polynomial, Context &context) {
    auto work = work_for(context);
    auto chain = sturm_chain(polynomial, work);
    if (chain.front().size() < 2) return 0;
    const auto upper = root_bound(chain.front(), work);
    const auto lower = take(negate(upper, context));
    return open_count(chain, lower, upper, work);
}

std::size_t real_root_count(const Polynomial &polynomial, const Expression &lower,
                           const Expression &upper, Context &context) {
    auto work = work_for(context);
    rational_point(lower, work);
    rational_point(upper, work);
    auto chain = sturm_chain(polynomial, work);
    return open_count(chain, lower, upper, work);
}

std::vector<RealRootInterval> isolate_real_roots(const Polynomial &polynomial, Context &context,
                                                  bool monic_square_free) {
    auto work = work_for(context);
    auto chain = monic_square_free ?
        chain_for(work.copy(polynomial), work.differentiated(polynomial), work) :
        sturm_chain(polynomial, work);
    if (chain.front().size() < 2) return {};
    work.storage(1);
    const auto data = std::make_shared<const RealRootData>(RealRootData{std::move(chain)});
    const auto &values = data->chain.front();
    if (values.size() == 2) {
        auto root = take(negate(take(divide(values.front(), values.back(), context)), context));
        work.storage(3);
        return {{data, root, root, 0}};
    }
    const auto upper = root_bound(values, work);
    const auto lower = take(negate(upper, context));
    const auto initial = variations(data->chain, lower, work);
    const auto count = initial - variations(data->chain, upper, work);
    if (!count) return {};
    work.storage(work.product(count, 3));
    std::vector<RealRootInterval> result;
    result.reserve(count);
    struct Pending { Expression lower; Expression upper; std::size_t count, variations; };
    std::vector<Pending> pending;
    const auto append = [&](Expression left, Expression right, std::size_t roots, std::size_t changes) {
        if (!roots) return;
        work.storage(work.product(work.sum(pending.size(), 1), 3));
        pending.push_back({std::move(left), std::move(right), roots, changes});
    };
    append(lower, upper, count, initial);
    while (!pending.empty()) {
        work.step();
        auto current = std::move(pending.back());
        pending.pop_back();
        if (current.count == 1) {
            result.push_back({data, std::move(current.lower), std::move(current.upper), result.size()});
            continue;
        }
        const auto middle = midpoint(current.lower, current.upper, values, work);
        bool exact = false;
        const auto changes = variations(data->chain, middle, work, &exact);
        const auto through = current.variations - changes;
        if (through > current.count || through < exact)
            throw Failure{ErrorCode::InternalInvariant, "Sturm subdivision lost a root"};
        // V(a)-V(b) counts (a,b]. The pending intervals exclude both endpoints.
        append(middle, std::move(current.upper), current.count - through, changes);
        if (exact) append(middle, middle, 1, changes);
        append(std::move(current.lower), middle, through - exact, current.variations);
    }
    if (result.size() != count)
        throw Failure{ErrorCode::InternalInvariant, "Sturm isolation lost a root"};
    return result;
}

const Polynomial &defining_polynomial(const RealRootInterval &root) noexcept {
    return root.data->chain.front();
}

void refine_real_root(RealRootInterval &root, Context &context) {
    auto work = work_for(context);
    contract(root, work);
}

int compare_real_roots(RealRootInterval left, RealRootInterval right, Context &context) {
    auto work = work_for(context);
    if (left.data == right.data)
        return left.ordinal < right.ordinal ? -1 : left.ordinal > right.ordinal ? 1 : 0;
    RemainderChain common;
    bool gcd_ready = false;
    while (true) {
        work.step();
        const auto left_point = same_structure(left.lower, left.upper);
        const auto right_point = same_structure(right.lower, right.upper);
        if (left_point && right_point) return take(numeric_compare(left.lower, right.lower, context));
        if (take(numeric_compare(left.upper, right.lower, context)) <= 0) return -1;
        if (take(numeric_compare(right.upper, left.lower, context)) <= 0) return 1;
        if (left_point) {
            if (!sign_at(defining_polynomial(right), left.lower, work)) return 0;
            refine(right, work);
            continue;
        }
        if (right_point) {
            if (!sign_at(defining_polynomial(left), right.lower, work)) return 0;
            refine(left, work);
            continue;
        }
        if (!gcd_ready) {
            auto divisor = work.gcd(work.copy(defining_polynomial(left)),
                work.copy(defining_polynomial(right)), rational_domain);
            if (divisor.size() > 1) {
                auto derivative = work.differentiated(divisor);
                common = chain_for(std::move(divisor), std::move(derivative), work);
            }
            gcd_ready = true;
        }
        if (!common.empty()) {
            const auto &lower = take(numeric_compare(left.lower, right.lower, context)) > 0 ? left.lower : right.lower;
            const auto &upper = take(numeric_compare(left.upper, right.upper, context)) < 0 ? left.upper : right.upper;
            if (open_count(common, lower, upper, work)) return 0;
        }
        refine(left, work);
        refine(right, work);
    }
}
} // namespace lmcas::algebra::root_detail
