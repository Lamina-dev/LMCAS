#include "reasoning.hpp"
#include "real_order.hpp"
#include "trig_polynomial.hpp"
#include <lmcas/algebra.hpp>
#include <lmcas/numbers.hpp>
#include <algorithm>
#include <map>

namespace lmcas::semantics::detail {
namespace {
using lmcas::detail::Number;
using lmcas::detail::NumericBinary;
using lmcas::detail::number;

struct NotLaurent {};

// exp(i*(frequency . angles + phase)). Omitted trailing coordinates are
// zero. Quarter turns go into the Gaussian rational coefficient.
struct Mode {
    std::vector<Number> frequency;
    Number phase, turns;
    void trim() {
        while (!frequency.empty() && frequency.back().is_zero()) frequency.pop_back();
    }
};
struct ModeOrder {
    Execution *execution;
    bool operator()(const Mode &a, const Mode &b) const {
        if (a.frequency.size() != b.frequency.size()) return a.frequency.size() < b.frequency.size();
        for (std::size_t i = 0; i < a.frequency.size(); ++i)
            if (auto order = take(a.frequency[i].compare(b.frequency[i], *execution))) return order < 0;
        if (auto order = take(a.phase.compare(b.phase, *execution))) return order < 0;
        return take(a.turns.compare(b.turns, *execution)) < 0;
    }
};
using Coefficient = std::array<Number, 2>;
using Spectrum = std::map<Mode, Coefficient, ModeOrder>;

class Laurent {
public:
    Laurent(Execution &execution, std::size_t nodes)
        : execution_(execution), support_limit_(std::max<std::size_t>(128, nodes)) {}

    Spectrum read(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        const auto &node = *lmcas::detail::ExpressionAccess::get(value);
        if (node.has_approximation || node.has_quantity || !(node.shape == Shape{})) throw NotLaurent{};
        Spectrum result(ModeOrder{&execution_});
        if (const auto *n = number(value); n && n->is_finite()) {
            insert(result, {{}, small(0), small(0)}, {take(n->exact_value(execution_)), small(0)});
            return result;
        }
        if (value.function() == Function::Sin || value.function() == Function::Cos) {
            const auto argument = take(value.child(0));
            Mode mode{{}, small(0), small(0)};
            const auto previous = angles_.size();
            try {
                angle(argument, small(1), mode);
            } catch (const NotLaurent &) {
                // An unsplit finite phase can still serve as the common angle.
                angles_.erase(angles_.begin() + previous, angles_.end());
                mode = {{}, small(0), small(0)};
                coordinate(argument, small(1), mode);
            }
            if (value.function() == Function::Sin)
                mode.turns = take(Number::subtract(mode.turns, small(1), execution_));
            mode.trim();
            Mode opposite{{}, take(mode.phase.negate(execution_)), take(mode.turns.negate(execution_))};
            opposite.frequency.reserve(mode.frequency.size());
            for (const auto &n : mode.frequency) opposite.frequency.push_back(take(n.negate(execution_)));
            auto half = take(Number::divide(small(1), small(2), execution_));
            insert(result, std::move(opposite), {take(half.exact_value(execution_)), small(0)});
            insert(result, std::move(mode), {std::move(half), small(0)});
            return result;
        }
        const auto kind = value.kind();
        if (kind == Kind::Negate) {
            result = read(take(value.child(0)));
            negate_terms(result);
            return result;
        }
        if (kind == Kind::Divide || kind == Kind::Power) {
            const auto right = take(value.child(1));
            const auto *n = number(right);
            if (!n || !n->is_finite() || n->is_zero()) throw NotLaurent{};
            if (kind == Kind::Divide) {
                result = read(take(value.child(0)));
                for (auto &term : result) for (auto &part : term.second)
                    if (!part.is_zero()) part = take(Number::divide(part, *n, execution_));
                return result;
            }
            const auto exponent = n->small_unsigned();
            if (!exponent || *exponent > support_limit_) throw NotLaurent{};
            auto factor = read(take(value.child(0)));
            if (*exponent == 1) return factor;
            insert(result, {{}, small(0), small(0)}, {small(1), small(0)});
            for (auto power = *exponent; power; power >>= 1) {
                if (power & 1) result = product(result, factor);
                if (power > 1) factor = product(factor, factor);
            }
            return result;
        }
        const bool multiply = kind == Kind::Multiply || kind == Kind::NaryMultiply;
        if (!multiply && kind != Kind::Add && kind != Kind::Subtract && kind != Kind::NaryAdd)
            throw NotLaurent{};
        result = read(take(value.child(0)));
        for (std::size_t i = 1; i < value.child_count(); ++i) {
            auto right = read(take(value.child(i)));
            if (multiply) result = product(result, right);
            else combine(result, std::move(right), kind == Kind::Subtract);
        }
        return result;
    }

    void combine(Spectrum &left, Spectrum right, bool subtract) {
        if (subtract) negate_terms(right);
        if (right.size() > left.size()) left.swap(right);
        while (!right.empty()) {
            auto term = left.insert(right.extract(right.begin()));
            if (term.inserted) check_support(left);
            else accumulate(left, term.position, term.node.mapped());
        }
    }

    // For D the denominator of the quarter turns, z = exp(i*pi/(2D)).
    // Over Q(i), z^D=i. For each odd p^e || D, remove one high base-p
    // digit using sum(z^(4D*k/p), k=0..p-1)=0. These shifts preserve
    // every other prime's digit and leave exactly phi(4D)/2 basis terms.
    void reduce(Spectrum &terms) {
        auto denominator = small(1);
        for (const auto &term : terms) {
            if (term.first.turns.is_zero()) continue;
            const auto parts = take(term.first.turns.rational_parts(execution_));
            denominator = take(Number::integer_lcm(denominator, parts[1], execution_));
        }
        if (denominator.is_exact_one()) return;
        const auto d = denominator.small_unsigned();
        if (!d || *d > support_limit_) throw NotLaurent{};
        const auto factors = take(numbers::small_divisors(*d, context()));
        for (const auto &[prime, exponent] : factors.powers) {
            if (prime == 2) continue;
            std::uint64_t place = 1;
            for (unsigned i = 1; i < exponent; ++i) place *= prime;
            Spectrum reduced(ModeOrder{&execution_});
            while (!terms.empty()) {
                auto node = terms.extract(terms.begin());
                const auto &mode = node.key();
                const auto index = take(Number::multiply(mode.turns, denominator, execution_));
                if (take(index.to_u64(execution_)) / place % prime != prime - 1) {
                    auto term = reduced.insert(std::move(node));
                    if (term.inserted) check_support(reduced);
                    else accumulate(reduced, term.position, term.node.mapped());
                    continue;
                }
                const auto p = take(Number::unsigned_integer(prime, execution_));
                for (std::uint64_t k = 1; k < prime; ++k) {
                    take(execution_.step());
                    const auto delta = take(Number::divide(take(Number::unsigned_integer(4 * k, execution_)), p, execution_));
                    Mode shifted{{}, take(mode.phase.exact_value(execution_)),
                        take(Number::add(mode.turns, delta, execution_))};
                    shifted.frequency.reserve(mode.frequency.size());
                    for (const auto &n : mode.frequency) shifted.frequency.push_back(take(n.exact_value(execution_)));
                    insert(reduced, std::move(shifted), {take(node.mapped()[0].negate(execution_)),
                        take(node.mapped()[1].negate(execution_))});
                }
            }
            terms.swap(reduced);
        }
    }

    Expression expression(Spectrum terms) {
        if (angles_.empty()) throw NotLaurent{};
        reduce(terms);
        std::optional<Expression> result;
        const auto append = [&](Expression value) {
            result = result ? take(add(*result, std::move(value), context())) : std::move(value);
        };
        // Opposite exponents have conjugate coefficients. Use each pair just once.
        for (auto &[mode, coefficient] : terms) {
            take(execution_.step());
            const bool constant = mode.frequency.empty() && mode.phase.is_zero();
            if (constant && mode.turns.is_zero()) {
                if (!coefficient[0].is_zero())
                    append(take(lmcas::detail::make_number(std::move(coefficient[0]), execution_)));
                continue;
            }
            if (mode.frequency.empty() ? mode.phase.is_negative() : mode.frequency.back().is_negative()) continue;
            std::optional<Expression> argument;
            for (std::size_t j = 0; j < mode.frequency.size(); ++j) {
                const auto &n = mode.frequency[j];
                if (n.is_zero()) continue;
                auto term = scaled_angle(angles_[j], n);
                argument = argument ? take(add(*argument, term, context())) : std::move(term);
            }
            if (!mode.phase.is_zero()) {
                auto offset = take(lmcas::detail::make_number(mode.phase.exact_value(execution_), execution_));
                argument = argument ? take(add(*argument, offset, context())) : std::move(offset);
            }
            if (!mode.turns.is_zero()) {
                const auto pi = take(apply(Function::Acos, take(integer(-1, context())), context()));
                auto offset = scaled_angle(pi, take(Number::divide(mode.turns, small(2), execution_)));
                argument = argument ? take(add(*argument, offset, context())) : std::move(offset);
            }
            for (unsigned i = 0; i < 2; ++i) {
                if (coefficient[i].is_zero()) continue;
                auto term = take(apply(i ? Function::Sin : Function::Cos, *argument, context()));
                const int factor = constant ? 1 : 2;
                auto scale = take(Number::multiply(small(i ? -factor : factor), coefficient[i], execution_));
                if (!scale.is_exact_one())
                    term = take(multiply(take(lmcas::detail::make_number(std::move(scale), execution_)), term, context()));
                append(std::move(term));
            }
        }
        return result ? std::move(*result) : take(integer(0, context()));
    }

    Expression fundamental(Spectrum terms, const Expression &variable, bool up_to_sign) {
        if (angles_.empty()) throw NotLaurent{};
        reduce(terms);
        if (terms.empty()) return take(integer(0, context()));
        std::optional<std::size_t> index;
        for (std::size_t i = 0; i < angles_.size(); ++i) {
            if (!take(lmcas::detail::occurs_free(angles_[i], variable, execution_))) continue;
            if (std::none_of(terms.begin(), terms.end(), [&](const auto &term) {
                take(execution_.step());
                const auto &frequency = term.first.frequency;
                return i < frequency.size() && !frequency[i].is_zero();
            })) continue;
            if (index) throw NotLaurent{};
            index = i;
        }
        if (!index) return take(integer(0, context()));
        auto numerator = small(0), denominator = small(1);
        const auto zero = small(0);
        const auto component = [&](const Mode &mode) -> const Number & {
            return *index < mode.frequency.size() ? mode.frequency[*index] : zero;
        };
        // A common sign is equivalent to equal multipliers on all modes:
        // conjugate symmetry forces that multiplier to be +1 or -1.
        for (const auto &term : terms) {
            take(execution_.step());
            const auto &frequency = component(term.first);
            auto parts = up_to_sign ?
                take(take(Number::subtract(frequency, component(terms.begin()->first), execution_)).rational_parts(execution_)) :
                take(frequency.rational_parts(execution_));
            numerator = take(Number::integer_gcd(numerator, parts[0], execution_));
            denominator = take(Number::integer_lcm(denominator, parts[1], execution_));
        }
        return scaled_angle(angles_[*index], take(Number::divide(numerator, denominator, execution_)));
    }

private:
    Context &context() { return execution_.context(); }
    Number small(int n) { return take(Number::integer(n, execution_)); }

    Expression scaled_angle(const Expression &angle, const Number &scale) {
        if (scale.is_exact_one()) return angle;
        auto factor = take(lmcas::detail::make_number(scale.exact_value(execution_), execution_));
        return scale.is_zero() ? std::move(factor) : take(multiply(factor, angle, context()));
    }

    void coordinate(const Expression &value, const Number &scale, Mode &mode) {
        const auto &node = *lmcas::detail::ExpressionAccess::get(value);
        if (!node.has_symbol || !node.intrinsically_finite) throw NotLaurent{};
        std::size_t i = 0;
        while (i < angles_.size() && !take(lmcas::detail::structural_equal(angles_[i], value, execution_))) ++i;
        if (i == angles_.size()) {
            take(execution_.terms(i + 1));
            angles_.push_back(value);
        }
        while (mode.frequency.size() <= i) mode.frequency.push_back(small(0));
        mode.frequency[i] = take(Number::add(mode.frequency[i], scale, execution_));
    }

    void factors(const Expression &value, Number &scale, std::optional<Expression> &rest) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        const auto kind = value.kind();
        if (kind == Kind::Multiply || kind == Kind::NaryMultiply) {
            for (std::size_t i = 0; i < value.child_count(); ++i) factors(take(value.child(i)), scale, rest);
        } else if (kind == Kind::Negate) {
            scale = take(scale.negate(execution_));
            factors(take(value.child(0)), scale, rest);
        } else if (const auto *n = number(value); n && n->is_finite()) {
            scale = take(Number::multiply(scale, *n, execution_));
        } else {
            rest = rest ? take(multiply(*rest, value, context())) : value;
        }
    }

    void angle(const Expression &value, const Number &scale, Mode &mode) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        const auto kind = value.kind();
        if (const auto *n = number(value)) {
            if (!n->is_finite()) throw NotLaurent{};
            mode.phase = take(Number::add(mode.phase, take(Number::multiply(scale, *n, execution_)), execution_));
            return;
        }
        if (kind == Kind::Negate)
            return angle(take(value.child(0)), take(scale.negate(execution_)), mode);
        if (kind == Kind::Add || kind == Kind::NaryAdd || kind == Kind::Subtract) {
            angle(take(value.child(0)), scale, mode);
            for (std::size_t i = 1; i < value.child_count(); ++i) {
                const auto child = take(value.child(i));
                if (kind == Kind::Subtract) angle(child, take(scale.negate(execution_)), mode);
                else angle(child, scale, mode);
            }
            return;
        }
        if (kind == Kind::Divide) {
            const auto divisor = take(value.child(1));
            if (const auto *n = number(divisor); n && n->is_finite() && !n->is_zero())
                return angle(take(value.child(0)), take(Number::divide(scale, *n, execution_)), mode);
        }
        if (kind == Kind::Multiply || kind == Kind::NaryMultiply) {
            auto factor = take(scale.exact_value(execution_));
            std::optional<Expression> rest;
            factors(value, factor, rest);
            if (!rest) mode.phase = take(Number::add(mode.phase, factor, execution_));
            else if (rest->kind() != Kind::Multiply) angle(*rest, factor, mode);
            else coordinate(*rest, factor, mode);
            return;
        }
        const auto &node = *lmcas::detail::ExpressionAccess::get(value);
        if (!node.has_symbol) {
            auto multiple = lmcas::detail::half_pi_multiple(value, execution_);
            if (!multiple) throw NotLaurent{};
            mode.turns = take(Number::add(mode.turns, take(Number::multiply(scale, *multiple, execution_)), execution_));
            return;
        }
        coordinate(value, scale, mode);
    }

    void negate_terms(Spectrum &terms) {
        for (auto &term : terms) for (auto &part : term.second)
            if (!part.is_zero()) part = take(part.negate(execution_));
    }

    void insert(Spectrum &terms, Mode mode, Coefficient coefficient) {
        if (coefficient[0].is_zero() && coefficient[1].is_zero()) return;
        if (!mode.turns.is_zero()) {
            auto whole = take(mode.turns.integer_image(Function::Floor, execution_));
            if (!whole.is_zero()) {
                mode.turns = take(Number::subtract(mode.turns, whole, execution_));
                auto parts = take(Number::integer_divmod(whole, small(4), execution_));
                const auto quadrant = (take(parts[1].to_i64(execution_)) + 4) % 4;
                if (quadrant % 2) std::swap(coefficient[0], coefficient[1]);
                if (quadrant == 1 || quadrant == 2) coefficient[0] = take(coefficient[0].negate(execution_));
                if (quadrant >= 2) coefficient[1] = take(coefficient[1].negate(execution_));
            }
        }
        auto [it, inserted] = terms.try_emplace(std::move(mode), std::move(coefficient));
        if (inserted) check_support(terms);
        else accumulate(terms, it, coefficient);
    }

    void check_support(const Spectrum &terms) {
        take(execution_.terms(terms.size()));
        // Don't expand a compact power or lacunary product into a spectrum
        // much larger than its input when structural simplification is available.
        if (terms.size() > support_limit_) throw NotLaurent{};
    }

    void accumulate(Spectrum &terms, Spectrum::iterator it, const Coefficient &coefficient) {
        auto &a = it->second;
        a = take(Number::complex_arithmetic(a[0], a[1], coefficient[0], coefficient[1], NumericBinary::Add, execution_));
        if (a[0].is_zero() && a[1].is_zero()) terms.erase(it);
    }

    Spectrum product(const Spectrum &left, const Spectrum &right) {
        Spectrum result(ModeOrder{&execution_});
        for (const auto &[x, a] : left) for (const auto &[y, b] : right) {
            take(execution_.step());
            Mode mode{{}, take(Number::add(x.phase, y.phase, execution_)),
                take(Number::add(x.turns, y.turns, execution_))};
            const auto count = std::max(x.frequency.size(), y.frequency.size());
            mode.frequency.reserve(count);
            for (std::size_t i = 0; i < count; ++i) {
                if (i >= x.frequency.size()) mode.frequency.push_back(take(y.frequency[i].exact_value(execution_)));
                else if (i >= y.frequency.size()) mode.frequency.push_back(take(x.frequency[i].exact_value(execution_)));
                else mode.frequency.push_back(take(Number::add(x.frequency[i], y.frequency[i], execution_)));
            }
            mode.trim();
            insert(result, std::move(mode),
                take(Number::complex_arithmetic(a[0], a[1], b[0], b[1], NumericBinary::Multiply, execution_)));
        }
        return result;
    }

    Execution &execution_;
    std::size_t support_limit_;
    std::vector<Expression> angles_;
};
} // namespace

std::optional<Expression> trig_polynomial(const Expression &value, Execution &execution) {
    try {
        Laurent work(execution, lmcas::detail::ExpressionAccess::get(value)->occurrences);
        return work.expression(work.read(value));
    } catch (const NotLaurent &) { return {}; }
}

bool trig_identity(const Expression &left, const Expression &right, Execution &execution) {
    try {
        Laurent work(execution, lmcas::detail::ExpressionAccess::get(left)->occurrences +
            lmcas::detail::ExpressionAccess::get(right)->occurrences);
        auto terms = work.read(left);
        work.combine(terms, work.read(right), true);
        work.reduce(terms);
        return terms.empty();
    } catch (const NotLaurent &) { return false; }
}

std::optional<Expression> fundamental_angle(const Expression &value, const Expression &variable, bool up_to_sign,
    Execution &execution) {
    try {
        Laurent work(execution, lmcas::detail::ExpressionAccess::get(value)->occurrences);
        return work.fundamental(work.read(value), variable, up_to_sign);
    } catch (const NotLaurent &) { return {}; }
}

Expression Reasoning::polynomial_identities(const Expression &value, std::vector<Radical> &radicals,
    bool quotients_only) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (value.precision() || value.binding_scope()) return value;
    if (const auto function = value.function()) {
        if (*function == Function::Tan || *function == Function::Cot ||
            *function == Function::Sec || *function == Function::Csc) {
            const auto argument = take(value.child(0));
            const bool cosine = *function == Function::Tan || *function == Function::Sec;
            const auto numerator = *function == Function::Tan || *function == Function::Cot ?
                take(apply(cosine ? Function::Sin : Function::Cos, argument, context())) :
                take(integer(1, context()));
            const auto denominator = take(apply(cosine ? Function::Cos : Function::Sin, argument, context()));
            return take(divide(numerator, denominator, context()));
        }
        if (quotients_only ||
            (*function != Function::Sqrt && *function != Function::Sin && *function != Function::Cos))
            return value;
        if (*function == Function::Sin && !lmcas::detail::ExpressionAccess::get(value)->has_symbol) {
            // Reducing a product can leave unpaired sin(t) and cos(t). Use a
            // single atom when sin(2t)/(1+cos(2t)) is an exact quadratic surd.
            const auto t = take(value.child(0));
            if (lmcas::detail::half_pi_multiple(t, execution_)) {
                const auto twice = take(add(t, t, context()));
                const auto sine = take(lmcas::detail::circular_image(Function::Sin, twice, execution_));
                if (sine.value && sine.sign && *sine.sign != 0) {
                    const auto cosine = take(apply(Function::Cos, twice, context()));
                    const auto denominator = take(add(take(integer(1, context())), cosine, context()));
                    const auto ratio = take(divide(*sine.value, denominator, context()));
                    if (auto scale = take(lmcas::detail::normalize_real_value(ratio, execution_)))
                        return take(multiply(std::move(*scale), take(apply(Function::Cos, t, context())), context()));
                }
            }
        }
    }
    std::vector<Expression> children;
    bool changed = false;
    for (std::size_t i = 0; i < value.child_count(); ++i) {
        const auto original = take(value.child(i));
        auto child = polynomial_identities(original, radicals, quotients_only);
        if (!changed && !same(child, original)) {
            changed = true;
            children.reserve(value.child_count());
            for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
        }
        if (changed) children.push_back(std::move(child));
    }
    auto result = changed ? rebuild(value, std::move(children)) : value;
    if (quotients_only) return result;
    if (result.function() == Function::Sqrt) return canonical_radical(result, radicals);
    if (result.kind() == Kind::Multiply || result.kind() == Kind::NaryMultiply) {
        if (result.kind() == Kind::Multiply)
            if (const auto identity = take(lmcas::detail::circular_product(
                take(result.child(0)), take(result.child(1)), execution_))) return *identity;
        if (auto first = circular_first(result, result)) {
            auto second = circular_partner(result, *first);
            const auto identity = take(lmcas::detail::circular_product(*first, *second, execution_));
            const auto rest = strip_factors(result, first, second);
            if (identity && (!rest || is(*rest, Property::Finite)))
                return rest ? take(multiply(*rest, *identity, context())) : *identity;
        }
    }
    if (result.kind() == Kind::Multiply && exponential_count(result) > 1) {
        std::optional<Expression> argument;
        auto rest = strip_exponentials(result, argument);
        const auto expanded = take(algebra::expand(*argument, context()));
        auto combined = take(apply(Function::Exp, expanded.expression(), context()));
        return rest ? take(multiply(*rest, combined, context())) : combined;
    }
    if (result.kind() != Kind::Power) return result;
    const auto base = take(result.child(0)), exponent = take(result.child(1));
    const auto properties = exponent.number_properties();
    if (base.function() == Function::Exp && properties && properties->finite && properties->integer)
        return take(apply(Function::Exp, take(multiply(take(base.child(0)), exponent, context())), context()));
    if ((base.function() != Function::Sin && base.function() != Function::Cos) ||
        !properties || !properties->finite ||
        !properties->integer || properties->signbit || properties->zero || number_is(exponent, 1))
        return result;
    const auto two = take(integer(2, context())), one = take(integer(1, context()));
    const auto argument = take(base.child(0));
    const auto shape = argument.shape();
    const bool structural = shape && shape->kind == ShapeKind::Scalar &&
        !argument.precision() && !argument.quantity();
    // The enclosing rewrite checks the domain of exact scalar identity trees.
    const auto binary = [&](Kind kind, const Expression &left, const Expression &right) {
        if (structural && (!lmcas::detail::number(left) || !lmcas::detail::number(right)))
            return take(lmcas::detail::make_compound(kind, {left, right}, 0, 0, 0, execution_));
        return take(lmcas::detail::binary(kind, left, right, execution_));
    };
    auto parts = take(lmcas::detail::Number::integer_divmod(
        *lmcas::detail::number(exponent), *lmcas::detail::number(two), execution_));
    const bool odd = !parts[1].is_zero();
    const auto doubled = binary(Kind::Multiply, two, argument);
    const auto cosine = structural && !lmcas::detail::number(doubled) ?
        take(lmcas::detail::make_compound(Kind::Call, doubled, 0, 0, 0, execution_, Function::Cos)) :
        take(apply(Function::Cos, doubled, context()));
    auto factor = binary(Kind::Divide, binary(
        base.function() == Function::Sin ? Kind::Subtract : Kind::Add, one, cosine), two);
    if (take(parts[0].compare(*lmcas::detail::number(one), execution_)) != 0)
        factor = binary(Kind::Power, factor, take(lmcas::detail::make_number(std::move(parts[0]), execution_)));
    return odd ? binary(Kind::Multiply, factor, base) : factor;
}

std::optional<Expression> Reasoning::circular_partner(const Expression &value, const Expression &factor) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (value.function() == Function::Sin || value.function() == Function::Cos)
        return value.function() != factor.function() && same(take(value.child(0)), take(factor.child(0))) ?
            std::optional<Expression>{value} : std::nullopt;
    if (value.kind() != Kind::Multiply && value.kind() != Kind::NaryMultiply) return std::nullopt;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (auto partner = circular_partner(take(value.child(i)), factor)) return partner;
    return std::nullopt;
}

std::optional<Expression> Reasoning::circular_first(const Expression &value, const Expression &product) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (value.function() == Function::Sin || value.function() == Function::Cos)
        return circular_partner(product, value) ? std::optional<Expression>{value} : std::nullopt;
    if (value.kind() != Kind::Multiply && value.kind() != Kind::NaryMultiply) return std::nullopt;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (auto first = circular_first(take(value.child(i)), product)) return first;
    return std::nullopt;
}

std::optional<Expression> Reasoning::strip_factors(const Expression &value, std::optional<Expression> &first,
    std::optional<Expression> &second) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (!first && !second) return value;
    if (first && same(value, *first)) {
        first.reset();
        return std::nullopt;
    }
    if (second && same(value, *second)) {
        second.reset();
        return std::nullopt;
    }
    if (value.kind() == Kind::NaryMultiply) {
        std::optional<Expression> rest;
        bool changed = false;
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            const auto child = take(value.child(i));
            auto factor = strip_factors(child, first, second);
            if (!changed && (!factor || !same(child, *factor))) {
                changed = true;
                for (std::size_t j = 0; j < i; ++j)
                    rest = rest ? take(multiply(*rest, take(value.child(j)), context())) : take(value.child(j));
            }
            if (changed && factor) rest = rest ? take(multiply(*rest, *factor, context())) : *factor;
        }
        return changed ? rest : std::optional<Expression>{value};
    }
    if (value.kind() != Kind::Multiply) return value;
    auto left = strip_factors(take(value.child(0)), first, second);
    auto right = strip_factors(take(value.child(1)), first, second);
    if (!left) return right;
    if (!right) return left;
    if (same(*left, take(value.child(0))) && same(*right, take(value.child(1)))) return value;
    return take(multiply(*left, *right, context()));
}

std::optional<Expression> Reasoning::sine_phase(const Expression &value) {
    if ((value.kind() != Kind::Add && value.kind() != Kind::Subtract) ||
        !(value.shape() == Shape{}) || has_approximation(value)) return {};
    const auto left = take(value.child(0)), right = take(value.child(1));
    const auto a = scale_basis(left), b = scale_basis(right);
    if (!((a.function() == Function::Sin && b.function() == Function::Cos) ||
          (a.function() == Function::Cos && b.function() == Function::Sin))) return {};
    const auto argument = take(a.child(0));
    if (!same(argument, take(b.child(0)))) return {};
    auto x = proportional(left, a), y = proportional(right, b);
    if (!x || !y || x->is_zero() || y->is_zero()) return {};
    if (value.kind() == Kind::Subtract) y = take(y->negate(execution_));
    if (a.function() == Function::Cos) std::swap(x, y);
    const auto sine = take(lmcas::detail::make_number(std::move(*x), execution_));
    const auto cosine = take(lmcas::detail::make_number(std::move(*y), execution_));
    auto square = take(add(take(multiply(sine, sine, context())), take(multiply(cosine, cosine, context())), context()));
    auto radius = take(apply(Function::Sqrt, std::move(square), context()));
    auto phase = take(apply(Function::Atan2, {cosine, sine}, context()));
    auto angle = take(add(argument, std::move(phase), context()));
    return take(multiply(std::move(radius), take(apply(Function::Sin, std::move(angle), context())), context()));
}

bool Reasoning::trig_pair(const Expression &a, const Expression &b, bool formal, std::vector<Condition> &conditions) {
    if (a.kind() != Kind::Power || b.kind() != Kind::Power ||
        !number_is(take(a.child(1)), 2) || !number_is(take(b.child(1)), 2)) return false;
    const auto left = take(a.child(0)), right = take(b.child(0));
    if (!((left.function() == Function::Sin && right.function() == Function::Cos) ||
          (left.function() == Function::Cos && right.function() == Function::Sin))) return false;
    const auto x = take(left.child(0));
    return same(x, take(right.child(0))) && require_finite(x, formal, conditions);
}

} // namespace lmcas::semantics::detail
