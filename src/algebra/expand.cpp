#include <lmcas/algebra.hpp>

#include <map>
#include <unordered_map>

#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

namespace lmcas::algebra {
namespace {
using detail::Execution;
using detail::Recursion;
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

struct Factor {
    std::size_t atom;
    Expression exponent;
};
using Monomial = std::vector<Factor>;

struct MonomialLess {
    Execution *execution;

    bool operator()(const Monomial &a, const Monomial &b) const {
        const auto count = std::min(a.size(), b.size());
        for (std::size_t i = 0; i < count; ++i) {
            take(execution->step());
            if (a[i].atom != b[i].atom) return a[i].atom < b[i].atom;
            if (detail::ExpressionAccess::get(a[i].exponent) == detail::ExpressionAccess::get(b[i].exponent))
                continue;
            const auto order = take(detail::number(a[i].exponent)->compare(
                *detail::number(b[i].exponent), *execution));
            if (order != 0) return order < 0;
        }
        return a.size() < b.size();
    }
};
using Polynomial = std::map<Monomial, Expression, MonomialLess>;

bool arithmetic(Kind kind) {
    return kind == Kind::Add || kind == Kind::Subtract || kind == Kind::Multiply ||
           kind == Kind::NaryAdd || kind == Kind::NaryMultiply ||
           kind == Kind::Divide || kind == Kind::Negate || kind == Kind::Power;
}

class Expansion {
public:
    explicit Expansion(Context &context)
        : execution_(context), zero_(take(integer(0, context))),
          one_(take(integer(1, context))), two_(take(integer(2, context))) {}

    Expression visit(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.kind() == Kind::Approximate) {
            unresolved_ = true;
            return value;
        }
        if (value.child_count() == 0) return value;
        if (arithmetic(value.kind())) {
            if (eligible(value)) {
                auto result = emit(collect(value, true));
                return same(value, result) ? value : result;
            }
            unresolved_ = true;
        }
        return children(value);
    }

    bool unresolved() const noexcept { return unresolved_; }

    Expression combine(const Expression &value) {
        if (value.kind() == Kind::NaryAdd) {
            // A flat sum of distinct atoms needs neither monomials nor a rebuild.
            const auto &terms = detail::compound(*detail::ExpressionAccess::get(value))->children;
            for (const auto &term : terms) {
                take(execution_.step());
                if (arithmetic(term.kind()) || term.kind() == Kind::Number || term.kind() == Kind::Complex) break;
                const auto next = atoms_.size();
                if (atom(term) != next) break;
            }
            if (atoms_.size() == terms.size()) return value;
        }
        auto terms = collect(value, true, Mode::Sum);
        return combined_ ? emit(terms, true) : value;
    }

private:
    enum class Mode { Expand, Sum, Factor };
    Context &context() { return execution_.context(); }
    Polynomial polynomial() { return Polynomial(MonomialLess{&execution_}); }
    bool same(const Expression &a, const Expression &b) {
        return take(detail::structural_equal(a, b, execution_));
    }
    bool is_zero(const Expression &value) {
        const auto parts = take(detail::numeric_parts(value, execution_));
        return parts.real && parts.real->is_zero() &&
            (!parts.imaginary || parts.imaginary->is_zero());
    }
    bool is_one(const Expression &value) {
        if (detail::ExpressionAccess::get(value) == detail::ExpressionAccess::get(one_)) return true;
        const auto *number = detail::number(value);
        return number && take(number->compare(*detail::number(one_), execution_)) == 0;
    }
    Expression binary(Kind kind, const Expression &a, const Expression &b) {
        if (detail::ExpressionAccess::get(a)->has_quantity ||
            detail::ExpressionAccess::get(b)->has_quantity ||
            (take(detail::numeric_parts(a, execution_)).real &&
             take(detail::numeric_parts(b, execution_)).real))
            return take(detail::binary(kind, a, b, execution_));
        // Collection retains the exact scalar domain; new powers have positive
        // integer exponents and reciprocals have a proven nonzero divisor.
        // Rebuilding these intermediates must not restart semantic inference.
        return take(detail::make_compound(kind, {a, b}, 0, 0, 0, execution_));
    }
    bool proven(const Expression &value, Property property) {
        return take(semantics::query(value, property, context())).verdict() == Verdict::Proven;
    }

    bool exact_tree(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        const auto *node = detail::ExpressionAccess::get(value);
        if (node->has_approximation || detail::is_binding(node->kind)) return false;
        if (const auto *number = detail::number(value)) return number->is_finite();
        if (node->kind == Kind::Symbol) return true;
        const bool shared = detail::ExpressionAccess::shared(value);
        if (shared) {
            const auto found = exact_.find(node);
            if (found != exact_.end()) return found->second;
        }
        bool result = true;
        for (const auto &child : detail::compound(*node)->children) {
            if (!exact_tree(child)) { result = false; break; }
        }
        if (shared) exact_.emplace(node, result);
        return result;
    }
    bool eligible(const Expression &value) {
        const auto *node = detail::ExpressionAccess::get(value);
        const auto found = eligible_.find(node);
        if (found != eligible_.end()) return found->second;
        // Binding bodies use their own Expansion and its local proof cache.
        const bool result = value.shape() == Shape{} && exact_tree(value) &&
            proven(value, Property::Defined) && proven(value, Property::Finite);
        eligible_.emplace(node, result);
        return result;
    }

    Expression children(const Expression &value) {
        if (value.child_count() == 0) return value;
        const auto *binding = detail::binding_variable(value);
        const auto scope = value.binding_scope();
        const auto &source = detail::compound(*detail::ExpressionAccess::get(value))->children;
        const auto expand_child = [&](std::size_t index) {
            const auto &child = source[index];
            if (!binding || index != scope->body_child) {
                if (!child.child_count() || !detail::ExpressionAccess::shared(child)) return visit(child);
                const auto *node = detail::ExpressionAccess::get(child);
                const auto found = expanded_.find(node);
                if (found != expanded_.end()) {
                    take(execution_.step());
                    return found->second;
                }
                auto result = visit(child);
                expanded_.emplace(node, result);
                return result;
            }
            detail::AssumptionScope assumptions(context(), *binding, scope->domain);
            Expansion local(context());
            auto result = local.visit(child);
            unresolved_ |= local.unresolved();
            return result;
        };
        if (value.child_count() <= 2) {
            auto left = expand_child(0);
            if (value.child_count() == 1) {
                if (same(left, source[0])) return value;
                return take(detail::rebuild_structure(value, {std::move(left)}, execution_));
            }
            auto right = expand_child(1);
            if (same(left, source[0]) && same(right, source[1])) return value;
            return take(detail::rebuild_structure(value, {std::move(left), std::move(right)}, execution_));
        }
        std::vector<Expression> result;
        for (std::size_t i = 0; i < source.size(); ++i) {
            auto expanded = expand_child(i);
            if (result.empty()) {
                if (same(source[i], expanded)) continue;
                result.reserve(source.size());
                for (std::size_t j = 0; j < i; ++j) result.push_back(source[j]);
            }
            result.push_back(std::move(expanded));
        }
        return result.empty() ? value : take(detail::rebuild_structure(value, std::move(result), execution_));
    }

    std::size_t atom(const Expression &value) {
        const auto hash = structural_hash(value);
        const auto range = atom_ids_.equal_range(hash);
        for (auto it = range.first; it != range.second; ++it) {
            take(execution_.step());
            if (same(atoms_[it->second], value)) return it->second;
        }
        take(execution_.nodes(atoms_.size() + 1));
        const auto id = atoms_.size();
        atoms_.push_back(value);
        atom_ids_.emplace(hash, id);
        return id;
    }
    Polynomial constant(const Expression &value) {
        auto result = polynomial();
        append(result, {}, value);
        return result;
    }
    void append_leaf(Polynomial &result, const Expression &value, bool negative) {
        const bool numeric = take(detail::numeric_parts(value, execution_)).real != nullptr;
        auto coefficient = numeric ? value : one_;
        if (negative) coefficient = take(detail::unary(Kind::Negate, coefficient, 0, execution_));
        if (numeric) append(result, {}, std::move(coefficient));
        else append(result, {{atom(value), one_}}, std::move(coefficient));
    }
    Polynomial leaf(const Expression &value) {
        auto result = polynomial();
        append_leaf(result, value, false);
        return result;
    }
    void multiply_term(Polynomial &terms, const Polynomial &factor) {
        // First-seen atoms are numbered in traversal order. Append a disjoint
        // suffix without copying all the powers in the left-hand monomial.
        if (terms.size() == 1 && factor.size() == 1) {
            const auto &prefix = terms.begin()->first;
            const auto &[suffix, coefficient] = *factor.begin();
            if (!suffix.empty() && (prefix.empty() || prefix.back().atom < suffix.front().atom) &&
                is_one(coefficient)) {
                take(execution_.nodes(prefix.size() + suffix.size()));
                take(execution_.step(suffix.size()));
                auto term = terms.extract(terms.begin());
                term.key().insert(term.key().end(), suffix.begin(), suffix.end());
                terms.insert(std::move(term));
                return;
            }
        }
        terms = product(terms, factor);
    }
    void accumulate(Polynomial &result, Polynomial::iterator found, const Expression &coefficient) {
        combined_ = true;
        auto sum = binary(Kind::Add, found->second, coefficient);
        if (is_zero(sum)) result.erase(found);
        else found->second = std::move(sum);
    }
    void append(Polynomial &result, Monomial factors, Expression coefficient) {
        take(execution_.step());
        if (is_zero(coefficient)) {
            combined_ = true;
            return;
        }
        auto found = result.lower_bound(factors);
        if (found != result.end() && !result.key_comp()(factors, found->first)) {
            accumulate(result, found, coefficient);
            return;
        }
        take(execution_.terms(result.size() + 1));
        result.emplace_hint(found, std::move(factors), std::move(coefficient));
    }
    void merge(Polynomial &result, Polynomial other, bool subtract) {
        // Keep the larger accumulator for either association of an exact sum.
        if (!subtract && result.size() < other.size()) result.swap(other);
        while (!other.empty()) {
            take(execution_.step());
            auto term = other.extract(other.begin());
            if (subtract) term.mapped() = take(detail::unary(Kind::Negate, term.mapped(), 0, execution_));
            const auto found = result.lower_bound(term.key());
            if (found != result.end() && !result.key_comp()(term.key(), found->first))
                accumulate(result, found, term.mapped());
            else {
                take(execution_.terms(result.size() + 1));
                result.insert(found, std::move(term));
            }
        }
    }
    Monomial factors(const Monomial &a, const Monomial &b) {
        Monomial result;
        result.reserve(std::max(a.size(), b.size()));
        std::size_t i = 0, j = 0;
        while (i < a.size() || j < b.size()) {
            take(execution_.step());
            take(execution_.nodes(result.size() + 1));
            if (j == b.size() || (i < a.size() && a[i].atom < b[j].atom)) result.push_back(a[i++]);
            else if (i == a.size() || b[j].atom < a[i].atom) result.push_back(b[j++]);
            else {
                combined_ = true;
                result.push_back({a[i].atom, binary(Kind::Add, a[i].exponent, b[j].exponent)});
                ++i;
                ++j;
            }
        }
        return result;
    }
    Polynomial product(const Polynomial &a, const Polynomial &b) {
        auto result = polynomial();
        for (const auto &left : a) {
            for (const auto &right : b) {
                take(execution_.step());
                auto coefficient = left.second;
                if (is_one(left.second)) coefficient = right.second;
                else if (!is_one(right.second)) {
                    combined_ = true;
                    coefficient = binary(Kind::Multiply, left.second, right.second);
                }
                append(result, factors(left.first, right.first), std::move(coefficient));
            }
        }
        return result;
    }
    Expression coefficient_power(Expression base, Expression exponent) {
        if (is_one(base)) return one_;
        if (detail::number(base)) return binary(Kind::Power, base, exponent);
        auto result = one_;
        while (!is_zero(exponent)) {
            take(execution_.step());
            auto half = binary(Kind::Divide, exponent, two_);
            if (!detail::number(half)->is_integer()) {
                result = is_one(result) ? base : binary(Kind::Multiply, result, base);
                half = binary(Kind::Divide, binary(Kind::Subtract, exponent, one_), two_);
            }
            exponent = std::move(half);
            if (!is_zero(exponent)) base = binary(Kind::Multiply, base, base);
        }
        return result;
    }
    Polynomial integer_power(Polynomial base, Expression exponent) {
        if (is_zero(exponent)) return constant(one_);
        if (base.empty()) return base;
        if (is_one(exponent)) return base;
        // A monomial stays a monomial even when its degree exceeds a machine
        // integer. Only actual expansion, not degree, consumes term capacity.
        if (base.size() == 1) {
            const auto &term = *base.begin();
            Monomial powers;
            powers.reserve(term.first.size());
            for (const auto &factor : term.first) {
                take(execution_.step());
                powers.push_back({factor.atom, binary(Kind::Multiply, factor.exponent, exponent)});
            }
            auto result = polynomial();
            append(result, std::move(powers), coefficient_power(term.second, exponent));
            return result;
        }
        auto result = constant(one_);
        while (!is_zero(exponent)) {
            take(execution_.step());
            auto half = binary(Kind::Divide, exponent, two_);
            if (!detail::number(half)->is_integer()) {
                result = product(result, base);
                half = binary(Kind::Divide, binary(Kind::Subtract, exponent, one_), two_);
            }
            exponent = std::move(half);
            if (!is_zero(exponent)) base = product(base, base);
        }
        return result;
    }

    // Collection mutates its accumulator. An external handle can also raise
    // use_count, so save a polynomial only on an actual second visit.
    Polynomial collect_child(const Expression &child, Mode mode) {
        if (!arithmetic(child.kind()) || !detail::ExpressionAccess::shared(child))
            return collect(child, true, mode);
        auto &cache = collected_[static_cast<unsigned>(mode)];
        const auto *node = detail::ExpressionAccess::get(child);
        const auto entry = cache.try_emplace(node);
        if (entry.second) return collect(child, true, mode);
        auto &saved = entry.first->second;
        if (!saved) saved = collect(child, true, mode);
        take(execution_.step(1 + saved->size()));
        return *saved;
    }

    Polynomial collect(const Expression &value, bool known_finite = false, Mode mode = Mode::Expand) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        const auto kind = value.kind();
        if (mode != Mode::Expand) {
            // Ordinary arithmetic collects a sum of monomials. A sum inside
            // a factor, and the base of a power, each remain a single atom.
            if (kind == Kind::Power) {
                const auto exponent = take(value.child(1));
                const auto *number = detail::number(exponent);
                if (number && number->is_integer() && !number->is_negative() && !number->is_zero()) {
                    auto result = polynomial();
                    append(result, {{atom(take(value.child(0))), exponent}}, one_);
                    return result;
                }
                return leaf(value);
            }
            if (mode == Mode::Factor && is_one(value)) combined_ = true;
            if (!arithmetic(kind) || (mode == Mode::Factor &&
                (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::NaryAdd)))
                return leaf(value);
        }
        if (!arithmetic(value.kind())) return leaf(children(value));
        if (!known_finite && !eligible(value)) return leaf(visit(value));
        const auto &operands = detail::compound(*detail::ExpressionAccess::get(value))->children;
        const auto &left = operands[0];
        if (value.kind() == Kind::Negate) {
            auto result = collect_child(left, mode);
            for (auto &term : result)
                term.second = take(detail::unary(Kind::Negate, term.second, 0, execution_));
            return result;
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::NaryAdd || value.kind() == Kind::Subtract) {
            auto result = collect_child(left, mode);
            for (std::size_t i = 1; i < operands.size(); ++i) {
                const auto &child = operands[i];
                if (mode == Mode::Sum && !arithmetic(child.kind())) {
                    append_leaf(result, child, kind == Kind::Subtract);
                    continue;
                }
                merge(result, collect_child(child, mode), kind == Kind::Subtract);
            }
            return result;
        }
        if (value.kind() == Kind::Multiply || value.kind() == Kind::NaryMultiply) {
            const auto child_mode = mode == Mode::Expand ? Mode::Expand : Mode::Factor;
            auto result = collect_child(left, child_mode);
            for (std::size_t i = 1; i < operands.size(); ++i)
                multiply_term(result, collect_child(operands[i], child_mode));
            return result;
        }
        const auto &right = operands[1];
        if (mode != Mode::Expand) {
            if (kind != Kind::Divide || !detail::number(right)) return leaf(value);
            auto numerator = collect_child(left, Mode::Factor);
            return product(numerator, leaf(binary(Kind::Divide, one_, right)));
        }
        if (value.kind() == Kind::Divide && proven(right, Property::Nonzero)) {
            auto numerator = collect_child(left, Mode::Expand);
            const auto divisor = children(right);
            auto inverse = leaf(binary(Kind::Divide, one_, divisor));
            return product(numerator, inverse);
        }
        if (value.kind() == Kind::Power) {
            const auto *exponent = detail::number(right);
            if (exponent && exponent->is_integer() && !exponent->is_negative() &&
                (!exponent->is_zero() || proven(left, Property::Nonzero)))
                return integer_power(exponent->is_zero() ? collect(left) : collect_child(left, Mode::Expand), right);
        }
        // Fractional/negative principal powers are atoms, not exponent laws.
        unresolved_ = true;
        return leaf(children(value));
    }

    Expression join(Kind kind, const std::vector<Expression> &values, std::size_t begin, std::size_t end) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (end - begin == 1) return values[begin];
        const auto middle = begin + (end - begin) / 2;
        auto left = join(kind, values, begin, middle);
        auto right = join(kind, values, middle, end);
        return binary(kind, left, right);
    }
    Expression emit(const Polynomial &polynomial, bool compact = false) {
        if (polynomial.empty()) return zero_;
        std::vector<Expression> terms;
        terms.reserve(polynomial.size());
        std::vector<Expression> values;
        for (const auto &term : polynomial) {
            take(execution_.step());
            if (term.first.empty()) {
                terms.push_back(term.second);
                continue;
            }
            const bool unit_coefficient = is_one(term.second);
            values.clear();
            values.reserve(term.first.size() + !unit_coefficient);
            if (!unit_coefficient) values.push_back(term.second);
            for (const auto &factor : term.first) {
                take(execution_.step());
                const auto &base = atoms_[factor.atom];
                if (compact && base.function() == Function::Sqrt && same(factor.exponent, two_))
                    values.push_back(take(base.child(0)));
                else
                    values.push_back(is_one(factor.exponent) ? base : binary(Kind::Power, base, factor.exponent));
            }
            terms.push_back(join(Kind::Multiply, values, 0, values.size()));
        }
        return join(Kind::Add, terms, 0, terms.size());
    }

    Execution execution_;
    Expression zero_, one_, two_;
    bool unresolved_ = false;
    bool combined_ = false;
    std::unordered_map<const detail::Node *, bool> exact_;
    std::unordered_map<const detail::Node *, bool> eligible_;
    std::unordered_map<const detail::Node *, Expression> expanded_;
    std::unordered_map<const detail::Node *, std::optional<Polynomial>> collected_[3];
    std::vector<Expression> atoms_;
    std::unordered_multimap<std::uint64_t, std::size_t> atom_ids_;
};
} // namespace

Outcome<Result> expand(Expression input, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> {
        try {
            Execution execution(context);
            take(execution.step());
            take(detail::measure(input, execution));
            Expansion expansion(context);
            auto result = expansion.visit(input);
            take(detail::measure(result, execution));
            const auto kind = expansion.unresolved() && result.child_count() != 0 ?
                ResultKind::Unevaluated : ResultKind::Value;
            return Access::result(kind, std::move(result), {});
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace lmcas::algebra

namespace lmcas::semantics::detail {
Outcome<Expression> collect_terms(const Expression &value, Context &context) {
    try {
        return algebra::Expansion(context).combine(value);
    } catch (const Failure &failure) {
        return failure;
    }
}
} // namespace lmcas::semantics::detail
