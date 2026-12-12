#include <lmcas/algebra.hpp>

#include <map>
#include <unordered_map>

#include "expression_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"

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

private:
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
        const auto found = exact_.find(node);
        if (found != exact_.end()) return found->second;
        bool result = value.precision() == 0 && value.kind() != Kind::Approximate &&
            !detail::binding_variable(value);
        if (const auto *number = detail::number(value)) result &= number->is_finite();
        for (std::size_t i = 0; result && i < value.child_count(); ++i)
            result = exact_tree(take(value.child(i)));
        exact_.emplace(node, result);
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
        const auto expand_child = [&](std::size_t index) {
            const auto child = take(value.child(index));
            if (!binding || index != scope->body_child) return visit(child);
            detail::AssumptionScope assumptions(context(), *binding, scope->domain);
            Expansion local(context());
            auto result = local.visit(child);
            unresolved_ |= local.unresolved();
            return result;
        };
        if (value.child_count() <= 2) {
            auto left = expand_child(0);
            if (value.child_count() == 1) {
                if (same(left, take(value.child(0)))) return value;
                return take(detail::rebuild_structure(value, {std::move(left)}, execution_));
            }
            auto right = expand_child(1);
            if (same(left, take(value.child(0))) && same(right, take(value.child(1)))) return value;
            return take(detail::rebuild_structure(value, {std::move(left), std::move(right)}, execution_));
        }
        std::vector<Expression> result;
        result.reserve(value.child_count());
        bool changed = false;
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            auto child = take(value.child(i));
            auto expanded = expand_child(i);
            changed |= !same(child, expanded);
            result.push_back(std::move(expanded));
        }
        return changed ? take(detail::rebuild_structure(value, std::move(result), execution_)) : value;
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
    Polynomial leaf(const Expression &value) {
        if (take(detail::numeric_parts(value, execution_)).real) return constant(value);
        auto result = polynomial();
        append(result, {{atom(value), one_}}, one_);
        return result;
    }
    void append(Polynomial &result, Monomial factors, Expression coefficient) {
        take(execution_.step());
        if (is_zero(coefficient)) return;
        auto found = result.lower_bound(factors);
        if (found != result.end() && !result.key_comp()(factors, found->first)) {
            auto sum = binary(Kind::Add, found->second, coefficient);
            if (is_zero(sum)) result.erase(found);
            else found->second = std::move(sum);
            return;
        }
        take(execution_.terms(result.size() + 1));
        result.emplace_hint(found, std::move(factors), std::move(coefficient));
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
                auto coefficient = is_one(left.second) ? right.second :
                    is_one(right.second) ? left.second : binary(Kind::Multiply, left.second, right.second);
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

    Polynomial collect(const Expression &value, bool known_finite = false) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!arithmetic(value.kind())) return leaf(children(value));
        if (!known_finite && !eligible(value)) return leaf(visit(value));
        const auto left = take(value.child(0));
        if (value.kind() == Kind::Negate) {
            auto result = collect(left, true);
            for (auto &term : result)
                term.second = take(detail::unary(Kind::Negate, term.second, 0, execution_));
            return result;
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::NaryAdd || value.kind() == Kind::Subtract) {
            auto result = collect(left, true);
            for (std::size_t i = 1; i < value.child_count(); ++i) {
                auto other = collect(take(value.child(i)), true);
                for (auto &term : other) {
                    if (value.kind() == Kind::Subtract)
                        term.second = take(detail::unary(Kind::Negate, term.second, 0, execution_));
                    append(result, term.first, std::move(term.second));
                }
            }
            return result;
        }
        if (value.kind() == Kind::Multiply || value.kind() == Kind::NaryMultiply) {
            auto result = collect(left, true);
            for (std::size_t i = 1; i < value.child_count(); ++i)
                result = product(result, collect(take(value.child(i)), true));
            return result;
        }
        const auto right = take(value.child(1));
        if (value.kind() == Kind::Divide && proven(right, Property::Nonzero)) {
            auto numerator = collect(left, true);
            const auto divisor = children(right);
            auto inverse = leaf(binary(Kind::Divide, one_, divisor));
            return product(numerator, inverse);
        }
        if (value.kind() == Kind::Power) {
            const auto *exponent = detail::number(right);
            if (exponent && exponent->is_integer() && !exponent->is_negative() &&
                (!exponent->is_zero() || proven(left, Property::Nonzero)))
                return integer_power(collect(left, !exponent->is_zero()), right);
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
    Expression emit(const Polynomial &polynomial) {
        if (polynomial.empty()) return zero_;
        std::vector<Expression> terms;
        terms.reserve(polynomial.size());
        for (const auto &term : polynomial) {
            take(execution_.step());
            if (term.first.empty()) {
                terms.push_back(term.second);
                continue;
            }
            const bool unit_coefficient = is_one(term.second);
            std::vector<Expression> values;
            values.reserve(term.first.size() + !unit_coefficient);
            if (!unit_coefficient) values.push_back(term.second);
            for (const auto &factor : term.first) {
                take(execution_.step());
                const auto &base = atoms_[factor.atom];
                values.push_back(is_one(factor.exponent) ? base : binary(Kind::Power, base, factor.exponent));
            }
            terms.push_back(join(Kind::Multiply, values, 0, values.size()));
        }
        return join(Kind::Add, terms, 0, terms.size());
    }

    Execution execution_;
    Expression zero_, one_, two_;
    bool unresolved_ = false;
    std::unordered_map<const detail::Node *, bool> exact_;
    std::unordered_map<const detail::Node *, bool> eligible_;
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
