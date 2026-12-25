#include "reasoning.hpp"
#include <lmcas/algebra.hpp>
#include "core/profile.hpp"

namespace lmcas::semantics::detail {

std::optional<Expression> Reasoning::known_number(const Expression &symbol) {
    std::optional<Expression> result;
    const auto inspect = [&](const std::vector<Condition> &facts,
                             const lmcas::detail::AssumptionScope *frame) {
        for (const auto &fact : facts) {
            take(execution_.step());
            if (!((fact.property == Property::Nonzero && !fact.truth) ||
                  (fact.property == Property::Zero && fact.truth)) ||
                fact.subject.kind() != Kind::Subtract || !visible(fact.subject, frame) ||
                has_approximation(fact.subject)) continue;
            const auto left = take(fact.subject.child(0)), right = take(fact.subject.child(1));
            const auto *value = same(symbol, left) ? &right : same(symbol, right) ? &left : nullptr;
            const auto *number = value ? lmcas::detail::number(*value) : nullptr;
            if (!number || !number->is_finite() || !is(fact.subject, Property::Zero)) continue;
            if (result && take(numeric_compare(*result, *value, context())) != 0)
                throw Failure{ErrorCode::ConflictingRules, "conflicting exact numeric hypotheses"};
            result = *value;
        }
    };
    if (facts_) inspect(*facts_, scoped_facts_.scope());
    for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.scope(); scope = scope->parent())
        if (scope->conditions()) inspect(*scope->conditions(), scope);
    return result;
}

bool Reasoning::zero_premise(const Expression &value) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    if (const auto *number = lmcas::detail::number(value)) return number->is_zero();
    const auto matches = [&](const std::vector<Condition> &facts,
                             const lmcas::detail::AssumptionScope *frame) {
        for (const auto &fact : facts) {
            take(execution_.step());
            if (!fact.scope && fact.truth && fact.property == Property::Zero &&
                structural_hash(value) == structural_hash(fact.subject) &&
                same(value, fact.subject) && visible(fact.subject, frame)) return true;
        }
        return false;
    };
    if (zero_facts_ && matches(*facts_, scoped_facts_.scope())) return true;
    for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.scope(); scope = scope->parent())
        if (scope->conditions() && matches(*scope->conditions(), scope)) return true;
    if (value.kind() == Kind::Negate) return zero_premise(take(value.child(0)));
    if (value.kind() == Kind::Power) {
        const auto exponent = take(value.child(1));
        const auto *number = lmcas::detail::number(exponent);
        if (number && number->is_finite() && number->is_integer() &&
            !number->is_negative() && !number->is_zero())
            return zero_premise(take(value.child(0)));
    }
    return false;
}

bool Reasoning::nonzero_factor(const Expression &source, const Expression &factor) {
    LMCAS_PROFILE_SCOPE(NonzeroFactor);
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    if (structural_hash(source) == structural_hash(factor) && same(source, factor)) return true;
    if (!source.shape() || source.shape()->kind != ShapeKind::Scalar) return false;
    const auto kind = source.kind();
    if (kind == Kind::Multiply || kind == Kind::Divide) {
        if (nonzero_factor(take(source.child(0)), factor) || nonzero_factor(take(source.child(1)), factor)) return true;
    } else if (kind == Kind::Negate) {
        if (nonzero_factor(take(source.child(0)), factor)) return true;
    } else if (kind == Kind::Power) {
        const auto exponent = take(source.child(1));
        const auto *number = lmcas::detail::number(exponent);
        if (number && number->is_finite() &&
            nonzero_factor(take(source.child(0)), factor)) return true;
    } else if ((source.function() == Function::Sqrt || source.function() == Function::Abs) &&
               nonzero_factor(take(source.child(0)), factor)) return true;
    if (has_approximation(source) || has_approximation(factor)) return false;
    if (kind == Kind::Add || kind == Kind::Subtract) {
        const auto left = take(source.child(0)), right = take(source.child(1));
        if (zero_premise(left) && nonzero_factor(right, factor)) return true;
        if (zero_premise(right) && nonzero_factor(left, factor)) return true;
    }
    if ((kind == Kind::Add || kind == Kind::Subtract) &&
        (factor.kind() == Kind::Add || factor.kind() == Kind::Subtract)) {
        const auto bases = square_difference_bases(kind, take(source.child(0)), take(source.child(1)));
        if (bases) {
            for (const bool reverse : {false, true}) {
                const auto left = proportional(bases->first, take(factor.child(reverse ? 1 : 0)));
                if (!left || left->is_zero()) continue;
                const auto right = proportional(bases->second, take(factor.child(reverse ? 0 : 1)));
                if (right && (take(left->compare(*right, execution_)) == 0 ||
                    take(left->compare(take(right->negate(execution_)), execution_)) == 0)) return true;
            }
        }
    }
    const auto scale = proportional(source, factor);
    return scale && !scale->is_zero();
}

const Expression *Reasoning::expanded_hypothesis(const Expression &value) {
    LMCAS_PROFILE_SCOPE(ExpandedHypothesis);
    auto &entry = cached(value);
    if (!entry.expanded) {
        entry.expanded = true;
        auto expanded = algebra::expand(value, context());
        if (!expanded) {
            if (expanded.error().code == ErrorCode::Domain) return nullptr;
            throw expanded.error();
        }
        if (expanded.value().conditions().empty()) entry.expansion = expanded.value().expression();
    }
    return entry.expansion ? &*entry.expansion : nullptr;
}

bool Reasoning::same_polynomial(const Expression &left, const Expression &right,
    const lmcas::detail::AssumptionScope *frame) {
    LMCAS_PROFILE_SCOPE(SamePolynomial);
    if (!left.child_count() || !right.child_count()) return false;
    const auto a_shape = polynomial_shape(left), b_shape = polynomial_shape(right);
    const auto sqrt_mask = std::uint64_t{1} << (static_cast<unsigned>(Function::Sqrt) % 64);
    const auto mismatch = a_shape.functions ^ b_shape.functions;
    if (a_shape.piecewise || b_shape.piecewise || (mismatch & ~sqrt_mask) ||
        a_shape.constant != b_shape.constant) return false;
    if (has_approximation(left) || has_approximation(right) || !visible(right, frame)) return false;
    // Nested expansion queries share the hypothesis guard within this environment.
    struct Guard {
        bool &active;
        ~Guard() { active = false; }
    } guard{matching_hypothesis_};
    matching_hypothesis_ = true;
    if (mismatch) {
        // Collecting a product can remove paired roots from a premise,
        // while its consumer still constructs the uncollected polynomial.
        const bool on_left = (a_shape.functions & sqrt_mask) != 0;
        const auto reduced = normalize_scalar(on_left ? left : right, execution_, Normalization::AfterRewrite);
        return equal(reduced, on_left ? right : left) && is(right, Property::Finite);
    }
    // A common radical basis gives domain premises the same exact
    // polynomial certificate as ordinary expressions.
    const auto a_residue = polynomial_residue(left), b_residue = polynomial_residue(right);
    const bool different = a_residue && b_residue && a_residue != b_residue;
    if (different && !(a_shape.functions & sqrt_mask)) return false;
    if (!is(right, Property::Finite)) return false;
    if (!different) {
        const auto *a = expanded_hypothesis(left), *b = expanded_hypothesis(right);
        if (a && b && equal(*a, *b)) return true;
    }
    if (!(a_shape.functions & sqrt_mask)) return false;
    std::vector<Radical> radicals;
    auto a = rational_radicals(left, radicals), b = rational_radicals(right, radicals);
    if (same(left, a) && same(right, b)) return false;
    std::vector<Condition> conditions;
    const auto difference = take(lmcas::detail::make_compound(
        Kind::Subtract, {a, b}, 0, 0, 0, execution_));
    const auto numerator = cleared_numerator(difference);
    const auto expanded = take(algebra::expand(numerator ? *numerator : difference, context()));
    if (!expanded.conditions().empty()) return false;
    const auto normalized = rewrite(expanded.expression(), true, conditions);
    return conditions.empty() && number_is(normalized, 0);
}

bool Reasoning::visible(const Expression &expression, const lmcas::detail::AssumptionScope *frame) {
    if (!frame) frame = scoped_facts_.base_scope();
    const auto *current = lmcas::detail::AssumptionScope::current(context());
    auto scope = current;
    while (scope != frame && !scope->variable()) scope = scope->parent();
    if (scope == frame) return true;
    auto &entry = cached(expression);
    if (entry.visible && entry.visibility_scope == current && entry.visibility_frame == frame)
        return *entry.visible;
    entry.visibility_scope = current;
    entry.visibility_frame = frame;
    for (; scope != frame; scope = scope->parent())
        if (scope->variable() &&
            take(lmcas::detail::occurs_free(expression, *scope->variable(), execution_))) {
            entry.visible = false;
            return false;
        }
    entry.visible = true;
    return true;
}

bool Reasoning::visible(const Condition &condition) {
    if (!condition.scope) return visible(condition.subject);
    const auto *frame = scoped_facts_.base_scope();
    for (auto scope = lmcas::detail::AssumptionScope::current(context());
         scope != frame; scope = scope->parent())
        if (scope->variable() &&
            take(detail::condition_occurs_free(condition, *scope->variable(), execution_))) return false;
    return true;
}

std::optional<int> Reasoning::shift_order(const Expression &expression, const Expression &premise) {
    const Expression *left = &expression, *right = &premise;
    const lmcas::detail::Number *a = nullptr, *b = nullptr;
    bool subtract_a = false, subtract_b = false;
    const auto split = [](const Expression &value, const Expression *&base,
                          const lmcas::detail::Number *&offset, bool &subtract) {
        if (value.kind() != Kind::Add && value.kind() != Kind::Subtract) return;
        const auto &children = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(value))->children;
        offset = lmcas::detail::number(children[1]);
        if (offset) {
            base = &children[0];
            subtract = value.kind() == Kind::Subtract;
        } else if (value.kind() == Kind::Add) {
            offset = lmcas::detail::number(children[0]);
            if (offset) base = &children[1];
        }
    };
    split(expression, left, a, subtract_a);
    split(premise, right, b, subtract_b);
    if ((!a && !b) || (a && (!a->is_finite() || a->is_approximate())) ||
        (b && (!b->is_finite() || b->is_approximate())) || !same(*left, *right)) return {};
    if (!a || a->is_zero())
        return !b || b->is_zero() ? 0 : b->is_negative() != subtract_b ? 1 : -1;
    if (!b || b->is_zero()) return a->is_negative() != subtract_a ? -1 : 1;
    const auto order = subtract_a == subtract_b ? take(a->compare(*b, execution_)) :
        take(a->compare(take(b->negate(execution_)), execution_));
    return subtract_a ? -order : order;
}

} // namespace lmcas::semantics::detail
