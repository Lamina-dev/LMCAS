#include "semantic_tasks_internal.hpp"
#include <lmcas/rules.hpp>
#include <algorithm>

namespace lmcas::semantics::detail {
thread_local const ScopedFacts *ScopedFacts::active_ = nullptr;

const ScopedFacts *ScopedFacts::current(Context &context) noexcept {
    for (auto frame = active_; frame; frame = frame->parent_)
        if (&frame->context_ == &context) return frame;
    return nullptr;
}
ScopedFacts::ScopedFacts(Context &context, const std::vector<Condition> &roots, const std::vector<Condition> &facts)
    : context_(context), parent_(active_), scope_(lmcas::detail::AssumptionScope::current(context)),
      base_scope_(scope_), roots_(&roots), facts_(&facts) {
    active_ = this;
}
ScopedFacts::ScopedFacts(Context &context)
    : context_(context), parent_(active_), scope_(lmcas::detail::AssumptionScope::current(context)) {
    using Scope = lmcas::detail::AssumptionScope;
    lmcas::detail::Execution execution(context);
    take(execution.step());
    const auto inherited = current(context);
    const auto *base = inherited ? inherited->scope_ : nullptr;
    const auto *known = inherited ? inherited->facts_ :
        context.assumptions() ? &context.assumptions()->facts() : nullptr;
    roots_ = inherited ? inherited->roots_ :
        context.assumptions() ? &SemanticAccess::roots(*context.assumptions()) : nullptr;
    base_scope_ = inherited ? inherited->base_scope_ : nullptr;
    const bool reusable = !inherited || inherited->settled_;
    if (reusable) {
        for (auto frame = scope_; frame != base; frame = frame->parent()) {
            take(execution.step());
            if (!frame->closure_) continue;
            const auto &saved = frame->closure_->declarations;
            std::size_t i = 0;
            bool matches = true;
            for (auto source = frame; source && matches; source = source->parent()) {
                take(execution.step());
                if (!source->conditions()) continue;
                for (const auto &fact : *source->conditions()) {
                    if (i == saved.size() || saved[i].first != source ||
                        !take(condition_equal(fact, saved[i].second, execution))) {
                        matches = false;
                        break;
                    }
                    ++i;
                }
            }
            if (matches && i == saved.size()) {
                known = &frame->closure_->facts;
                base = frame;
                break;
            }
        }
    }
    facts_ = known;
    active_ = this;
    try {
        if (scope_ == base) {
            settled_ = reusable;
            return;
        }
        bool binding = false;
        for (auto frame = scope_; frame != base; frame = frame->parent()) {
            take(execution.step());
            if (frame->variable()) binding = true;
        }
        bool rebuild = false;
        if (binding && known)
            for (const auto &fact : *known)
                if (!condition_visible(fact, base, execution)) {
                    // A hidden root can have consequences that do not mention the binder.
                    rebuild = true;
                    break;
                }
        const auto append = [&](const Condition &fact) {
            if (facts_)
                for (const auto &previous : *facts_)
                    if (take(condition_equal(fact, previous, execution))) return;
            take(execution.terms((facts_ ? facts_->size() : 0) + 1));
            if (facts_ != &storage_) {
                if (facts_) storage_ = *facts_;
                facts_ = &storage_;
            }
            storage_.push_back(fact);
        };
        const auto extend = [&](const Scope *stop) {
            for (auto frame = scope_; frame != stop; frame = frame->parent())
                if (frame->conditions())
                    for (const auto &fact : *frame->conditions())
                        if (condition_visible(fact, frame, execution)) append(fact);
        };
        if (!rebuild) {
            extend(base);
            if (facts_ == known) {
                settled_ = reusable;
                return;
            }
            // An outer closure can itself be deriving or validating facts.
            rebuild = !reusable;
        }
        if (rebuild) {
            storage_.clear();
            facts_ = &storage_;
            if (roots_)
                for (const auto &fact : *roots_)
                    if (condition_visible(fact, base_scope_, execution)) append(fact);
            extend(base_scope_);
        }
        if (!storage_.empty()) take(close_facts(storage_, rebuild || !known ? 0 : known->size(), context));
        if (reusable) {
            auto closed = std::make_unique<Scope::Closure>();
            for (auto frame = scope_; frame; frame = frame->parent()) {
                take(execution.step());
                if (!frame->conditions()) continue;
                for (const auto &fact : *frame->conditions()) {
                    take(execution.step());
                    if (closed->declarations.size() == execution.limits().max_expansion_terms) return;
                    closed->declarations.emplace_back(frame, fact);
                }
            }
            closed->facts = std::move(storage_);
            facts_ = &closed->facts;
            scope_->closure_ = std::move(closed);
            settled_ = true;
        }
    } catch (...) {
        active_ = parent_;
        throw;
    }
}
ScopedFacts::~ScopedFacts() { active_ = parent_; }
} // namespace lmcas::semantics::detail

namespace lmcas {
namespace {
using semantics::Condition;
using semantics::Property;
using semantics::detail::take;

enum class Family { Domain, Sign, Finiteness, Definiteness, Defined, Interior, Proposition, Period,
                    Parity, Boundedness, Continuity, Monotonicity };
Family family(Property property) {
    switch (property) {
    case Property::Real: case Property::Integer: case Property::Rational: case Property::Algebraic:
    case Property::Transcendental: case Property::Complex: case Property::Natural: case Property::PositiveInteger:
    case Property::ExtendedReal: return Family::Domain;
    case Property::Nonzero: case Property::Positive: case Property::Nonnegative: case Property::Negative:
    case Property::Nonpositive: case Property::Zero: return Family::Sign;
    case Property::Finite: case Property::Divergent: return Family::Finiteness;
    case Property::PositiveDefinite: case Property::PositiveSemidefinite:
    case Property::NegativeDefinite: case Property::NegativeSemidefinite:
    case Property::Indefinite: return Family::Definiteness;
    case Property::Defined: return Family::Defined;
    case Property::PrincipalLogInterior: return Family::Interior;
    case Property::Truth: return Family::Proposition;
    case Property::Periodic: return Family::Period;
    case Property::Even: case Property::Odd: return Family::Parity;
    case Property::Bounded: case Property::Unbounded: return Family::Boundedness;
    case Property::Continuous: case Property::Differentiable: return Family::Continuity;
    case Property::Increasing: case Property::Decreasing:
    case Property::Nondecreasing: case Property::Nonincreasing: return Family::Monotonicity;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid semantic property"};
}
std::optional<Expression> rebound(const Condition &fact, Context &context) {
    if (fact.property != Property::Truth && fact.property != Property::Periodic) return fact.subject;
    if (fact.property == Property::Periodic) return {};
    if (fact.subject.kind() != ExpressionKind::Relation) return fact.subject;
    for (std::size_t i = 0; i < 2; ++i) {
        auto subject = take(fact.subject.child(i));
        if (!take(free_variables(subject, context)).empty()) return subject;
    }
    return {};
}
bool shadows_relation(const Condition &old, const Expression &subject, detail::Execution &execution) {
    if (subject.kind() == ExpressionKind::Symbol)
        return take(detail::occurs_free(old.subject, subject, execution));
    if (old.subject.kind() == ExpressionKind::Relation)
        return take(detail::structural_equal(take(old.subject.child(0)), subject, execution)) ||
            take(detail::structural_equal(take(old.subject.child(1)), subject, execution));
    return take(detail::structural_equal(old.subject, subject, execution));
}
std::vector<Condition> visible_roots(const std::vector<std::vector<Condition>> &layers, Context &context) {
    detail::Execution execution(context);
    std::vector<Condition> roots;
    for (const auto &layer : layers) {
        for (const auto &newer : layer) {
            auto group = family(newer.property);
            const auto subject = rebound(newer, context);
            bool comparison_sign = false;
            if (newer.property == Property::Truth && newer.subject.kind() == ExpressionKind::Relation) {
                const auto left = take(newer.subject.child(0)), right = take(newer.subject.child(1));
                const auto a = left.number_properties(), b = right.number_properties();
                comparison_sign = subject && subject->kind() == ExpressionKind::Symbol &&
                    ((a && a->zero) || (b && b->zero));
                if (comparison_sign) group = Family::Sign;
            }
            for (auto old = roots.begin(); old != roots.end();) {
                take(execution.step());
                bool hidden = false;
                if (old->scope) {
                    if (newer.scope) {
                        auto body = old->subject;
                        if (!same_structure(old->scope->variable, newer.scope->variable)) {
                            if (take(detail::occurs_free(body, newer.scope->variable, execution))) {
                                ++old;
                                continue;
                            }
                            body = take(substitute(body, take(rule(old->scope->variable, newer.scope->variable, context)), context));
                        }
                        hidden = family(old->property) == group &&
                            take(detail::structural_equal(body, newer.subject, execution));
                    } else if (subject && subject->kind() == ExpressionKind::Symbol) {
                        hidden = take(detail::occurs_free(old->scope->interval, *subject, execution)) ||
                            (!same_structure(old->scope->variable, *subject) &&
                             take(detail::occurs_free(old->subject, *subject, execution)));
                    }
                } else if (newer.scope) { ++old; continue; }
                else if (old->property == Property::Truth && subject)
                    hidden = shadows_relation(*old, *subject, execution);
                else if (old->property == Property::Periodic && subject && subject->kind() == ExpressionKind::Symbol) {
                    const auto coordinate = take(semantics::detail::period_coordinate(old->subject, context));
                    hidden = !take(detail::structural_equal(*subject, coordinate, execution)) &&
                        take(detail::occurs_free(old->subject, *subject, execution));
                }
                else if (old->property != Property::Truth && (newer.property != Property::Truth || comparison_sign) &&
                         subject && take(detail::structural_equal(old->subject, *subject, execution))) {
                    hidden = family(old->property) == group;
                    if (group == Family::Sign && old->truth &&
                        (old->property == Property::PositiveInteger || old->property == Property::Natural))
                        old->property = Property::Integer;
                    if (newer.truth && (newer.property == Property::PositiveInteger || newer.property == Property::Natural) &&
                        family(old->property) == Family::Sign) hidden = true;
                }
                if (hidden) old = roots.erase(old);
                else ++old;
            }
        }
        take(execution.terms(roots.size() + layer.size()));
        roots.insert(roots.end(), layer.begin(), layer.end());
    }
    return roots;
}
void validate(const Condition &fact, Context &context) {
    take(semantics::detail::validate_condition(fact, context));
    (void)family(fact.property);
    const auto shape = fact.subject.shape();
    if (fact.property == Property::Periodic) {
        take(semantics::detail::period_declaration(fact.subject, context));
    } else if (fact.property == Property::Truth) {
        if (shape && shape->kind != ShapeKind::Proposition)
            throw Failure{ErrorCode::InvalidArgument, "truth hypothesis requires a proposition"};
    } else if (fact.property == Property::PositiveDefinite || fact.property == Property::PositiveSemidefinite ||
               fact.property == Property::NegativeDefinite || fact.property == Property::NegativeSemidefinite ||
               fact.property == Property::Indefinite) {
        // An unknown-shape value acquires its square-matrix constraint from this declaration.
        if (shape && (shape->kind != ShapeKind::Matrix || shape->rows != shape->cols))
            throw Failure{ErrorCode::InvalidArgument, "definiteness hypothesis requires a square matrix"};
    } else if (shape && shape->kind != ShapeKind::Scalar && fact.property != Property::Defined)
        throw Failure{ErrorCode::InvalidArgument, "scalar hypothesis requires a scalar expression"};
}
} // namespace

Outcome<std::shared_ptr<const Assumptions>> Assumptions::from_layers(
    std::vector<std::vector<Condition>> layers, Context &context, const Assumptions *base) {
    return semantics::detail::checked([&]() -> Outcome<std::shared_ptr<const Assumptions>> {
        detail::Execution execution(context);
        take(execution.step());
        take(execution.terms(layers.size()));
        if (layers.empty()) return Failure{ErrorCode::InvalidArgument, "assumptions require a root scope"};
        std::size_t count = 0;
        for (const auto &layer : layers) {
            if (layer.size() > execution.limits().max_expansion_terms - count)
                return Failure{ErrorCode::ResourceLimit, "semantic assumption budget exhausted"};
            count += layer.size();
        }
        auto roots = layers.size() == 1 ? layers.front() : visible_roots(layers, context);
        const auto extends = [&](std::size_t offset) {
            for (std::size_t i = 0; i < base->roots_.size(); ++i)
                if (!take(semantics::detail::condition_equal(base->roots_[i], roots[i + offset], execution)))
                    return false;
            return true;
        };
        std::size_t first = 0, added = roots.size();
        if (base && base->roots_.size() <= roots.size()) {
            const auto count = roots.size() - base->roots_.size();
            if (extends(0)) first = base->roots_.size();
            else if (!extends(count)) base = nullptr;
            if (base) added = count;
        } else base = nullptr;
        // Promoting a derived fact to a declaration changes the root/closure boundary.
        if (base)
            for (std::size_t i = first; base && i < first + added; ++i)
                for (std::size_t j = base->roots_.size(); j < base->facts_.size(); ++j)
                    if (take(semantics::detail::condition_equal(roots[i], base->facts_[j], execution))) {
                        base = nullptr;
                        break;
                    }
        auto effective = base ? base->facts_ : roots;
        if (base) {
            if (effective.size() > execution.limits().max_expansion_terms - added)
                return Failure{ErrorCode::ResourceLimit, "semantic assumption budget exhausted"};
            effective.insert(effective.end(), roots.begin() + first, roots.begin() + first + added);
        }
        semantics::detail::ScopedFacts frame(context, roots, effective);
        if (base) {
            for (std::size_t i = first; i < first + added; ++i) validate(roots[i], context);
        } else {
            for (const auto &fact : roots) validate(fact, context);
        }
        take(semantics::detail::close_facts(effective, base ? base->facts_.size() : 0, context));
        if (base && added && first < base->facts_.size()) {
            // Closure appends consequences. Restore the new declarations ahead of the inherited suffix.
            const auto inherited_end = effective.begin() + base->facts_.size();
            std::move_backward(effective.begin() + first, inherited_end, inherited_end + added);
            std::copy_n(roots.begin() + first, added, effective.begin() + first);
        }
        return std::shared_ptr<const Assumptions>(new Assumptions(std::move(layers), std::move(roots), std::move(effective)));
    });
}
Outcome<std::shared_ptr<const Assumptions>> Assumptions::empty(Context &context) {
    return semantics::detail::checked([&]() -> Outcome<std::shared_ptr<const Assumptions>> {
        detail::Execution execution(context);
        take(execution.step());
        return from_layers(std::vector<std::vector<Condition>>(1), context);
    });
}

Outcome<std::shared_ptr<const Assumptions>> Assumptions::create(std::vector<Condition> facts, Context &context) {
    return semantics::detail::checked([&]() -> Outcome<std::shared_ptr<const Assumptions>> {
        detail::Execution execution(context);
        take(execution.step());
        if (context.assumptions()) {
            const auto &inherited = context.assumptions()->roots_;
            if (inherited.size() > execution.limits().max_expansion_terms ||
                facts.size() > execution.limits().max_expansion_terms - inherited.size())
                return Failure{ErrorCode::ResourceLimit, "semantic assumption budget exhausted"};
            facts.insert(facts.end(), inherited.begin(), inherited.end());
        }
        auto layers = context.assumptions() ? context.assumptions()->layers_ :
            std::vector<std::vector<Condition>>(1);
        layers.back() = std::move(facts);
        return from_layers(std::move(layers), context, context.assumptions());
    });
}
Outcome<std::shared_ptr<const Assumptions>> Assumptions::with_facts(std::vector<Condition> facts, Context &context) const {
    return semantics::detail::checked([&]() -> Outcome<std::shared_ptr<const Assumptions>> {
        detail::Execution execution(context);
        take(execution.step());
        auto layers = layers_;
        take(execution.terms(layers.back().size() + facts.size()));
        layers.back().insert(layers.back().end(), std::make_move_iterator(facts.begin()), std::make_move_iterator(facts.end()));
        return from_layers(std::move(layers), context, this);
    });
}
Outcome<std::shared_ptr<const Assumptions>> Assumptions::push_scope(Context &context) const {
    return semantics::detail::checked([&]() -> Outcome<std::shared_ptr<const Assumptions>> {
        detail::Execution execution(context);
        take(execution.step());
        take(execution.terms(layers_.size() + 1));
        auto layers = layers_;
        layers.emplace_back();
        return std::shared_ptr<const Assumptions>(new Assumptions(std::move(layers), roots_, facts_));
    });
}
Outcome<std::shared_ptr<const Assumptions>> Assumptions::pop_scope(Context &context) const {
    return semantics::detail::checked([&]() -> Outcome<std::shared_ptr<const Assumptions>> {
        detail::Execution execution(context);
        take(execution.step());
        if (layers_.size() == 1) return Failure{ErrorCode::InvalidArgument, "cannot pop the root assumption scope"};
        auto layers = layers_;
        layers.pop_back();
        return from_layers(std::move(layers), context, layers_.back().empty() ? this : nullptr);
    });
}

bool same_structure(const Assumptions &left, const Assumptions &right) noexcept {
    if (&left == &right) return true;
    const auto &a = semantics::detail::SemanticAccess::layers(left);
    const auto &b = semantics::detail::SemanticAccess::layers(right);
    if (a.size() != b.size()) return false;
    for (std::size_t layer = 0; layer < a.size(); ++layer) {
        if (a[layer].size() != b[layer].size()) return false;
        for (std::size_t i = 0; i < a[layer].size(); ++i) {
            const auto &x = a[layer][i], &y = b[layer][i];
            if (!semantics::same_structure(x, y)) return false;
        }
    }
    return true;
}

std::uint64_t structural_hash(const Assumptions &value) noexcept {
    const auto &layers = semantics::detail::SemanticAccess::layers(value);
    if (layers.size() == 1 && layers.front().empty()) return 0;
    std::uint64_t hash = UINT64_C(14695981039346656037);
    const auto mix = [&](std::uint64_t part) { hash = (hash ^ part) * UINT64_C(1099511628211); };
    mix(layers.size());
    for (const auto &layer : layers) {
        mix(layer.size());
        for (const auto &fact : layer) mix(semantics::structural_hash(fact));
    }
    return hash;
}
} // namespace lmcas
