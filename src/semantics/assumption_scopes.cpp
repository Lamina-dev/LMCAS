#include "tasks_internal.hpp"
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <algorithm>

namespace lmcas::semantics::detail {

ScopedFacts::ScopedFacts(Context &context, const std::vector<Condition> &roots, const std::vector<Condition> &facts)
    : environment_(SemanticAccess::environment(context)), parent_(environment_.facts), scope_(environment_.scope),
      base_scope_(scope_), roots_(&roots), facts_(&facts), structural_(parent_ && parent_->structural_) {
    environment_.facts = this;
}
ScopedFacts::ScopedFacts(Context &context, bool structural)
    : environment_(SemanticAccess::environment(context)), parent_(environment_.facts), scope_(environment_.scope),
      structural_(structural || (parent_ && parent_->structural_)) {
    using Scope = lmcas::detail::AssumptionScope;
    lmcas::detail::Execution execution(context);
    take(execution.step());
    const auto *base = parent_ ? parent_->scope_ : nullptr;
    const auto *known = parent_ ? parent_->facts_ :
        context.assumptions() ? &context.assumptions()->facts() : nullptr;
    roots_ = parent_ ? parent_->roots_ :
        context.assumptions() ? &SemanticAccess::roots(*context.assumptions()) : nullptr;
    base_scope_ = parent_ ? parent_->base_scope_ : nullptr;
    const bool reusable = !parent_ || parent_->settled_;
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
    environment_.facts = this;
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
        // A structural proof can leave premises unresolved that full validation must revisit.
        if (reusable && !structural_) {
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
        }
        settled_ = reusable;
    } catch (...) {
        environment_.facts = parent_;
        throw;
    }
}
ScopedFacts::~ScopedFacts() { environment_.facts = parent_; }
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
bool signed_integer(const Condition &fact) {
    return fact.truth && (fact.property == Property::PositiveInteger || fact.property == Property::Natural);
}

bool redeclares(const Condition &newer, const Condition &old, detail::Execution &execution) {
    take(execution.step());
    if (newer.property == Property::Truth || newer.property == Property::Periodic ||
        bool(newer.scope) != bool(old.scope)) return false;
    const auto group = family(newer.property), previous = family(old.property);
    if (group != previous && !(group == Family::Sign && signed_integer(old)) &&
        !(previous == Family::Sign && signed_integer(newer))) return false;
    auto subject = old.subject;
    if (newer.scope) {
        if (!take(detail::structural_equal(old.scope->interval, newer.scope->interval, execution))) return false;
        if (!take(detail::structural_equal(old.scope->variable, newer.scope->variable, execution))) {
            if (take(detail::occurs_free(subject, newer.scope->variable, execution))) return false;
            auto &context = execution.context();
            subject = take(substitute(subject, take(rule(old.scope->variable, newer.scope->variable, context)), context));
        }
    }
    return take(detail::structural_equal(subject, newer.subject, execution));
}

std::vector<Condition> visible_roots(const std::vector<std::vector<Condition>> &layers, Context &context) {
    detail::Execution execution(context);
    std::vector<Condition> roots;
    for (const auto &layer : layers) {
        for (const auto &newer : layer) {
            if (newer.property == Property::Truth || newer.property == Property::Periodic) continue;
            auto out = roots.begin();
            for (auto old = roots.begin(); old != roots.end(); ++old) {
                if (redeclares(newer, *old, execution)) {
                    if (!signed_integer(*old) || family(newer.property) != Family::Sign) continue;
                    old->property = Property::Integer;
                }
                if (out != old) *out = std::move(*old);
                ++out;
            }
            roots.erase(out, roots.end());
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

void semantics::detail::retain_dependencies(const Expression &input, std::vector<Condition> &conditions,
                                            lmcas::detail::Execution &execution, const Expression *bound) {
    auto &context = execution.context();
    const auto *snapshot = context.assumptions();
    if (!snapshot || snapshot->facts().empty()) return;
    const auto &roots = SemanticAccess::roots(*snapshot);
    auto symbols = take(free_variables(input, context));
    if (bound)
        symbols.erase(std::remove_if(symbols.begin(), symbols.end(), [&](const Expression &symbol) {
            return take(lmcas::detail::structural_equal(symbol, *bound, execution));
        }), symbols.end());
    // Functional hypotheses can apply to f(0) or to a wholly bound f(t).
    const auto functions = [&](const auto &self, const Expression &value, std::vector<Expression> &keys) -> void {
        lmcas::detail::Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        if (value.symbolic_function()) {
            take(execution.nodes(keys.size() + 1));
            keys.push_back(value);
        }
        for (std::size_t i = 0; i < value.child_count(); ++i)
            self(self, take(value.child(i)), keys);
    };
    functions(functions, input, symbols);
    if (symbols.empty()) return;
    const auto matches = [&](const Expression &left, const Expression &right) {
        take(execution.step());
        if (const auto *function = left.symbolic_function())
            return right.symbolic_function() && same_structure(*function, *right.symbolic_function());
        return take(lmcas::detail::structural_equal(left, right, execution));
    };
    // A chain of implications can use a variable absent from input and answer.
    take(execution.terms(roots.size()));
    std::vector<std::vector<Expression>> keys(roots.size());
    for (std::size_t i = 0; i < roots.size(); ++i) {
        const auto &root = roots[i];
        if (bound && take(condition_occurs_free(root, *bound, execution))) continue;
        keys[i] = take(condition_free_variables(root, execution));
        functions(functions, root.subject, keys[i]);
        if (root.scope) functions(functions, root.scope->interval, keys[i]);
    }
    std::vector<bool> needed(roots.size());
    for (std::size_t i = 0; i < symbols.size(); ++i) {
        for (std::size_t j = 0; j < roots.size(); ++j) {
            take(execution.step());
            if (needed[j]) continue;
            const auto &terms = keys[j];
            if (std::none_of(terms.begin(), terms.end(), [&](const Expression &term) {
                return matches(symbols[i], term);
            })) continue;
            needed[j] = true;
            for (const auto &term : terms)
                if (std::none_of(symbols.begin(), symbols.end(), [&](const Expression &known) {
                    return matches(known, term);
                })) {
                    take(execution.nodes(symbols.size() + 1));
                    symbols.push_back(term);
                }
        }
    }
    for (std::size_t i = 0; i < roots.size(); ++i) {
        if (!needed[i]) continue;
        if (std::any_of(conditions.begin(), conditions.end(), [&](const Condition &condition) {
            return take(condition_equal(roots[i], condition, execution));
        })) continue;
        take(execution.terms(conditions.size() + 1));
        conditions.push_back(roots[i]);
    }
}

Outcome<semantics::Result> semantics::retain_assumptions(
    const Expression &input, Result result, Context &context) {
    return detail::checked([&]() -> Outcome<Result> {
        lmcas::detail::Execution execution(context);
        take(execution.step());
        if (!input || !result.expression())
            return Failure{ErrorCode::InvalidArgument, "moved-from expression"};
        const auto count = result.conditions_.size();
        detail::retain_dependencies(input, result.conditions_, execution);
        if (result.conditions_.size() == count) return std::move(result);
        take(lmcas::detail::measure(result.expression(), execution));
        auto nodes = lmcas::detail::ExpressionAccess::get(result.expression())->occurrences;
        for (const auto &condition : result.conditions())
            take(detail::measure_condition(condition, execution, nodes));
        if (result.kind_ == ResultKind::Value) result.kind_ = ResultKind::Conditional;
        return std::move(result);
    });
}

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
        const auto *base = context.assumptions();
        if (!base) {
            std::vector<std::vector<Condition>> layers;
            layers.emplace_back(std::move(facts));
            return from_layers(std::move(layers), context);
        }
        take(execution.terms(base->roots_.size() + facts.size()));
        // Strict extension keeps any inherited declarations that would otherwise
        // be replaced by a declaration in the current layer.
        const auto inherited = base->roots_.size() - base->layers_.back().size();
        const auto added = facts.size();
        for (std::size_t i = 0; i < inherited; ++i) {
            const auto &old = base->roots_[i];
            for (std::size_t j = 0; j < added; ++j)
                if (redeclares(facts[j], old, execution)) {
                    facts.push_back(old);
                    break;
                }
        }
        return base->with_facts(std::move(facts), context);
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
