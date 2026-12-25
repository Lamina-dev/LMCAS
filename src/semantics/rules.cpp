#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include "core/expression_internal.hpp"
#include "scope.hpp"
#include "substitution.hpp"
#include "internal.hpp"
#include "tasks_internal.hpp"

namespace lmcas {
namespace detail {
struct RuleAccess {
    static Rule make(Expression left, Expression right) noexcept {
        return Rule(std::move(left), std::move(right));
    }
};
}
namespace {
using detail::Children;
using detail::Execution;
using detail::ExpressionAccess;
using detail::Recursion;

Outcome<void> operands(const Expression &left, const Expression &right, Execution &execution) {
    auto checked = detail::measure(left, execution);
    if (!checked) return checked.error();
    checked = detail::measure(right, execution);
    if (!checked) return checked.error();
    if (left.symbol_domain() == SymbolDomain::Value) return {};
    if (left.symbolic_function() && left.symbolic_function()->result_domain() == SymbolDomain::Value) return {};
    if (left.kind() == ExpressionKind::SetBuilder && (!right.shape() || right.shape()->kind == ShapeKind::Set))
        return {};
    for (const auto *value : {&left, &right})
        if (value->shape() && value->shape()->kind != ShapeKind::Scalar && value->shape()->kind != ShapeKind::Proposition)
            return Failure{ErrorCode::InvalidArgument, "rule operand must be a scalar mathematical value"};
    return {};
}

Outcome<void> validate(const Rule &replacement, Execution &execution) {
    return operands(replacement.left(), replacement.right(), execution);
}

Outcome<Expression> finish(Expression value, Execution &execution) {
    auto checked = detail::measure(value, execution);
    if (!checked) return checked.error();
    auto defined = semantics::query(value, semantics::Property::Defined, execution.context());
    if (!defined) return defined.error();
    if (defined.value().verdict() == semantics::Verdict::Disproven)
        return Failure{ErrorCode::Domain, "rule application produced an undefined expression"};
    return value;
}

template<class Visit>
Outcome<Expression> children(const Expression &value, Execution &execution, Visit &&visit,
                             const Expression *variable = nullptr) {
    const auto *node = detail::compound(*ExpressionAccess::get(value));
    if (!node || node->children.empty()) return value;
    const auto &original = node->children;
    auto first = visit(original[0], 0);
    if (!first) return first.error();
    const bool first_changed = variable ||
        ExpressionAccess::get(first.value()) != ExpressionAccess::get(original[0]);
    if (original.size() == 1) {
        if (!first_changed) return value;
        return detail::rebuild_structure(value, Children(std::move(first).value()), execution, variable);
    }
    auto second = visit(original[1], 1);
    if (!second) return second.error();
    const bool second_changed = ExpressionAccess::get(second.value()) != ExpressionAccess::get(original[1]);
    if (original.size() == 2) {
        if (!first_changed && !second_changed) return value;
        return detail::rebuild_structure(value,
            Children(std::move(first).value(), std::move(second).value()), execution, variable);
    }
    std::vector<Expression> changed;
    if (first_changed || second_changed) {
        auto checked = execution.step(original.size());
        if (!checked) return checked.error();
        changed.reserve(original.size());
        changed.push_back(std::move(first).value());
        changed.push_back(std::move(second).value());
    }
    for (std::size_t i = 2; i < original.size(); ++i) {
        auto next = visit(original[i], i);
        if (!next) return next.error();
        if (changed.empty() && ExpressionAccess::get(next.value()) != ExpressionAccess::get(original[i])) {
            auto checked = execution.step(original.size());
            if (!checked) return checked.error();
            changed.reserve(original.size());
            for (std::size_t prefix = 0; prefix < i; ++prefix) changed.push_back(original[prefix]);
        }
        if (!changed.empty()) changed.push_back(std::move(next).value());
    }
    if (changed.empty()) return value;
    return detail::rebuild_structure(value, Children(std::move(changed)), execution, variable);
}

template<class Replace>
Outcome<Expression> transform(const Expression &value, Execution &execution, Replace &replace, bool postorder) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    if (!postorder) {
        auto replacement = replace(value);
        if (!replacement) return replacement.error();
        if (replacement.value()) return std::move(*replacement.value());
    }
    auto result = children(value, execution, [&](const Expression &child, std::size_t) {
        return transform(child, execution, replace, postorder);
    });
    if (!result) return result.error();
    if (postorder) {
        auto replacement = replace(result.value());
        if (!replacement) return replacement.error();
        if (replacement.value()) return std::move(*replacement.value());
    }
    return result;
}

struct Slot {
    Expression variable;
    std::optional<Expression> value;
    bool occurs = false;
};

Outcome<Slot *> variable_slot(const Expression &value, std::vector<Slot> &slots, Execution &execution) {
    if (value.kind() != ExpressionKind::Symbol) return static_cast<Slot *>(nullptr);
    for (auto &slot : slots) {
        auto same = detail::structural_equal(value, slot.variable, execution);
        if (!same) return same.error();
        if (same.value()) return &slot;
    }
    return static_cast<Slot *>(nullptr);
}

struct Scope {
    const Expression &variable;
    const Expression &replacement;
    const Scope *parent = nullptr;
};

Outcome<const Expression *> lookup(const Expression &value, const Scope *scope, Execution &execution,
                                   bool reverse = false) {
    if (value.kind() != ExpressionKind::Symbol) return static_cast<const Expression *>(nullptr);
    for (; scope; scope = scope->parent) {
        auto same = detail::structural_equal(value, reverse ? scope->replacement : scope->variable, execution);
        if (!same) return same.error();
        if (same.value()) return reverse ? &scope->variable : &scope->replacement;
    }
    return static_cast<const Expression *>(nullptr);
}

Outcome<std::vector<Slot>> pattern_variables(const Expression &pattern,
    const std::vector<Expression> &variables, Execution &execution) {
    std::vector<Slot> slots;
    for (const auto &variable : variables) {
        auto checked = execution.step();
        if (!checked) return checked.error();
        if (!variable || variable.kind() != ExpressionKind::Symbol)
            return Failure{ErrorCode::InvalidPatternVariables, "pattern variables must be symbols"};
        checked = detail::measure(variable, execution);
        if (!checked) return checked.error();
        auto found = variable_slot(variable, slots, execution);
        if (!found) return found.error();
        if (!found.value()) {
            checked = execution.nodes(slots.size() + 1);
            if (!checked) return checked.error();
            slots.push_back(Slot{variable, std::nullopt, false});
        }
    }
    if (!slots.empty()) {
        for (auto &slot : slots) {
            auto occurs = detail::occurs_free(pattern, slot.variable, execution);
            if (!occurs) return occurs.error();
            slot.occurs = occurs.value();
            if (!slot.occurs)
                return Failure{ErrorCode::InvalidPatternVariables, "pattern variable is absent from the pattern"};
        }
    }
    return slots;
}

Outcome<bool> match(const Expression &value, const Expression &pattern,
                    std::vector<Slot> &slots, Execution &execution, const Scope *scope = nullptr) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    auto bound = lookup(pattern, scope, execution);
    if (!bound) return bound.error();
    if (bound.value()) return detail::structural_equal(value, *bound.value(), execution);
    auto slot = variable_slot(pattern, slots, execution);
    if (!slot) return slot.error();
    if (slot.value()) {
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar && value.shape()->kind != ShapeKind::Proposition) return false;
        if (slot.value()->value)
            return detail::structural_equal(value, *slot.value()->value, execution);
        slot.value()->value.emplace(value);
        return true;
    }
    auto same = detail::same_head(value, pattern, execution);
    if (!same || !same.value()) return same;
    const auto *a = detail::compound(*ExpressionAccess::get(value));
    if (!a) return true;
    const auto &b = detail::compound(*ExpressionAccess::get(pattern))->children;
    const auto binding = pattern.binding_scope();
    for (std::size_t i = 0; i < a->children.size(); ++i) {
        if (binding && i == binding->body_child) {
            const Scope body{*detail::binding_variable(pattern), *detail::binding_variable(value), scope};
            same = match(a->children[i], b[i], slots, execution, &body);
        } else {
            same = match(a->children[i], b[i], slots, execution, scope);
        }
        if (!same || !same.value()) return same;
    }
    return true;
}

Outcome<void> collect_variables(const Expression &value, std::vector<Expression> &variables,
                                Execution &execution, const Scope *scope = nullptr) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    if (value.kind() == ExpressionKind::Symbol) {
        auto bound = lookup(value, scope, execution);
        if (!bound) return bound.error();
        if (bound.value()) return {};
        for (const auto &variable : variables) {
            auto same = detail::structural_equal(value, variable, execution);
            if (!same) return same.error();
            if (same.value()) return {};
        }
        auto checked = execution.nodes(variables.size() + 1);
        if (!checked) return checked.error();
        variables.push_back(value);
    } else if (const auto *node = detail::compound(*ExpressionAccess::get(value))) {
        const auto binding = value.binding_scope();
        for (std::size_t i = 0; i < node->children.size(); ++i) {
            Outcome<void> checked;
            if (binding && i == binding->body_child) {
                const auto &variable = *detail::binding_variable(value);
                const Scope body{variable, variable, scope};
                checked = collect_variables(node->children[i], variables, execution, &body);
            } else {
                checked = collect_variables(node->children[i], variables, execution, scope);
            }
            if (!checked) return checked.error();
        }
    }
    return {};
}

Outcome<bool> has_binding(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    if (value.binding_scope()) return true;
    if (const auto *node = detail::compound(*ExpressionAccess::get(value))) {
        for (const auto &child : node->children) {
            auto found = has_binding(child, execution);
            if (!found || found.value()) return found;
        }
    }
    return false;
}

/* Private symbols carry lexical identity until the complete rewrite has
 * finished. In particular, a capture released from an inner binder must not
 * acquire the identity of an outer binder with the same spelling. */
class Hygiene {
public:
    explicit Hygiene(Execution &execution) : execution_(execution) {}

    Outcome<void> reserve(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) return recursion.error();
        if (value.kind() == ExpressionKind::Symbol || value.symbolic_function()) {
            auto checked = execution_.nodes(names_.size() + 1);
            if (!checked) return checked.error();
            names_.push_back(value);
        }
        if (const auto *variable = detail::binding_variable(value)) {
            auto checked = reserve(*variable);
            if (!checked) return checked.error();
        }
        if (const auto *node = detail::compound(*ExpressionAccess::get(value))) {
            for (const auto &child : node->children) {
                auto checked = reserve(child);
                if (!checked) return checked.error();
            }
        }
        return {};
    }

    Outcome<void> reserve(const semantics::Condition &condition) {
        auto checked = reserve(condition.subject);
        if (!checked || !condition.scope) return checked;
        checked = reserve(condition.scope->variable);
        if (!checked) return checked.error();
        return reserve(condition.scope->interval);
    }

    Outcome<void> reserve_context() {
        if (const auto *assumptions = execution_.context().assumptions()) {
            for (const auto &fact : assumptions->facts()) {
                auto checked = reserve(fact);
                if (!checked) return checked.error();
            }
        }
        for (auto *scope = detail::AssumptionScope::current(execution_.context());
             scope; scope = scope->parent()) {
            if (scope->variable()) {
                auto checked = reserve(*scope->variable());
                if (!checked) return checked.error();
            }
            if (scope->conditions()) {
                for (const auto &fact : *scope->conditions()) {
                    auto checked = reserve(fact);
                    if (!checked) return checked.error();
                }
            }
        }
        return {};
    }

    Outcome<Expression> mark(const Expression &value, const Scope *scope = nullptr,
                             std::vector<Slot> *slots = nullptr, bool captured = false) {
        Recursion recursion(execution_);
        if (!recursion) return recursion.error();
        auto bound = lookup(value, scope, execution_);
        if (!bound) return bound.error();
        if (bound.value()) return *bound.value();
        if (slots) {
            auto slot = variable_slot(value, *slots, execution_);
            if (!slot) return slot.error();
            if (slot.value()) return mark(*slot.value()->value, nullptr, nullptr, true);
        }
        const auto binding = value.binding_scope();
        if (!binding) {
            return children(value, execution_, [&](const Expression &child, std::size_t) {
                return mark(child, scope, slots, captured);
            });
        }
        const auto &variable = *detail::binding_variable(value);
        auto marker = mark_variable(variable, captured);
        if (!marker) return marker.error();
        const Scope body{variable, marker.value(), scope};
        return children(value, execution_, [&](const Expression &child, std::size_t i) {
            return mark(child, i == binding->body_child ? &body : scope, slots, captured);
        }, &marker.value());
    }

    Outcome<Expression> render(const Expression &value, const Scope *scope = nullptr) {
        Recursion recursion(execution_);
        if (!recursion) return recursion.error();
        if (value.kind() == ExpressionKind::Symbol) {
            auto bound = lookup(value, scope, execution_);
            if (!bound) return bound.error();
            if (bound.value()) return *bound.value();
            return spelling(value);
        }
        const auto binding = value.binding_scope();
        if (!binding) {
            return children(value, execution_, [&](const Expression &child, std::size_t) {
                return render(child, scope);
            });
        }
        const auto &marker = *detail::binding_variable(value);
        const auto &body_value = detail::compound(*ExpressionAccess::get(value))->children[binding->body_child];
        auto variable = render_variable(marker, body_value, scope);
        if (!variable) return variable.error();
        const Scope body{marker, variable.value(), scope};
        return children(value, execution_, [&](const Expression &child, std::size_t i) {
            return render(child, i == binding->body_child ? &body : scope);
        }, &variable.value());
    }

    Outcome<Expression> mark_variable(const Expression &variable, bool captured = false) {
        auto marker = fresh(*variable.symbol_domain());
        if (!marker) return marker.error();
        auto checked = execution_.nodes(tokens_.size() + 1);
        if (!checked) return checked.error();
        auto original = captured ? spelling(variable) : Outcome<Expression>(variable);
        if (!original) return original.error();
        tokens_.push_back(Token{marker.value(), std::move(original).value()});
        return marker;
    }

    Outcome<Expression> render_variable(const Expression &marker, const Expression &body_value,
                                        const Scope *scope) {
        auto variable = spelling(marker);
        if (!variable) return variable.error();
        std::vector<Expression> free;
        auto checked = collect_variables(body_value, free, execution_);
        if (!checked) return checked.error();
        for (const auto &name : free) {
            if (ExpressionAccess::get(name) == ExpressionAccess::get(marker)) continue;
            auto bound = lookup(name, scope, execution_);
            if (!bound) return bound.error();
            auto visible = bound.value() ? Outcome<Expression>(*bound.value()) : spelling(name);
            if (!visible) return visible.error();
            auto same = detail::structural_equal(visible.value(), variable.value(), execution_);
            if (!same) return same.error();
            if (same.value()) return fresh(*variable.value().symbol_domain());
        }
        return variable;
    }

    Outcome<bool> match(const Expression &value, const Expression &pattern, std::vector<Slot> &slots,
                        const Scope *outer) {
        return match_impl(value, pattern, slots, outer, nullptr, outer);
    }

private:
    Outcome<bool> match_impl(const Expression &value, const Expression &pattern, std::vector<Slot> &slots,
                             const Scope *outer, const Scope *scope, const Scope *capture_scope) {
        Recursion recursion(execution_);
        if (!recursion) return recursion.error();
        auto bound = lookup(pattern, scope, execution_);
        if (!bound) return bound.error();
        if (bound.value()) return detail::structural_equal(value, *bound.value(), execution_);
        auto slot = variable_slot(pattern, slots, execution_);
        if (!slot) return slot.error();
        if (slot.value()) {
            if (slot.value()->variable.symbol_domain() != SymbolDomain::Value &&
                value.shape() && value.shape()->kind != ShapeKind::Scalar &&
                value.shape()->kind != ShapeKind::Proposition) return false;
            if (slot.value()->value) return same_capture(value, *slot.value()->value, capture_scope);
            slot.value()->value.emplace(value);
            return true;
        }
        if (value.kind() == ExpressionKind::Symbol) {
            bound = lookup(value, outer, execution_);
            if (!bound) return bound.error();
            if (bound.value()) return false;
            auto name = spelling(value);
            if (!name) return name.error();
            return detail::structural_equal(name.value(), pattern, execution_);
        }
        auto same = head(value, pattern, false);
        if (!same || !same.value()) return same;
        const auto *node = detail::compound(*ExpressionAccess::get(value));
        if (!node) return true;
        const auto &other = detail::compound(*ExpressionAccess::get(pattern))->children;
        const auto binding = value.binding_scope();
        for (std::size_t i = 0; i < node->children.size(); ++i) {
            if (binding && i == binding->body_child) {
                const auto &marker = *detail::binding_variable(value);
                const Scope body{*detail::binding_variable(pattern), marker, scope};
                const Scope inner{marker, marker, outer};
                same = match_impl(node->children[i], other[i], slots, &inner, &body, capture_scope);
            } else {
                same = match_impl(node->children[i], other[i], slots, outer, scope, capture_scope);
            }
            if (!same || !same.value()) return same;
        }
        return true;
    }

    struct Token {
        Expression marker;
        Expression variable;
    };
    Execution &execution_;
    std::vector<Expression> names_;
    std::vector<Token> tokens_;
    std::size_t serial_ = 0;

    Outcome<Expression> fresh(SymbolDomain domain) {
        for (;;) {
            auto checked = execution_.step();
            if (!checked) return checked.error();
            const auto name = "$rule" + std::to_string(serial_++);
            bool used = false;
            for (const auto &existing : names_) {
                const auto spelling = existing.symbolic_function() ?
                    existing.symbolic_function()->name() : existing.symbol_name();
                checked = execution_.step(spelling.size() + 1);
                if (!checked) return checked.error();
                if (spelling == name) {
                    used = true;
                    break;
                }
            }
            if (used) continue;
            auto result = detail::make_symbol(name, execution_, domain);
            if (!result) return result.error();
            checked = execution_.nodes(names_.size() + 1);
            if (!checked) return checked.error();
            names_.push_back(result.value());
            return result;
        }
    }

    Outcome<Expression> spelling(const Expression &value) {
        auto checked = execution_.step(tokens_.size());
        if (!checked) return checked.error();
        for (const auto &token : tokens_)
            if (ExpressionAccess::get(value) == ExpressionAccess::get(token.marker))
                return token.variable;
        return value;
    }

    Outcome<bool> head(const Expression &value, const Expression &pattern, bool marked_pattern) {
        const auto a = value.binding_scope(), b = pattern.binding_scope();
        if (!a && !b) return detail::same_head(value, pattern, execution_);
        if (!a || !b || value.kind() != pattern.kind() || !(value.shape() == pattern.shape()) ||
            value.child_count() != pattern.child_count() ||
            a->body_child != b->body_child || a->domain != b->domain ||
            value.limit_direction() != pattern.limit_direction() ||
            value.transform_type() != pattern.transform_type() ||
            value.quantifier_type() != pattern.quantifier_type()) return false;
        auto left = spelling(*detail::binding_variable(value));
        if (!left) return left.error();
        auto right = marked_pattern ? spelling(*detail::binding_variable(pattern)) :
            Outcome<Expression>(*detail::binding_variable(pattern));
        if (!right) return right.error();
        return detail::structural_equal(left.value(), right.value(), execution_);
    }

    Outcome<bool> same_capture(const Expression &left, const Expression &right, const Scope *outer,
                               const Scope *scope = nullptr) {
        Recursion recursion(execution_);
        if (!recursion) return recursion.error();
        auto bound = lookup(left, scope, execution_);
        if (!bound) return bound.error();
        if (bound.value()) return detail::structural_equal(*bound.value(), right, execution_);
        bound = lookup(right, scope, execution_, true);
        if (!bound) return bound.error();
        if (bound.value()) return false;
        if (left.kind() == ExpressionKind::Symbol && right.kind() == ExpressionKind::Symbol) {
            auto a = lookup(left, outer, execution_), b = lookup(right, outer, execution_);
            if (!a) return a.error();
            if (!b) return b.error();
            if (a.value() || b.value()) return detail::structural_equal(left, right, execution_);
            auto x = spelling(left), y = spelling(right);
            if (!x) return x.error();
            if (!y) return y.error();
            return detail::structural_equal(x.value(), y.value(), execution_);
        }
        auto same = head(left, right, true);
        if (!same || !same.value()) return same;
        const auto *node = detail::compound(*ExpressionAccess::get(left));
        if (!node) return true;
        const auto &other = detail::compound(*ExpressionAccess::get(right))->children;
        const auto binding = left.binding_scope();
        for (std::size_t i = 0; i < node->children.size(); ++i) {
            if (binding && i == binding->body_child) {
                const Scope body{*detail::binding_variable(left), *detail::binding_variable(right), scope};
                same = same_capture(node->children[i], other[i], outer, &body);
            } else {
                same = same_capture(node->children[i], other[i], outer, scope);
            }
            if (!same || !same.value()) return same;
        }
        return true;
    }
};

template<class Replace>
Outcome<Expression> scoped_transform(const Expression &value, Execution &execution, Replace &replace,
                                      bool postorder, const Scope *scope = nullptr) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    if (!postorder) {
        auto replacement = replace(value, scope);
        if (!replacement) return replacement.error();
        if (replacement.value()) return std::move(*replacement.value());
    }
    const auto binding = value.binding_scope();
    auto result = children(value, execution, [&](const Expression &child, std::size_t i) {
        if (binding && i == binding->body_child) {
            const auto &variable = *detail::binding_variable(value);
            const Scope body{variable, variable, scope};
            return scoped_transform(child, execution, replace, postorder, &body);
        }
        return scoped_transform(child, execution, replace, postorder, scope);
    });
    if (!result) return result.error();
    if (postorder) {
        auto replacement = replace(result.value(), scope);
        if (!replacement) return replacement.error();
        if (replacement.value()) return std::move(*replacement.value());
    }
    return result;
}

Outcome<Expression> substitute_marked(const Expression &value, const Rule *const *rules,
    std::size_t count, Execution &execution, Hygiene &hygiene, const Scope *scope, bool &changed,
    detail::Substitution applied) {
    std::vector<Slot> slots;
    auto replace = [&](const Expression &node, const Scope *inner) -> Outcome<std::optional<Expression>> {
        for (std::size_t i = 0; i < count; ++i) {
            auto same = hygiene.match(node, rules[i]->left(), slots, inner);
            if (!same) return same.error();
            if (!same.value()) continue;
            auto result = hygiene.mark(rules[i]->right());
            if (!result) return result.error();
            applied.mark(rules[i]);
            changed = true;
            return std::optional<Expression>{std::move(result).value()};
        }
        return std::optional<Expression>{};
    };
    return scoped_transform(value, execution, replace, false, scope);
}

Outcome<Expression> substitute_impl(const Expression &value, const Rule *const *rules,
                                    std::size_t count, Execution &execution, detail::Substitution applied = {}) {
    auto checked = detail::measure(value, execution);
    if (!checked) return checked.error();
    if (!count) return finish(value, execution);
    auto scoped = has_binding(value, execution);
    if (!scoped) return scoped.error();
    for (std::size_t i = 0; i < count && !scoped.value(); ++i) {
        scoped = has_binding(rules[i]->right(), execution);
        if (!scoped) return scoped.error();
    }
    if (!scoped.value()) {
        auto replace = [&](const Expression &node) -> Outcome<std::optional<Expression>> {
            for (std::size_t i = 0; i < count; ++i) {
                auto same = detail::structural_equal(node, rules[i]->left(), execution);
                if (!same) return same.error();
                if (same.value()) {
                    applied.mark(rules[i]);
                    return std::optional<Expression>{rules[i]->right()};
                }
            }
            return std::optional<Expression>{};
        };
        auto result = transform(value, execution, replace, false);
        if (!result) return result.error();
        return finish(std::move(result).value(), execution);
    }
    Hygiene hygiene(execution);
    checked = hygiene.reserve(value);
    if (!checked) return checked.error();
    for (std::size_t i = 0; i < count; ++i) {
        checked = hygiene.reserve(rules[i]->left());
        if (!checked) return checked.error();
        checked = hygiene.reserve(rules[i]->right());
        if (!checked) return checked.error();
    }
    checked = hygiene.reserve_context();
    if (!checked) return checked.error();
    auto marked = hygiene.mark(value);
    if (!marked) return marked.error();
    bool changed = false;
    auto result = substitute_marked(marked.value(), rules, count, execution, hygiene, nullptr, changed, applied);
    if (!result) return result.error();
    if (!changed) return finish(value, execution);
    result = hygiene.render(result.value());
    if (!result) return result.error();
    return finish(std::move(result).value(), execution);
}

Outcome<semantics::Condition> substitute_impl(semantics::Condition value, const Rule *const *rules,
                                             std::size_t count, Execution &execution, detail::Substitution applied = {}) {
    auto checked = semantics::detail::validate_condition(value, execution.context());
    if (!checked) return checked.error();
    if (!count) return value;
    Hygiene hygiene(execution);
    checked = hygiene.reserve(value);
    if (!checked) return checked.error();
    for (std::size_t i = 0; i < count; ++i) {
        checked = hygiene.reserve(rules[i]->left());
        if (!checked) return checked.error();
        checked = hygiene.reserve(rules[i]->right());
        if (!checked) return checked.error();
    }
    checked = hygiene.reserve_context();
    if (!checked) return checked.error();
    std::optional<Expression> coordinate;
    if (value.scope) coordinate = value.scope->variable;
    else if (value.property == semantics::Property::Periodic) {
        auto variable = semantics::detail::period_coordinate(value.subject, execution.context());
        if (!variable) return variable.error();
        coordinate.emplace(std::move(variable).value());
    }
    std::optional<Expression> marker;
    std::optional<Scope> scope;
    if (coordinate) {
        auto marked = hygiene.mark_variable(*coordinate);
        if (!marked) return marked.error();
        marker.emplace(std::move(marked).value());
        scope.emplace(Scope{*coordinate, *marker});
    }
    auto subject = hygiene.mark(value.subject, scope ? &*scope : nullptr);
    if (!subject) return subject.error();
    if (scope) scope.emplace(Scope{*marker, *marker});
    bool changed = false;
    subject = substitute_marked(subject.value(), rules, count, execution, hygiene,
        scope ? &*scope : nullptr, changed, applied);
    if (!subject) return subject.error();
    if (value.scope) {
        auto interval = hygiene.mark(value.scope->interval);
        if (!interval) return interval.error();
        interval = substitute_marked(interval.value(), rules, count, execution, hygiene, nullptr, changed, applied);
        if (!interval) return interval.error();
        if (!changed) return value;
        interval = hygiene.render(interval.value());
        if (!interval) return interval.error();
        value.scope->interval = std::move(interval).value();
    }
    if (!changed) return value;
    if (scope) {
        auto variable = hygiene.render_variable(*marker, subject.value(), nullptr);
        if (!variable) return variable.error();
        const Scope rendered{*marker, variable.value()};
        subject = hygiene.render(subject.value(), &rendered);
        if (!subject) return subject.error();
        if (value.scope) value.scope->variable = std::move(variable).value();
    } else {
        subject = hygiene.render(subject.value());
        if (!subject) return subject.error();
    }
    value.subject = std::move(subject).value();
    checked = semantics::detail::validate_condition(value, execution.context());
    if (!checked) return checked.error();
    return value;
}

template<class T, class Apply>
Outcome<T> apply_rules(detail::Substitution rules, Execution &execution, Apply &&apply) {
    for (std::size_t i = 0; i < rules.count; ++i) {
        auto checked = execution.step();
        if (!checked) return checked.error();
        checked = validate(rules.entries[i], execution);
        if (!checked) return checked.error();
    }
    if (rules.count <= 1) return apply(&rules.entries, rules.count);
    std::vector<const Rule *> unique;
    for (std::size_t i = 0; i < rules.count; ++i) {
        const auto &replacement = rules.entries[i];
        bool duplicate = false;
        for (const auto *previous : unique) {
            auto same = detail::structural_equal(previous->left(), replacement.left(), execution);
            if (!same) return same.error();
            if (!same.value()) continue;
            same = detail::structural_equal(previous->right(), replacement.right(), execution);
            if (!same) return same.error();
            if (!same.value())
                return Failure{ErrorCode::ConflictingRules, "different replacements for the same expression"};
            duplicate = true;
            break;
        }
        if (!duplicate) {
            auto checked = execution.nodes(unique.size() + 1);
            if (!checked) return checked.error();
            unique.push_back(&replacement);
        }
    }
    return apply(unique.data(), unique.size());
}
}

Outcome<Rule> rule(Expression left, Expression right, Context &context) {
    return detail::guarded([&]() -> Outcome<Rule> {
        Execution execution(context);
        auto checked = execution.step();
        if (!checked) return checked.error();
        checked = operands(left, right, execution);
        if (!checked) return checked.error();
        return detail::RuleAccess::make(std::move(left), std::move(right));
    });
}

bool same_structure(const Rule &left, const Rule &right) noexcept {
    return same_structure(left.left(), right.left()) && same_structure(left.right(), right.right());
}

std::uint64_t structural_hash(const Rule &value) noexcept {
    if (!value.left() || !value.right()) return 0;
    return (structural_hash(value.left()) ^ structural_hash(value.right())) * UINT64_C(1099511628211)
        + structural_hash(value.left());
}

Outcome<Expression> substitute(Expression value, const Rule &replacement, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        auto checked = validate(replacement, execution);
        if (!checked) return checked.error();
        const Rule *entry = &replacement;
        return substitute_impl(value, &entry, 1, execution);
    });
}

Outcome<Expression> detail::Substitution::apply(Expression value, Context &context) const {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return apply_rules<Expression>(*this, execution, [&](const Rule *const *selected, std::size_t size) {
            return substitute_impl(value, selected, size, execution, *this);
        });
    });
}

Outcome<Expression> substitute(Expression value, const std::vector<Rule> &replacements, Context &context) {
    return detail::Substitution{replacements.data(), replacements.size()}.apply(std::move(value), context);
}

namespace semantics {
Outcome<Condition> substitute(Condition value, const Rule &replacement, Context &context) {
    return lmcas::detail::guarded([&]() -> Outcome<Condition> {
        Execution execution(context);
        auto checked = validate(replacement, execution);
        if (!checked) return checked.error();
        const Rule *entry = &replacement;
        return substitute_impl(std::move(value), &entry, 1, execution);
    });
}

static Outcome<Condition> substitute(Condition value, lmcas::detail::Substitution applied, Context &context) {
    return lmcas::detail::guarded([&]() -> Outcome<Condition> {
        Execution execution(context);
        return apply_rules<Condition>(applied, execution, [&](const Rule *const *rules, std::size_t count) {
            return substitute_impl(std::move(value), rules, count, execution, applied);
        });
    });
}

Outcome<Condition> substitute(Condition value, const std::vector<Rule> &replacements, Context &context) {
    return substitute(std::move(value), lmcas::detail::Substitution{replacements.data(), replacements.size()}, context);
}

template<class Rules>
static Outcome<std::vector<Condition>> specialize(
    const std::vector<Condition> &conditions, const Rules &rules, Context &context) {
    using detail::take;
    return detail::checked([&]() -> Outcome<std::vector<Condition>> {
        take(lmcas::detail::Execution(context).check());
        std::vector<Condition> pending;
        for (const auto &condition : conditions) {
            auto updated = take(substitute(condition, rules, context));
            if (!same_structure(condition, updated)) {
                auto proof = take(query(updated, context));
                if (proof.verdict() == Verdict::Undetermined && !updated.scope &&
                    updated.subject.child_count() && take(free_variables(updated.subject, context)).empty()) {
                    const auto reduced = take(simplify(updated.subject, context));
                    if (reduced.kind() == ResultKind::Value &&
                        !lmcas::same_structure(updated.subject, reduced.expression())) {
                        updated.subject = reduced.expression();
                        proof = take(query(updated, context));
                    }
                }
                if (proof.conditions().empty()) {
                    if (proof.verdict() == Verdict::Proven) continue;
                    if (proof.verdict() == Verdict::Disproven)
                        return Failure{ErrorCode::Domain, "substitution violates the expression's domain"};
                }
            }
            pending.push_back(std::move(updated));
        }
        return pending;
    });
}

Outcome<std::vector<Condition>> specialize_conditions(
    const std::vector<Condition> &conditions, const Rule &replacement, Context &context) {
    return specialize(conditions, replacement, context);
}

Outcome<std::vector<Condition>> specialize_conditions(
    const std::vector<Condition> &conditions, const std::vector<Rule> &replacements, Context &context) {
    return specialize(conditions, replacements, context);
}
} // namespace semantics

Outcome<std::vector<semantics::Condition>> detail::Substitution::specialize(
    const std::vector<semantics::Condition> &conditions, Context &context) const {
    return semantics::specialize(conditions, *this, context);
}

Outcome<std::vector<Expression>> free_variables(Expression value, Context &context) {
    return detail::guarded([&]() -> Outcome<std::vector<Expression>> {
        Execution execution(context);
        auto checked = detail::measure(value, execution);
        if (!checked) return checked.error();
        std::vector<Expression> variables;
        checked = collect_variables(value, variables, execution);
        if (!checked) return checked.error();
        return variables;
    });
}

Outcome<std::optional<std::vector<Capture>>> match_expr(Expression value, Expression pattern,
    const std::vector<Expression> &variables, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<std::vector<Capture>>> {
        Execution execution(context);
        auto checked = operands(pattern, value, execution);
        if (!checked) return checked.error();
        auto slots = pattern_variables(pattern, variables, execution);
        if (!slots) return slots.error();
        auto matched = match(value, pattern, slots.value(), execution);
        if (!matched) return matched.error();
        if (!matched.value()) return std::optional<std::vector<Capture>>{};
        checked = execution.step(slots.value().size());
        if (!checked) return checked.error();
        std::vector<Capture> captures;
        captures.reserve(slots.value().size());
        for (auto &slot : slots.value())
            captures.push_back(Capture{std::move(slot.variable), std::move(*slot.value)});
        return std::optional<std::vector<Capture>>{std::move(captures)};
    });
}

Outcome<Expression> rewrite(Expression value, const Rule &replacement,
                             const std::vector<Expression> &variables, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        auto checked = validate(replacement, execution);
        if (!checked) return checked.error();
        checked = detail::measure(value, execution);
        if (!checked) return checked.error();
        auto slots = pattern_variables(replacement.left(), variables, execution);
        if (!slots) return slots.error();
        auto scoped = has_binding(value, execution);
        if (!scoped) return scoped.error();
        if (!scoped.value()) {
            scoped = has_binding(replacement.right(), execution);
            if (!scoped) return scoped.error();
        }
        if (scoped.value()) {
            Hygiene hygiene(execution);
            checked = hygiene.reserve(value);
            if (!checked) return checked.error();
            checked = hygiene.reserve(replacement.left());
            if (!checked) return checked.error();
            checked = hygiene.reserve(replacement.right());
            if (!checked) return checked.error();
            checked = hygiene.reserve_context();
            if (!checked) return checked.error();
            auto marked = hygiene.mark(value);
            if (!marked) return marked.error();
            bool changed = false;
            auto replace = [&](const Expression &node, const Scope *scope) -> Outcome<std::optional<Expression>> {
                auto charged = execution.step(slots.value().size());
                if (!charged) return charged.error();
                for (auto &slot : slots.value()) slot.value.reset();
                auto matched = hygiene.match(node, replacement.left(), slots.value(), scope);
                if (!matched) return matched.error();
                if (!matched.value()) return std::optional<Expression>{};
                auto result = hygiene.mark(replacement.right(), nullptr, &slots.value());
                if (!result) return result.error();
                changed = true;
                return std::optional<Expression>{std::move(result).value()};
            };
            auto result = scoped_transform(marked.value(), execution, replace, true);
            if (!result) return result.error();
            if (!changed) return finish(value, execution);
            result = hygiene.render(result.value());
            if (!result) return result.error();
            return finish(std::move(result).value(), execution);
        }
        auto replace = [&](const Expression &node) -> Outcome<std::optional<Expression>> {
            auto charged = execution.step(slots.value().size());
            if (!charged) return charged.error();
            for (auto &slot : slots.value()) slot.value.reset();
            auto matched = match(node, replacement.left(), slots.value(), execution);
            if (!matched) return matched.error();
            if (!matched.value()) return std::optional<Expression>{};
            if (slots.value().empty()) return std::optional<Expression>{replacement.right()};
            auto capture = [&](const Expression &part) -> Outcome<std::optional<Expression>> {
                auto slot = variable_slot(part, slots.value(), execution);
                if (!slot) return slot.error();
                if (slot.value()) return slot.value()->value;
                return std::optional<Expression>{};
            };
            auto result = transform(replacement.right(), execution, capture, false);
            if (!result) return result.error();
            return std::optional<Expression>{std::move(result).value()};
        };
        auto result = transform(value, execution, replace, true);
        if (!result) return result.error();
        return finish(std::move(result).value(), execution);
    });
}
} // namespace lmcas
