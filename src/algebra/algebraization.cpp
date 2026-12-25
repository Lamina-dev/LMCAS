#include <lmcas/algebraization.hpp>

#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"

#include <unordered_map>
#include <unordered_set>

namespace lmcas::algebra {
namespace {
using detail::Execution;
using detail::Recursion;
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;
struct Unsupported {};

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

class AlgebraizationWork {
public:
    AlgebraizationWork(const std::vector<Expression> &variables, AlgebraizationPolicy policy, Context &context)
        : execution_(context), declared_(variables), policy_(policy) {
        step();
        if (policy != AlgebraizationPolicy::PolynomialAtoms && policy != AlgebraizationPolicy::DependentCalls)
            throw Failure{ErrorCode::InvalidArgument, "unknown algebraization policy"};
        storage(variables.size());
        result_.variables.reserve(variables.size());
        for (const auto &variable : variables) {
            take(detail::measure(variable, execution_));
            if (variable.kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "algebraization variables must be symbols"};
            if (!variables_.insert(variable.symbol_name()).second)
                throw Failure{ErrorCode::InvalidArgument, "duplicate algebraization variable"};
            names_.insert(variable.symbol_name());
            result_.variables.push_back(variable);
        }
    }
    Algebraization run(const std::vector<Expression> &expressions) {
        storage(expressions.size());
        for (const auto &expression : expressions) {
            take(detail::measure(expression, execution_));
            if (!(expression.shape() == Shape{})) throw Unsupported{};
            inspect(expression);
        }
        detail::AssumptionScope scope(context(), result_.conditions);
        result_.expressions.reserve(expressions.size());
        for (const auto &expression : expressions)
            result_.expressions.push_back(policy_ == AlgebraizationPolicy::PolynomialAtoms ?
                polynomial(expression) : dependent(expression, true));
        relations();
        for (const auto &expression : result_.expressions) output(expression);
        for (const auto &variable : result_.variables) output(variable);
        for (const auto &replacement : result_.restoration) {
            output(replacement.left()); output(replacement.right());
        }
        for (const auto &relation : result_.zero_relations) output(relation);
        for (const auto &condition : result_.conditions) output(condition.subject);
        return std::move(result_);
    }
private:
    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    std::size_t next_size(std::size_t size) {
        if (size == std::numeric_limits<std::size_t>::max())
            throw Failure{ErrorCode::ResourceLimit, "algebraization storage overflow"};
        storage(size + 1);
        return size + 1;
    }
    void storage(std::size_t size) {
        take(execution_.terms(size));
        take(execution_.nodes(size));
    }
    const Expression &one() {
        if (!one_) one_ = take(integer(1, context()));
        return *one_;
    }
    bool same(const Expression &a, const Expression &b) {
        return take(detail::structural_equal(a, b, execution_));
    }
    static bool unchanged(const Expression &a, const Expression &b) {
        return detail::ExpressionAccess::get(a) == detail::ExpressionAccess::get(b);
    }
    void inspect(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.precision() || value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult)
            throw Unsupported{};
        if (const auto number = value.number_properties(); number && !number->finite) throw Unsupported{};
        if (value.kind() == Kind::Symbol && names_.find(value.symbol_name()) == names_.end()) {
            next_size(names_.size());
            names_.insert(value.symbol_name());
        }
        if (const auto *variable = detail::binding_variable(value)) inspect(*variable);
        for (std::size_t i = 0; i < value.child_count(); ++i) inspect(take(value.child(i)));
    }
    bool depends(const Expression &value) {
        for (const auto &variable : declared_) {
            step();
            if (take(detail::occurs_free(value, variable, execution_))) return true;
        }
        return false;
    }
    void require(const Expression &subject, Property property) {
        const auto proof = take(semantics::query(subject, property, context()));
        if (proof.verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "algebraization requires finite defined scalar values"};
        if (proof.verdict() == Verdict::Proven) return;
        for (const auto &condition : result_.conditions) {
            step();
            if (condition.property == property && same(condition.subject, subject)) return;
        }
        next_size(result_.conditions.size());
        result_.conditions.push_back({subject, property});
    }
    Expression fresh_symbol() {
        for (;;) {
            step();
            if (next_name_ == std::numeric_limits<std::size_t>::max())
                throw Failure{ErrorCode::ResourceLimit, "algebraization name space exhausted"};
            const auto name = "__algebra_" + std::to_string(next_name_++);
            if (names_.find(name) != names_.end()) continue;
            auto variable = take(detail::fresh_variable(name, {}, execution_));
            if (names_.find(variable.symbol_name()) != names_.end()) continue;
            return variable;
        }
    }
    Expression atom(const Expression &value) {
        const auto hash = structural_hash(value);
        const auto range = atoms_.equal_range(hash);
        for (auto it = range.first; it != range.second; ++it) {
            step();
            const auto &replacement = result_.restoration[it->second];
            if (same(replacement.right(), value)) return replacement.left();
        }
        require(value, Property::Finite);
        auto variable = fresh_symbol();
        next_size(result_.variables.size());
        next_size(result_.restoration.size());
        names_.insert(variable.symbol_name());
        variables_.insert(variable.symbol_name());
        result_.variables.push_back(variable);
        atoms_.emplace(hash, result_.restoration.size());
        result_.restoration.push_back(take(rule(variable, value, context())));
        return variable;
    }
    Expression polynomial(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.kind() == Kind::Number) return value;
        if (value.kind() == Kind::Symbol) {
            if (variables_.find(value.symbol_name()) == variables_.end()) {
                next_size(result_.variables.size());
                variables_.insert(value.symbol_name());
                result_.variables.push_back(value);
            }
            return value;
        }
        if (value.kind() == Kind::Call) {
            if (!depends(value)) {
                const auto simplified = take(semantics::simplify(value, context()));
                if (simplified.expression().kind() == Kind::Number && simplified.conditions().empty())
                    return simplified.expression();
            }
            return atom(value);
        }
        const auto kind = value.kind();
        if (kind == Kind::NaryAdd || kind == Kind::NaryMultiply) {
            std::vector<Expression> children;
            for (std::size_t i = 0; i < value.child_count(); ++i) {
                const auto original = take(value.child(i));
                auto child = polynomial(original);
                if (children.empty() && !unchanged(child, original)) {
                    storage(value.child_count());
                    children.reserve(value.child_count());
                    for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
                    children.push_back(std::move(child));
                } else if (!children.empty()) {
                    children.push_back(std::move(child));
                }
            }
            return children.empty() ? value :
                take(detail::rebuild_structure(value, detail::Children(std::move(children)), execution_));
        }
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
            kind != Kind::Divide && kind != Kind::Negate && kind != Kind::Power) return atom(value);
        const auto original_left = take(value.child(0));
        auto left = polynomial(original_left);
        if (kind == Kind::Negate) {
            if (unchanged(left, original_left)) return value;
            return take(detail::rebuild_structure(value, {std::move(left)}, execution_));
        }
        const auto original_right = take(value.child(1));
        if (kind == Kind::Power) {
            const auto exponent = original_right.number_properties();
            if (!exponent || !exponent->integer || exponent->signbit) return atom(value);
            if (exponent->zero) {
                require(original_left, Property::Nonzero);
                return one();
            }
            if (unchanged(left, original_left)) return value;
            return take(detail::rebuild_structure(value, {std::move(left), original_right}, execution_));
        }
        if (kind == Kind::Divide) {
            if (const auto divisor = original_right.number_properties()) {
                if (divisor->zero) throw Failure{ErrorCode::Domain, "algebraization division by zero"};
            } else {
                (void)polynomial(original_right);
                require(original_right, Property::Nonzero);
                const auto reciprocal = take(divide(one(), original_right, context()));
                return take(multiply(std::move(left), atom(reciprocal), context()));
            }
        }
        auto right = polynomial(original_right);
        if (unchanged(left, original_left) && unchanged(right, original_right)) return value;
        return take(detail::rebuild_structure(value, {std::move(left), std::move(right)}, execution_));
    }
    Expression dependent(const Expression &value, bool emit) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.binding_scope()) return value;
        if (value.kind() == Kind::Call) {
            if (!depends(value)) return value;
            const auto replacement = atom(value);
            for (std::size_t i = 0; i < value.child_count(); ++i) (void)dependent(take(value.child(i)), false);
            return emit ? replacement : value;
        }
        if (!emit) {
            for (std::size_t i = 0; i < value.child_count(); ++i) (void)dependent(take(value.child(i)), false);
            return value;
        }
        if (value.child_count() == 0) return value;
        if (value.child_count() > 2) {
            std::vector<Expression> children;
            for (std::size_t i = 0; i < value.child_count(); ++i) {
                const auto original = take(value.child(i));
                auto child = dependent(original, true);
                if (children.empty() && unchanged(child, original)) continue;
                if (children.empty()) {
                    children.reserve(value.child_count());
                    for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
                }
                children.push_back(std::move(child));
            }
            if (children.empty()) return value;
            return take(detail::rebuild_structure(value, std::move(children), execution_));
        }
        const auto original_left = take(value.child(0));
        auto left = dependent(original_left, true);
        if (value.child_count() == 1) {
            if (unchanged(left, original_left)) return value;
            return take(detail::rebuild_structure(value, {std::move(left)}, execution_));
        }
        const auto original_right = take(value.child(1));
        auto right = dependent(original_right, true);
        if (unchanged(left, original_left) && unchanged(right, original_right)) return value;
        return take(detail::rebuild_structure(value, {std::move(left), std::move(right)}, execution_));
    }
    bool negative_of(const Expression &value, const Expression &other) {
        if (value.kind() == Kind::Negate) return same(take(value.child(0)), other);
        if (value.kind() == Kind::Multiply) {
            const auto a = take(value.child(0)), b = take(value.child(1));
            for (const auto &parts : {std::pair<const Expression *, const Expression *>{&a, &b}, {&b, &a}}) {
                const auto number = parts.first->number_properties();
                if (number && number->integer && number->signbit) {
                    if (!minus_one_) minus_one_ = take(negate(one(), context()));
                    if (take(numeric_equal(*parts.first, *minus_one_, context())) && same(*parts.second, other))
                        return true;
                }
            }
        }
        if (value.number_properties() && other.number_properties())
            return take(numeric_equal(value, take(negate(other, context())), context()));
        return false;
    }
    void relations() {
        for (std::size_t i = 0; i < result_.restoration.size(); ++i) {
            const auto &a = result_.restoration[i];
            const auto first = a.right().function();
            if (first != Function::Sin && first != Function::Cos && first != Function::Exp) continue;
            const auto argument = take(a.right().child(0));
            for (std::size_t j = i + 1; j < result_.restoration.size(); ++j) {
                step();
                const auto &b = result_.restoration[j];
                const auto second = b.right().function();
                std::optional<Expression> relation;
                if ((first == Function::Sin && second == Function::Cos) ||
                    (first == Function::Cos && second == Function::Sin)) {
                    if (same(argument, take(b.right().child(0)))) {
                        const auto two = take(integer(2, context()));
                        relation = take(subtract(take(add(take(power(a.left(), two, context())),
                            take(power(b.left(), two, context())), context())), one(), context()));
                    }
                } else if (first == Function::Exp && second == Function::Exp) {
                    const auto other = take(b.right().child(0));
                    if (negative_of(argument, other) || negative_of(other, argument))
                        relation = take(subtract(take(multiply(a.left(), b.left(), context())), one(), context()));
                }
                if (relation) {
                    next_size(result_.zero_relations.size());
                    result_.zero_relations.push_back(std::move(*relation));
                }
            }
        }
    }
    void output(const Expression &value) {
        step();
        const auto count = detail::ExpressionAccess::get(value)->occurrences;
        if (count > std::numeric_limits<std::size_t>::max() - output_nodes_)
            throw Failure{ErrorCode::ResourceLimit, "algebraization output overflow"};
        output_nodes_ += count;
        take(execution_.nodes(output_nodes_));
    }

    Execution execution_;
    const std::vector<Expression> &declared_;
    AlgebraizationPolicy policy_;
    Algebraization result_;
    std::unordered_set<std::string_view> names_, variables_;
    std::unordered_multimap<std::uint64_t, std::size_t> atoms_;
    std::optional<Expression> one_, minus_one_;
    std::size_t next_name_ = 0, output_nodes_ = 0;
};
} // namespace

Outcome<std::optional<Algebraization>> algebraize(const std::vector<Expression> &expressions,
    const std::vector<Expression> &variables, AlgebraizationPolicy policy, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<Algebraization>> {
        try { return std::optional<Algebraization>{AlgebraizationWork(variables, policy, context).run(expressions)}; }
        catch (const Unsupported &) { return std::optional<Algebraization>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::algebra
