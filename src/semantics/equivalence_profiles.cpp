#include <lmcas/equivalence.hpp>
#include <lmcas/algebra.hpp>

#include "algebra/tasks_internal.hpp"
#include "algebra/polynomial_internal.hpp"
#include "internal.hpp"
#include "reasoning.hpp"
#include "trig_polynomial.hpp"
#include "core/node_budget_scope.hpp"

namespace lmcas {
namespace {
using algebra::polynomial_detail::take;
using semantics::EquivalenceOptions;
using semantics::EquivalenceProfile;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;

class ProfileWork {
public:
    ProfileWork(const EquivalenceOptions &options, Context &context, std::size_t baseline,
                bool double_angles = false)
        : execution_(context), options_(options), double_angles_(double_angles) {
        const auto maximum = std::numeric_limits<std::size_t>::max();
        limit_ = options.max_node_growth == Budget::unlimited ||
            (options.max_node_growth && baseline > maximum / options.max_node_growth) ?
            maximum : baseline * options.max_node_growth;
        limit_ = std::min(limit_, context.budget().max_output_nodes);
    }
    std::size_t node_limit() const noexcept { return limit_; }
    Context &context() { return execution_.context(); }
    void step() {
        take(execution_.step());
        if (options_.max_steps != Budget::unlimited && steps_ == options_.max_steps)
            throw Failure{ErrorCode::ResourceLimit, "equivalence rewrite step limit exceeded"};
        if (steps_ != Budget::unlimited) ++steps_;
    }
    void size(std::size_t count) {
        take(execution_.nodes(count));
        if (count > limit_) throw Failure{ErrorCode::ResourceLimit, "equivalence node growth limit exceeded"};
    }
    std::size_t count(const Expression &value) { return detail::ExpressionAccess::get(value)->occurrences; }
    void candidate(const Expression &value) { size(count(value)); }
    Expression unary(Function function, Expression value) {
        size(sum(1, count(value)));
        return take(apply(function, std::move(value), context()));
    }
    Expression binary(Kind kind, Expression left, Expression right) {
        size(sum(sum(1, count(left)), count(right)));
        return take(detail::binary(kind, std::move(left), std::move(right), execution_));
    }
    std::size_t sum(std::size_t a, std::size_t b) {
        if (a > std::numeric_limits<std::size_t>::max() - b)
            throw Failure{ErrorCode::ResourceLimit, "equivalence node count overflow"};
        return a + b;
    }
    bool equal(const Expression &left, const Expression &right) {
        step();
        return take(detail::structural_equal(left, right, execution_));
    }
    bool integer_value(const Expression &value, std::int64_t integer_value) {
        if (value.kind() != Kind::Number || value.precision()) return false;
        return take(numeric_equal(value, take(integer(integer_value, context())), context()));
    }
    std::optional<Expression> negative(const Expression &value) {
        if (value.kind() == Kind::Negate) return take(value.child(0));
        if (value.kind() == Kind::Multiply) {
            auto a = take(value.child(0)), b = take(value.child(1));
            if (integer_value(a, -1)) return b;
            if (integer_value(b, -1)) return a;
        }
        return {};
    }
    std::pair<Expression, bool> visit(const Expression &input, std::size_t depth = 1) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (depth > options_.max_depth)
            throw Failure{ErrorCode::ResourceLimit, "equivalence rewrite depth limit exceeded"};
        candidate(input);
        if (input.precision() || input.kind() == Kind::Approximate || input.kind() == Kind::RoundResult)
            return {input, false};
        if (detail::is_binding(input.kind())) return {input, false};
        const auto *compound = detail::compound(*detail::ExpressionAccess::get(input));
        if (!compound) return {input, true};
        bool exact = true, changed = false;
        std::size_t nodes = 1;
        auto children = take(detail::map_children(compound->children,
            [&](const Expression &child) -> Outcome<Expression> {
                auto result = visit(child, depth + 1);
                exact = exact && result.second;
                changed = changed || !equal(child, result.first);
                nodes = sum(nodes, count(result.first));
                size(nodes);
                return std::move(result.first);
            }));
        auto value = changed ? take(detail::rebuild_structure(input, std::move(children), execution_)) : input;
        if (!exact || options_.profile == EquivalenceProfile::Core) return {std::move(value), exact};
        if (options_.profile == EquivalenceProfile::TrigBasic) value = trig(std::move(value));
        else value = exp_log(std::move(value));
        candidate(value);
        return {std::move(value), true};
    }
    Expression trig(Expression value) {
        // One direction gives a common polynomial basis without rewrite cycles.
        if (!double_angles_ && value.kind() == Kind::Power && integer_value(take(value.child(1)), 2)) {
            auto base = take(value.child(0));
            if (base.function() == Function::Cos) {
                auto sine = unary(Function::Sin, take(base.child(0)));
                return binary(Kind::Subtract, take(integer(1, context())),
                    binary(Kind::Power, sine, take(integer(2, context()))));
            }
        }
        if (value.function() != Function::Sin && value.function() != Function::Cos) return value;
        const auto function = *value.function();
        auto argument = take(value.child(0));
        if (auto positive = negative(argument)) {
            auto call = unary(function, std::move(*positive));
            return function == Function::Sin ? binary(Kind::Multiply, take(integer(-1, context())), call) : call;
        }
        if (!double_angles_ || argument.kind() != Kind::Multiply) return value;
        auto a = take(argument.child(0)), b = take(argument.child(1));
        std::optional<Expression> half;
        if (integer_value(a, 2)) half = b;
        else if (integer_value(b, 2)) half = a;
        if (!half) return value;
        auto sine = unary(Function::Sin, *half);
        if (function == Function::Sin)
            return binary(Kind::Multiply, take(integer(2, context())),
                binary(Kind::Multiply, sine, unary(Function::Cos, *half)));
        return binary(Kind::Subtract, take(integer(1, context())),
            binary(Kind::Multiply, take(integer(2, context())),
                binary(Kind::Power, sine, take(integer(2, context())))));
    }
    Expression exp_log(Expression value) {
        if (value.function() != Function::Exp) return value;
        auto argument = take(value.child(0));
        if (argument.function() == Function::Ln) {
            auto inner = take(argument.child(0));
            if (take(semantics::query(inner, Property::Nonzero, context())).verdict() == Verdict::Proven)
                return inner;
        }
        auto positive = negative(argument);
        if (!positive || positive->function() != Function::LambertW) return value;
        auto inner = take(positive->child(0));
        if (take(semantics::query(inner, Property::Positive, context())).verdict() != Verdict::Proven) return value;
        return binary(Kind::Divide, *positive, inner);
    }
private:
    detail::Execution execution_;
    const EquivalenceOptions &options_;
    std::size_t steps_ = 0, limit_ = 0;
    bool double_angles_;
};

std::size_t input_size(const Expression &value, Context &context) {
    detail::Execution execution(context);
    take(detail::measure(value, execution));
    return detail::ExpressionAccess::get(value)->occurrences;
}

void original_domain(const Expression &value, std::vector<semantics::Condition> &conditions, Context &context) {
    const auto proof = take(semantics::query(value, Property::Defined, context));
    if (proof.verdict() == Verdict::Disproven && proof.conditions().empty())
        throw Failure{ErrorCode::Domain, "undefined equivalence operand"};
    if (proof.verdict() != Verdict::Proven) conditions.push_back({value, Property::Defined});
    else conditions.insert(conditions.end(), proof.conditions().begin(), proof.conditions().end());
}
}

namespace semantics {
Outcome<Proof> equivalent(const Expression &left, const Expression &right,
                          const EquivalenceOptions &options, Context &context) {
    return lmcas::detail::guarded([&]() -> Outcome<Proof> { try {
        if (options.profile != EquivalenceProfile::Core && options.profile != EquivalenceProfile::TrigBasic &&
            options.profile != EquivalenceProfile::ExpLogBasic)
            return Failure{ErrorCode::InvalidArgument, "invalid equivalence profile"};
        const auto a = input_size(left, context), b = input_size(right, context);
        if (a > std::numeric_limits<std::size_t>::max() - b)
            return Failure{ErrorCode::ResourceLimit, "equivalence input size overflow"};
        ProfileWork work(options, context, a + b);
        lmcas::detail::NodeBudgetScope node_budget(context, work.node_limit());
        if (!node_budget) return node_budget.error();
        work.size(a + b);
        auto lhs = work.visit(left).first, rhs = work.visit(right).first;
        work.step();
        lmcas::detail::Execution execution(context);
        auto proof = options.profile == EquivalenceProfile::TrigBasic && detail::trig_identity(left, right, execution) ?
            detail::SemanticAccess::proof(Verdict::Proven) : take(equivalent(lhs, rhs, context));
        std::vector<Condition> conditions = proof.conditions();
        original_domain(left, conditions, context);
        original_domain(right, conditions, context);
        return detail::SemanticAccess::proof(proof.verdict(), std::move(conditions));
    } catch (const Failure &failure) { return failure; } });
}
}

namespace algebra::task_detail {
Outcome<semantics::Result> trigonometric(Expression value, Context &context) {
    return detail::guarded([&]() -> Outcome<semantics::Result> { try {
        const EquivalenceOptions options{EquivalenceProfile::TrigBasic, context.budget().max_steps,
            context.budget().max_depth, std::numeric_limits<std::size_t>::max()};
        ProfileWork work(options, context, input_size(value, context));
        detail::Execution execution(context);
        auto polynomial = semantics::detail::trig_polynomial(value, execution);
        auto rewritten = polynomial ? std::move(*polynomial) : work.visit(value).first;
        auto simplified = take(semantics::formal_simplify(rewritten, context));
        auto conditions = simplified.conditions();
        if (auto phase = semantics::detail::Reasoning(context).sine_phase(simplified.expression())) {
            simplified = take(semantics::formal_simplify(*phase, context));
        } else if (!polynomial) {
            ProfileWork angles(options, context, input_size(value, context), true);
            rewritten = angles.visit(simplified.expression()).first;
            // Collect the polynomial terms introduced by the trigonometric rewrites.
            auto expanded = take(algebra::expand(std::move(rewritten), context));
            conditions.insert(conditions.end(), expanded.conditions().begin(), expanded.conditions().end());
            simplified = take(semantics::formal_simplify(expanded.expression(), context));
        }
        conditions.insert(conditions.end(), simplified.conditions().begin(), simplified.conditions().end());
        original_domain(value, conditions, context);
        const auto kind = conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, simplified.expression(), std::move(conditions));
    } catch (const Failure &failure) { return failure; } });
}
}
} // namespace lmcas
