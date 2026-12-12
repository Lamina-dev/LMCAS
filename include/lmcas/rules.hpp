#pragma once

#include <lmcas/expression.hpp>

namespace lmcas {
namespace detail { struct RuleAccess; }

class Rule {
public:
    Rule(const Rule &) noexcept = default;
    Rule(Rule &&) noexcept = default;
    Rule &operator=(const Rule &) noexcept = default;
    Rule &operator=(Rule &&) noexcept = default;
    ~Rule() = default;
    const Expression &left() const noexcept { return left_; }
    const Expression &right() const noexcept { return right_; }

private:
    Rule(Expression left, Expression right) noexcept
        : left_(std::move(left)), right_(std::move(right)) {}
    friend struct detail::RuleAccess;
    Expression left_;
    Expression right_;
};

/* Scalar rules include propositions. General-value variable patterns accept any
 * shape; set-builder patterns accept sets. Application preserves replacement
 * structure; explicit simplification is a separate operation. */
LMCAS_KERNEL_API Outcome<Rule> rule(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API bool same_structure(const Rule &left, const Rule &right) noexcept;
LMCAS_KERNEL_API std::uint64_t structural_hash(const Rule &value) noexcept;
LMCAS_KERNEL_API Outcome<Expression> substitute(Expression value, const Rule &replacement, Context &context);
LMCAS_KERNEL_API Outcome<Expression> substitute(Expression value, const std::vector<Rule> &replacements,
                                                Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Expression>> free_variables(Expression value, Context &context);

struct Capture {
    Expression variable;
    Expression value;
};

/* Variables have set semantics and must occur as symbols in the pattern.
 * Captures follow the first occurrence order of the supplied variable list. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<Capture>>> match_expr(
    Expression value, Expression pattern, const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<Expression> rewrite(Expression value, const Rule &replacement,
                                            const std::vector<Expression> &variables, Context &context);

} // namespace lmcas
