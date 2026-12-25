#include "primitive.hpp"
#include "algebraic.hpp"
#include "calculus/differentiation_internal.hpp"
#include "calculus/limits/internal.hpp"
#include "algebra/rational_projection.hpp"
#include "semantics/internal.hpp"
#include "core/profile.hpp"
#include "algebra/sparse_polynomial.hpp"
#include <lmcas/algebraization.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <unordered_map>
#include <unordered_set>

namespace lmcas::calculus {
namespace {
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;

bool contains_condition(const std::vector<semantics::Condition> &conditions,
    const semantics::Condition &condition, detail::Execution &execution) {
    for (const auto &old : conditions) {
        take(execution.step());
        if (take(semantics::detail::condition_equal(old, condition, execution, false))) {
            if (old.truth != condition.truth)
                throw Failure{ErrorCode::Domain, "real primitive premises conflict"};
            return true;
        }
    }
    return false;
}

Expression stored_value(const Expression &value, detail::Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (!(value.shape() == Shape{})) throw Unsupported{};
    if (value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult) throw Unsupported{};
    if (const auto *number = detail::number(value)) {
        if (!number->is_finite())
            throw Failure{ErrorCode::Domain, "real primitive input must be finite"};
        return number->is_approximate() ?
            take(detail::make_number(number->exact_value(execution), execution)) : value;
    }
    if (!value.child_count()) return value;
    if (value.child_count() == 1) {
        const auto original = take(value.child(0));
        auto child = stored_value(original, execution);
        if (detail::ExpressionAccess::get(original) == detail::ExpressionAccess::get(child)) return value;
        return take(detail::rebuild_structure(value, detail::Children(std::move(child)), execution));
    }
    if (value.child_count() == 2) {
        const auto original_left = take(value.child(0)), original_right = take(value.child(1));
        auto left = stored_value(original_left, execution), right = stored_value(original_right, execution);
        if (detail::ExpressionAccess::get(original_left) == detail::ExpressionAccess::get(left) &&
            detail::ExpressionAccess::get(original_right) == detail::ExpressionAccess::get(right)) return value;
        return take(detail::rebuild_structure(value, detail::Children(std::move(left), std::move(right)), execution));
    }
    std::vector<Expression> children;
    for (std::size_t i = 0; i < value.child_count(); ++i) {
        const auto original = take(value.child(i));
        auto child = stored_value(original, execution);
        if (children.empty() && detail::ExpressionAccess::get(original) != detail::ExpressionAccess::get(child)) {
            take(execution.terms(value.child_count()));
            children.reserve(value.child_count());
            for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
            children.push_back(std::move(child));
        } else if (!children.empty()) {
            children.push_back(std::move(child));
        }
    }
    return children.empty() ? value :
        take(detail::rebuild_structure(value, detail::Children(std::move(children)), execution));
}
}

ConditionalWork::ConditionalWork(Context &context)
    : execution_(context), zero_(take(integer(0, context))), one_(take(integer(1, context))) {}

primitive_detail::RealPrimitiveWork::RealPrimitiveWork(Context &context, const RealPrimitiveWork *parent)
    : ConditionalWork(context), active_(parent ? parent->active_ : nullptr),
      allow_parts_(parent ? parent->allow_parts_ : true) {}

void ConditionalWork::step() { take(execution_.step()); }

void ConditionalWork::append(const semantics::Condition &condition) {
    step();
    if (contains_condition(conditions_, condition, execution_)) return;
    const auto *facts = semantics::detail::ScopedFacts::current(context());
    if (facts && facts->scope() == detail::AssumptionScope::current(context()) &&
        facts->facts() && contains_condition(*facts->facts(), condition, execution_)) return;
    const auto proof = [&] {
        detail::AssumptionScope scope(context(), conditions_);
        return take(semantics::query(condition, context()));
    }();
    if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) {
        if (proof.verdict() != Verdict::Proven)
            throw Failure{ErrorCode::Domain, "real primitive premise is false"};
        return;
    }
    take(execution_.terms(conditions_.size() + 1));
    conditions_.push_back(condition);
}

void ConditionalWork::require(const Expression &value, Property property) {
    if (property == Property::Nonzero) require_nonzero(value);
    else append({value, property, true});
}

void ConditionalWork::input(const Expression &value) {
    take(detail::measure(value, execution_));
    domain(value);
}

Expression ConditionalWork::stored_input(Expression value) {
    take(detail::measure(value, execution_));
    auto stored = stored_value(value, execution_);
    domain(stored);
    return stored;
}

Expression ConditionalWork::stored_scalar(Expression value) {
    take(detail::measure(value, execution_));
    auto stored = stored_value(value, execution_);
    domain(stored, false);
    return stored;
}

void ConditionalWork::append_guarded(const semantics::Condition &condition, const Expression &guard) {
    if (condition.scope) throw Unsupported{};
    std::optional<semantics::Condition> guarded;
    {
        detail::AssumptionScope declared(context(), conditions_);
        semantics::detail::ScopedFacts facts(context());
        const bool implied = [&] {
            const auto defined = take(semantics::query(guard, Property::Defined, context()));
            if (defined.verdict() != Verdict::Proven || !defined.conditions().empty()) return false;
            const auto truth = take(semantics::query(guard, Property::Truth, context()));
            if (truth.verdict() == Verdict::Disproven && truth.conditions().empty()) return true;
            const std::vector<semantics::Condition> region{{guard, Property::Truth}};
            detail::AssumptionScope selected(context(), region);
            const auto proof = take(semantics::query(condition, context()));
            return proof.verdict() == Verdict::Proven && proof.conditions().empty();
        }();
        if (implied) return;
        std::optional<RelationOp> operation;
        if (condition.truth) {
            switch (condition.property) {
            case Property::Zero: operation = RelationOp::Equal; break;
            case Property::Nonzero: operation = RelationOp::NotEqual; break;
            case Property::Positive: operation = RelationOp::Greater; break;
            case Property::Nonnegative: operation = RelationOp::GreaterEqual; break;
            case Property::Negative: operation = RelationOp::Less; break;
            case Property::Nonpositive: operation = RelationOp::LessEqual; break;
            default: break;
            }
        }
        if (operation) {
            const auto defined = take(semantics::query(condition.subject, Property::Defined, context()));
            const bool ordered = *operation != RelationOp::Equal && *operation != RelationOp::NotEqual;
            const bool comparable = [&] {
                if (defined.verdict() != Verdict::Proven || !defined.conditions().empty()) return false;
                if (!ordered) return true;
                const auto real = take(semantics::query(condition.subject, Property::ExtendedReal, context()));
                return real.verdict() == Verdict::Proven && real.conditions().empty();
            }();
            if (comparable) {
                const auto predicate = take(relations::relation(*operation, condition.subject, zero_, context()));
                guarded = semantics::Condition{take(relations::logical_implies(guard, predicate, context())), Property::Truth};
            }
        }
        if (!guarded) {
            const auto neutral = [&]() -> Expression {
                if (condition.property == Property::Truth)
                    return take(relations::relation(condition.truth ? RelationOp::Equal : RelationOp::NotEqual,
                        zero_, zero_, context()));
                for (const auto candidate : {0, 1, -1}) {
                    const auto value = candidate == 0 ? zero_ : candidate == 1 ? one_ : negative(one_);
                    const auto proof = take(semantics::query(value, condition.property, context()));
                    if (proof.conditions().empty() &&
                        proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven)) return value;
                }
                throw Unsupported{};
            }();
            guarded = semantics::Condition{take(piecewise({{condition.subject, guard}}, neutral, context())),
                condition.property, condition.truth};
        }
    }
    append(*guarded);
}

void ConditionalWork::piecewise_domain(const Expression &value, bool real) {
    detail::AssumptionScope declared(context(), conditions_);
    auto guard = take(relations::relation(RelationOp::Equal, zero_, zero_, context()));
    std::vector<semantics::Condition> path;
    for (std::size_t i = 0; i + 1 < value.child_count(); i += 2) {
        const auto predicate = take(value.child(i + 1));
        ConditionalWork predicate_work(context());
        semantics::Verdict truth = Verdict::Undetermined;
        {
            detail::AssumptionScope scope(context(), path);
            semantics::detail::ScopedFacts facts(context());
            predicate_work.require(predicate, Property::Defined);
            const auto proof = take(semantics::query(predicate, Property::Truth, context()));
            if (proof.conditions().empty()) truth = proof.verdict();
        }
        for (const auto &condition : predicate_work.conditions()) append_guarded(condition, guard);
        if (truth != Verdict::Disproven) {
            auto branch_path = path;
            branch_path.push_back({predicate, Property::Truth});
            ConditionalWork branch(context());
            {
                detail::AssumptionScope scope(context(), branch_path);
                semantics::detail::ScopedFacts facts(context());
                branch.domain(take(value.child(i)), real);
            }
            const auto selected = take(relations::logical_and(guard, predicate, context()));
            for (const auto &condition : branch.conditions()) append_guarded(condition, selected);
            if (truth == Verdict::Proven) return;
        }
        path.push_back({predicate, Property::Truth, false});
        guard = take(relations::logical_and(guard,
            take(relations::logical_not(predicate, context())), context()));
    }
    if (value.child_count() % 2) {
        ConditionalWork branch(context());
        {
            detail::AssumptionScope scope(context(), path);
            semantics::detail::ScopedFacts facts(context());
            branch.domain(take(value.child(value.child_count() - 1)), real);
        }
        for (const auto &condition : branch.conditions()) append_guarded(condition, guard);
    } else {
        append({take(relations::logical_not(guard, context())), Property::Truth});
    }
}

void ConditionalWork::require_nonzero(const Expression &value) {
    detail::Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    step();
    const auto kind = value.kind();
    const bool product = kind == Kind::Multiply || kind == Kind::Divide ||
        kind == Kind::NaryMultiply || kind == Kind::Negate;
    const bool root = value.function() == Function::Sqrt || value.function() == Function::Abs;
    bool power = false;
    if (kind == Kind::Power) {
        const auto exponent = take(value.child(1)).number_properties();
        power = exponent && exponent->finite && !exponent->zero;
    }
    if (!value.quantity() && (product || root || power)) {
        if (product) {
            for (std::size_t i = 0; i < value.child_count(); ++i)
                require_nonzero(take(value.child(i)));
        } else require_nonzero(take(value.child(0)));
        return;
    }
    append({value, Property::Nonzero, true});
}

void ConditionalWork::domain(const Expression &value, bool real) {
    std::unordered_map<const detail::Node *, bool> visited;
    const auto visit = [&](const auto &self, const Expression &value, bool real_value) -> void {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (!(value.shape() == Shape{})) throw Unsupported{};
        if (value.precision() || value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult)
            throw Unsupported{};
        if (const auto *number = detail::number(value); number && number->is_finite() && !value.quantity())
            return;
        // A real certificate also covers a later finite-domain visit of a shared node.
        auto [entry, fresh] = visited.try_emplace(detail::ExpressionAccess::get(value), real_value);
        if (!fresh) {
            if (entry->second || !real_value) return;
            entry->second = true;
        }
        if (value.kind() == Kind::Piecewise) {
            piecewise_domain(value, real_value);
            return;
        }
        const auto binding = value.binding_scope();
        const auto kind = value.function();
        bool scalar_arithmetic = !value.quantity();
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            const auto child = take(value.child(i));
            scalar_arithmetic &= !child.quantity();
            if (!binding || i != binding->body_child)
                self(self, child, real_value && kind != Function::Arg);
        }
        if (real_value && kind == Function::Acosh)
            require(arithmetic(Kind::Subtract, take(value.child(0)), one_), Property::Nonnegative);
        if (real_value && (kind == Function::Asin || kind == Function::Acos)) {
            const auto argument = take(value.child(0));
            require(arithmetic(Kind::Subtract, one_, argument), Property::Nonnegative);
            require(arithmetic(Kind::Add, one_, argument), Property::Nonnegative);
        }
        if (real_value && kind == Function::Sqrt)
            require(normal(take(value.child(0))), Property::Nonnegative);
        if (kind == Function::Tan || kind == Function::Sec)
            require(function(Function::Cos, take(value.child(0))), Property::Nonzero);
        if (kind == Function::Cot || kind == Function::Csc)
            require(function(Function::Sin, take(value.child(0))), Property::Nonzero);
        if (value.kind() == Kind::Divide) require_nonzero(take(value.child(1)));
        if (value.kind() == Kind::Power) {
            const auto exponent = take(value.child(1));
            if (const auto number = exponent.number_properties(); number && (number->signbit || number->zero))
                require_nonzero(take(value.child(0)));
            if (real_value) {
                const auto number = exponent.number_properties();
                if (number && !number->integer) require(take(value.child(0)), Property::Nonnegative);
            }
        }
        if (!binding && scalar_arithmetic) {
            if (kind == Function::Ei || kind == Function::E1 || kind == Function::Ci) {
                const auto argument = take(value.child(0));
                if (real_value && kind != Function::Ei) require(argument, Property::Positive);
                else require_nonzero(argument);
                return;
            }
            if (real_value && kind == Function::Li) {
                const auto argument = take(value.child(0));
                require(argument, Property::Positive);
                require_nonzero(function(Function::Ln, argument));
                return;
            }
            if (real_value && (kind == Function::EllipticK || kind == Function::EllipticE)) {
                require(arithmetic(Kind::Subtract, one_, take(value.child(0))),
                    kind == Function::EllipticE ? Property::Nonnegative : Property::Positive);
                return;
            }
            if (real_value && (kind == Function::LambertW || kind == Function::LambertWMinusOne)) {
                const auto argument = take(value.child(0));
                if (kind == Function::LambertWMinusOne) {
                    require(negative(argument), Property::Positive);
                    if (argument.kind() == Kind::Complex) require(value, Property::Real);
                }
                require(arithmetic(Kind::Add, argument, function(Function::Exp, negative(one_))),
                    Property::Nonnegative);
                return;
            }
            if (kind == Function::Zeta) {
                require_nonzero(arithmetic(Kind::Subtract, take(value.child(0)), one_));
                return;
            }
            if (kind == Function::Ln) {
                const auto argument = take(value.child(0));
                if (real_value && argument.function() != Function::Abs)
                    require(argument, Property::Positive);
                else
                    require_nonzero(argument);
                return;
            }
            if (kind == Function::Abs) return;
            if (kind == Function::Atan2 || (kind == Function::Arg &&
                take(value.child(0)).kind() == Kind::Complex)) {
                const auto components = kind == Function::Atan2 ? value : take(value.child(0));
                const auto x = take(components.child(kind == Function::Atan2 ? 1 : 0));
                const auto y = take(components.child(kind == Function::Atan2 ? 0 : 1));
                require(x, Property::Real);
                require(y, Property::Real);
                require_nonzero(arithmetic(Kind::Add,
                    arithmetic(Kind::Multiply, x, x), arithmetic(Kind::Multiply, y, y)));
                return;
            }
            if (kind == Function::Arg) {
                require_nonzero(take(value.child(0)));
                return;
            }
            // Finite scalar operands and the checked divisors establish these domains.
            switch (value.kind()) {
            case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
            case Kind::NaryAdd: case Kind::NaryMultiply: case Kind::Negate:
                return;
            case Kind::Power:
                if (const auto *exponent = detail::number(take(value.child(1)));
                    exponent && (real_value || exponent->is_integer())) return;
                break;
            default: break;
            }
            if (real_value && kind) {
                switch (*kind) {
                case Function::Sqrt: case Function::Acosh: case Function::Asin: case Function::Acos:
                case Function::Atan: case Function::Asinh: case Function::Sin: case Function::Cos:
                case Function::Tan: case Function::Cot: case Function::Sec: case Function::Csc:
                case Function::Sinh: case Function::Cosh: case Function::Tanh:
                case Function::Exp: case Function::Expm1: case Function::Erf: case Function::Erfc:
                case Function::Si:
                    return;
                default: break;
                }
            }
        }
        require(value, Property::Defined);
        require(value, real_value ? Property::Real : Property::Finite);
    };
    visit(visit, value, real);
}

void ConditionalWork::variable(const Expression &value) {
    take(detail::measure(value, execution_));
    if (value.kind() != Kind::Symbol)
        throw Failure{ErrorCode::InvalidArgument, "real calculus variable must be a symbol"};
    require(value, Property::Real);
}

void ConditionalWork::measure_output(const Expression &value) {
    step();
    const auto size = detail::ExpressionAccess::get(value)->occurrences;
    if (size > execution_.limits().max_output_nodes - output_nodes_)
        throw Failure{ErrorCode::ResourceLimit, "real primitive output budget exhausted"};
    output_nodes_ += size;
}
void ConditionalWork::measure_output(const semantics::Condition &condition) {
    take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
}
void ConditionalWork::measure_conditions() {
    for (const auto &condition : conditions_) measure_output(condition);
}

bool ConditionalWork::depends(const Expression &value, const Expression &variable) {
    return take(detail::occurs_free(value, variable, execution_));
}
Expression ConditionalWork::result(semantics::Result value) {
    for (const auto &condition : value.conditions()) append(condition);
    return value.expression();
}
Expression ConditionalWork::normal(Expression value) {
    if (const auto *number = detail::number(value); number && number->is_finite() && !value.quantity()) {
        step();
        return value;
    }
    const auto coefficients = [&](const auto &self, const Expression &source) -> Expression {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (source.precision() || source.binding_scope() || source.function() || !source.child_count()) return source;
        std::vector<Expression> children;
        for (std::size_t i = 0; i < source.child_count(); ++i) {
            const auto original = take(source.child(i));
            auto child = self(self, original);
            if (children.empty() && detail::ExpressionAccess::get(original) != detail::ExpressionAccess::get(child)) {
                take(execution_.terms(source.child_count()));
                children.reserve(source.child_count());
                for (std::size_t j = 0; j < i; ++j) children.push_back(take(source.child(j)));
                children.push_back(std::move(child));
            } else if (!children.empty()) {
                children.push_back(std::move(child));
            }
        }
        const auto mapped = children.empty() ? source :
            take(detail::rebuild_structure(source, detail::Children(std::move(children)), execution_));
        if (mapped.kind() != Kind::Multiply) return mapped;
        auto coefficient = one_;
        std::size_t count = 0;
        const auto collect = [&](const auto &visit, const Expression &factor) -> void {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            if (const auto *number = detail::number(factor); number && number->is_finite()) {
                coefficient = count++ ? take(multiply(coefficient, factor, context())) : factor;
            } else if (factor.kind() == Kind::Negate) {
                coefficient = take(negate(coefficient, context()));
                ++count;
                visit(visit, take(factor.child(0)));
            } else if (factor.kind() == Kind::Multiply) {
                visit(visit, take(factor.child(0)));
                visit(visit, take(factor.child(1)));
            }
        };
        collect(collect, mapped);
        if (count < 2) return mapped;
        const auto strip = [&](const auto &visit, const Expression &factor) -> std::optional<Expression> {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            if (const auto *number = detail::number(factor); number && number->is_finite()) return std::nullopt;
            if (factor.kind() == Kind::Negate) return visit(visit, take(factor.child(0)));
            if (factor.kind() != Kind::Multiply) return factor;
            const auto original_left = take(factor.child(0)), original_right = take(factor.child(1));
            const auto left = visit(visit, original_left), right = visit(visit, original_right);
            if (!left) return right;
            if (!right) return left;
            if (detail::ExpressionAccess::get(*left) == detail::ExpressionAccess::get(original_left) &&
                detail::ExpressionAccess::get(*right) == detail::ExpressionAccess::get(original_right)) return factor;
            return take(detail::binary(Kind::Multiply, *left, *right, execution_));
        };
        const auto rest = strip(strip, mapped);
        if (!rest) return coefficient;
        if (take(numeric_equal(coefficient, one_, context()))) return *rest;
        return take(detail::binary(Kind::Multiply, coefficient, *rest, execution_));
    };
    value = coefficients(coefficients, value);
    if (const auto *number = detail::number(value); number && number->is_finite() && !value.quantity())
        return value;
    const auto simplify = [&](const Expression &source) {
        detail::AssumptionScope scope(context(), conditions_);
        return take(semantics::formal_simplify(source, context()));
    };
    auto simplified = result(simplify(value));
    if (detail::ExpressionAccess::get(simplified) == detail::ExpressionAccess::get(value)) return simplified;
    // Principal-root rewrites can introduce another numeric factor.
    const auto folded = coefficients(coefficients, simplified);
    if (detail::ExpressionAccess::get(folded) == detail::ExpressionAccess::get(simplified)) return simplified;
    return result(simplify(folded));
}
Expression ConditionalWork::expanded(Expression value) {
    auto expanded = [&] {
        detail::AssumptionScope scope(context(), conditions_);
        semantics::detail::ScopedFacts facts(context());
        return take(algebra::expand(value, context()));
    }();
    return normal(result(std::move(expanded)));
}
Expression ConditionalWork::primitive_normal(Expression value, bool zero_test) {
    if (detail::number(value)) return normal(std::move(value));
    std::vector<Rule> numeric;
    const auto needed = [&](const Expression &variable) {
        if (depends(value, variable)) return true;
        for (const auto &definition : numeric)
            if (depends(definition.right(), variable)) return true;
        return false;
    };
    const auto inspect = [&](const auto &self, const semantics::Condition &fact) -> void {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (fact.scope || fact.subject.precision()) return;
        if (fact.property == Property::Truth) {
            if (fact.subject.kind() == Kind::LogicalNot) {
                auto child = fact;
                child.subject = take(fact.subject.child(0));
                child.truth = !child.truth;
                self(self, child);
                return;
            }
            if ((fact.truth && fact.subject.kind() == Kind::LogicalAnd) ||
                (!fact.truth && fact.subject.kind() == Kind::LogicalOr)) {
                for (std::size_t i = 0; i < fact.subject.child_count(); ++i) {
                    auto child = fact;
                    child.subject = take(fact.subject.child(i));
                    self(self, child);
                }
                return;
            }
        }
        const bool zero_definition = (fact.property == Property::Nonzero && !fact.truth) ||
            (fact.property == Property::Zero && fact.truth);
        const bool equality = fact.property == Property::Truth && fact.subject.kind() == Kind::Relation &&
            ((fact.truth && fact.subject.relation_op() == RelationOp::Equal) ||
             (!fact.truth && fact.subject.relation_op() == RelationOp::NotEqual));
        if (!zero_definition && !equality) return;
        const bool difference = equality || fact.subject.kind() == Kind::Subtract;
        const auto left = difference ? take(fact.subject.child(0)) : fact.subject;
        const auto right = difference ? take(fact.subject.child(1)) : zero_;
        auto symbol = left, replacement = right;
        if (detail::number(left) && right.kind() == Kind::Symbol) std::swap(symbol, replacement);
        if ((zero_test && !numeric.empty()) || symbol.kind() != Kind::Symbol || !detail::number(replacement)) {
            auto equation = take(detail::make_compound(Kind::Subtract, {left, right}, 0, 0, 0, execution_));
            if (!(equation.shape() == Shape{})) return;
            if (zero_test) {
                for (const auto &definition : numeric)
                    equation = take(lmcas::substitute(std::move(equation), definition, context()));
                equation = normal(std::move(equation));
            }
            const auto variables = take(free_variables(equation, context()));
            if (variables.empty() || (!zero_test && variables.size() != 1)) return;
            std::size_t index = 0;
            while (index < variables.size() &&
                   (variables[index].kind() != Kind::Symbol || !needed(variables[index]))) ++index;
            if (index == variables.size()) return;
            const auto &variable = variables[index];
            const auto coefficients = take(algebra::coefficients(equation, variable,
                algebra::CoefficientDomain::Symbolic, context()));
            if (!coefficients || !coefficients->conditions.empty() || coefficients->coefficients.size() != 2) return;
            const auto &constant = coefficients->coefficients[0], &slope = coefficients->coefficients[1];
            const auto *a = detail::number(constant), *b = detail::number(slope);
            if (!b || slope.precision() || !b->is_finite() || b->is_zero() ||
                (a && !a->is_finite()) || (!zero_test && (!a || constant.precision())) ||
                (!a && constant.precision())) return;
            symbol = variable;
            replacement = arithmetic(Kind::Divide, negative(constant), slope);
        }
        const auto *number = detail::number(replacement);
        if ((number && !number->is_finite()) ||
            (!number && (!zero_test || !(replacement.shape() == Shape{}) || replacement.precision())) ||
            !needed(symbol)) return;
        for (const auto &old : numeric)
            if (take(detail::structural_equal(old.left(), symbol, execution_))) return;
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(fact, context()));
        if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return;
        take(execution_.terms(numeric.size() + 1));
        numeric.push_back(take(rule(symbol, replacement, context())));
    };
    const auto inspect_all = [&](const std::vector<semantics::Condition> &facts) {
        for (const auto &fact : facts) inspect(inspect, fact);
    };
    for (auto frame = detail::AssumptionScope::current(context()); frame; frame = frame->parent())
        if (frame->conditions()) inspect_all(*frame->conditions());
    if (const auto *facts = context().assumptions())
        inspect_all(semantics::detail::SemanticAccess::roots(*facts));
    const bool deferred = !numeric.empty();
    if (zero_test)
        for (const auto &definition : numeric)
            value = take(lmcas::substitute(std::move(value), definition, context()));
    if (!deferred) value = normal(std::move(value));
    if (detail::number(value)) return value;
    if (zero_test) {
        detail::AssumptionScope scope(context(), conditions_);
        ConditionalWork trial(context());
        const auto fraction = take(semantics::detail::rational_form(value, context()));
        if (fraction) {
            for (const auto &condition : fraction->conditions) trial.append(condition);
            const auto reduced = trial.primitive_radicals(fraction->numerator, true);
            if (const auto *number = detail::number(reduced); number && number->is_zero()) {
                for (const auto &condition : trial.conditions()) append(condition);
                return reduced;
            }
        }
    }
    const auto nonnegative = [&](const Expression &argument) {
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(argument, Property::Nonnegative, context()));
        if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return true;
        const auto offset = [&](const std::vector<semantics::Condition> &facts) {
            for (const auto &fact : facts) {
                step();
                if (fact.scope || !fact.truth || fact.subject.precision() ||
                    (fact.property != Property::Positive && fact.property != Property::Nonnegative)) continue;
                const auto premise = take(semantics::query(fact, context()));
                if (premise.verdict() != Verdict::Proven || !premise.conditions().empty()) continue;
                const auto difference = take(subtract(argument, fact.subject, context()));
                const auto reduced = take(semantics::detail::polynomial_normal_form(difference, context()));
                const auto *number = detail::number(reduced.expression());
                if (!number || !number->is_finite() || number->is_negative()) continue;
                bool entailed = true;
                for (const auto &condition : reduced.conditions()) {
                    const auto known = take(semantics::query(condition, context()));
                    if (known.verdict() != Verdict::Proven || !known.conditions().empty()) {
                        entailed = false;
                        break;
                    }
                }
                if (entailed) return true;
            }
            return false;
        };
        for (auto frame = detail::AssumptionScope::current(context()); frame; frame = frame->parent())
            if (frame->conditions() && offset(*frame->conditions())) return true;
        const auto *facts = context().assumptions();
        return facts && offset(semantics::detail::SemanticAccess::roots(*facts));
    };
    const auto elementary = [&](const auto &self, const Expression &source) -> Expression {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (source.precision() || source.binding_scope()) return source;
        if (source.kind() == Kind::Symbol) {
            for (const auto &replacement : numeric)
                if (take(detail::structural_equal(source, replacement.left(), execution_)))
                    return detail::number(replacement.right()) ? replacement.right() : self(self, replacement.right());
            return source;
        }
        std::vector<Expression> children;
        for (std::size_t i = 0; i < source.child_count(); ++i) {
            const auto original = take(source.child(i));
            auto child = self(self, original);
            if (children.empty() && !take(detail::structural_equal(original, child, execution_))) {
                take(execution_.terms(source.child_count()));
                children.reserve(source.child_count());
                for (std::size_t j = 0; j < i; ++j) children.push_back(take(source.child(j)));
                children.push_back(std::move(child));
            } else if (!children.empty()) {
                children.push_back(std::move(child));
            }
        }
        const auto mapped = children.empty() ? source :
            take(detail::rebuild_structure(source, detail::Children(std::move(children)), execution_));
        if (mapped.kind() == Kind::Multiply) {
            std::vector<Expression> roots;
            const auto collect = [&](const auto &visit, const Expression &factor) -> void {
                detail::Recursion recursion(execution_);
                if (!recursion) throw recursion.error();
                step();
                if (factor.function() == Function::Sqrt) {
                    take(execution_.terms(roots.size() + 1));
                    roots.push_back(take(factor.child(0)));
                } else if (factor.kind() == Kind::Multiply) {
                    visit(visit, take(factor.child(0)));
                    visit(visit, take(factor.child(1)));
                }
            };
            collect(collect, mapped);
            if (roots.size() > 1) {
                bool real = true;
                for (const auto &root : roots)
                    if (!nonnegative(root)) { real = false; break; }
                if (real) {
                    const auto strip = [&](const auto &visit, const Expression &factor) -> std::optional<Expression> {
                        detail::Recursion recursion(execution_);
                        if (!recursion) throw recursion.error();
                        step();
                        if (factor.function() == Function::Sqrt) return std::nullopt;
                        if (factor.kind() != Kind::Multiply) return factor;
                        const auto left = visit(visit, take(factor.child(0)));
                        const auto right = visit(visit, take(factor.child(1)));
                        if (!left) return right;
                        if (!right) return left;
                        return take(detail::binary(Kind::Multiply, *left, *right, execution_));
                    };
                    auto coefficient = strip(strip, mapped);
                    // Canonical radicands preserve r^2=q before mixed-root merging.
                    for (std::size_t i = 0; i < roots.size();) {
                        step();
                        auto j = i + 1;
                        while (j < roots.size() &&
                                !take(detail::structural_equal(roots[i], roots[j], execution_))) ++j;
                        if (j == roots.size()) {
                            ++i;
                            continue;
                        }
                        coefficient = coefficient ?
                            take(detail::binary(Kind::Multiply, *coefficient, roots[i], execution_)) : roots[i];
                        if (j + 1 != roots.size()) roots[j] = std::move(roots.back());
                        roots.pop_back();
                        if (i + 1 != roots.size()) roots[i] = std::move(roots.back());
                        roots.pop_back();
                    }
                    if (roots.empty()) return *coefficient;
                    auto product = roots.front();
                    for (std::size_t i = 1; i < roots.size(); ++i)
                        product = take(detail::binary(Kind::Multiply, product, roots[i], execution_));
                    const auto root = take(apply(Function::Sqrt,
                        roots.size() == 1 ? product : expanded(product), context()));
                    return coefficient ? take(detail::binary(Kind::Multiply, *coefficient, root, execution_)) : root;
                }
            }
        }
        const auto kind = mapped.function();
        if (!kind || !mapped.child_count()) return mapped;
        const auto argument = take(mapped.child(0));
        const auto call = [&](Function function) { return take(apply(function, argument, context())); };
        const auto binary = [&](Kind operation, const Expression &left, const Expression &right) {
            return take(detail::binary(operation, left, right, execution_));
        };
        switch (*kind) {
        case Function::Sqrt: {
            auto radicand = detail::number(argument) && !argument.quantity() ? argument : expanded(argument);
            if (zero_test && (!detail::number(radicand) || radicand.quantity())) {
                detail::AssumptionScope scope(context(), conditions_);
                radicand = normal(result(take(algebra::cancel(radicand, context()))));
                radicand = normal(result(take(algebra::factor(radicand, context()))));
            }
            const auto quotient = [&](const auto &visit, const Expression &part) -> bool {
                detail::Recursion recursion(execution_);
                if (!recursion) throw recursion.error();
                step();
                if (part.kind() == Kind::Divide) return true;
                if (part.kind() == Kind::Power) {
                    const auto exponent = take(part.child(1)).number_properties();
                    if (exponent && exponent->integer && exponent->signbit) return true;
                }
                if (part.function() || part.binding_scope() || part.precision()) return false;
                for (std::size_t i = 0; i < part.child_count(); ++i)
                    if (visit(visit, take(part.child(i)))) return true;
                return false;
            };
            std::optional<semantics::detail::RationalExpression> fraction;
            if (quotient(quotient, radicand)) {
                detail::AssumptionScope scope(context(), conditions_);
                fraction = take(semantics::detail::rational_form(radicand, context()));
            }
            if (fraction && fraction->denominator) {
                auto denominator = normal(*fraction->denominator);
                auto numerator = expanded(fraction->numerator);
                const auto sign = [&](Property property) {
                    detail::AssumptionScope scope(context(), conditions_);
                    const auto proof = take(semantics::query(denominator, property, context()));
                    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
                };
                auto positive = sign(Property::Positive);
                if (!positive && sign(Property::Negative)) {
                    denominator = negative(denominator);
                    numerator = negative(numerator);
                    positive = true;
                }
                if (positive && nonnegative(numerator)) {
                    for (const auto &condition : fraction->conditions) append(condition);
                    return binary(Kind::Divide, normal(take(apply(Function::Sqrt, numerator, context()))),
                        normal(take(apply(Function::Sqrt, denominator, context()))));
                }
            }
            return take(detail::structural_equal(argument, radicand, execution_)) ? mapped :
                take(apply(Function::Sqrt, radicand, context()));
        }
        case Function::Expm1:
            return binary(Kind::Subtract, call(Function::Exp), one_);
        case Function::Log1p:
            return take(apply(Function::Ln, binary(Kind::Add, one_, argument), context()));
        case Function::Log10:
            return binary(Kind::Divide, call(Function::Ln),
                take(apply(Function::Ln, take(integer(10, context())), context())));
        case Function::Log:
            return binary(Kind::Divide, call(Function::Ln),
                take(apply(Function::Ln, take(mapped.child(1)), context())));
        case Function::Tan:
            return binary(Kind::Divide, call(Function::Sin), call(Function::Cos));
        case Function::Cot:
            return binary(Kind::Divide, call(Function::Cos), call(Function::Sin));
        case Function::Sec:
            return binary(Kind::Divide, one_, call(Function::Cos));
        case Function::Csc:
            return binary(Kind::Divide, one_, call(Function::Sin));
        case Function::Sinh: case Function::Cosh: case Function::Tanh: {
            const auto positive = call(Function::Exp);
            const auto negative = take(apply(Function::Exp, take(negate(argument, context())), context()));
            if (*kind == Function::Tanh)
                return binary(Kind::Divide, binary(Kind::Subtract, positive, negative),
                    binary(Kind::Add, positive, negative));
            return binary(Kind::Divide,
                binary(*kind == Function::Sinh ? Kind::Subtract : Kind::Add, positive, negative),
                take(integer(2, context())));
        }
        default: return mapped;
        }
    };
    const auto mapped = elementary(elementary, value);
    if (deferred || detail::ExpressionAccess::get(mapped) != detail::ExpressionAccess::get(value)) value = normal(mapped);
    if (detail::number(value)) return value;
    if (zero_test) {
        // A common numerator is an equivalent zero test only on the retained
        // domain of its existing divisors; no search denominator is introduced.
        const auto fraction = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::detail::rational_form(value, context()));
        }();
        if (fraction && fraction->denominator) {
            for (const auto &condition : fraction->conditions) append(condition);
            value = fraction->numerator;
        }
    } else {
        auto reduced = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(algebra::cancel(value, context()));
        }();
        value = result(std::move(reduced));
    }
    if (zero_test) {
        // Reduce algebraic root powers before distributing the common numerator.
        value = primitive_radicals(std::move(value), true);
        if (detail::number(value)) return value;
    }
    auto identities = [&] {
        detail::AssumptionScope scope(context(), conditions_);
        return take(semantics::detail::polynomial_normal_form(value, context()));
    }();
    if (zero_test || detail::number(identities.expression()))
        value = result(std::move(identities));
    value = detail::number(value) ? value : primitive_radicals(std::move(value), zero_test);
    if (zero_test && !detail::number(value)) {
        // Root relations can introduce scalar divisors into the common numerator.
        const auto fraction = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::detail::rational_form(value, context()));
        }();
        if (fraction && fraction->denominator) {
            for (const auto &condition : fraction->conditions) append(condition);
            const auto normalized = [&] {
                detail::AssumptionScope scope(context(), conditions_);
                return take(semantics::detail::polynomial_normal_form(fraction->numerator, context()));
            }();
            value = result(normalized);
        }
    }
    return value;
}
Expression ConditionalWork::primitive_radicals(Expression value, bool zero_test) {
    std::vector<Expression> roots;
    const auto collect = [&](const auto &self, const Expression &source) -> void {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (source.precision() || source.binding_scope()) return;
        const bool root = source.function() == Function::Sqrt || source.function() == Function::Abs;
        if (source.function() && !root) return;
        for (std::size_t i = 0; i < source.child_count(); ++i) self(self, take(source.child(i)));
        if (!root) return;
        if (source.function() == Function::Abs) {
            detail::AssumptionScope scope(context(), conditions_);
            const auto proof = take(semantics::query(take(source.child(0)), Property::Real, context()));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return;
        }
        for (const auto &old : roots)
            if (take(detail::structural_equal(old, source, execution_))) return;
        take(execution_.terms(roots.size() + 1));
        roots.push_back(source);
    };
    collect(collect, value);
    const auto polynomial = [&](Expression value) {
        if (!zero_test) return value;
        try {
            detail::AssumptionScope scope(context(), conditions_);
            std::vector<Expression> expressions{value};
            for (const auto &root : roots) {
                const auto argument = take(root.child(0));
                const auto square = root.function() == Function::Abs ?
                    take(detail::binary(Kind::Power, argument, take(integer(2, context())), execution_)) : argument;
                const auto power = take(detail::make_compound(Kind::Power,
                    {root, take(integer(2, context()))}, 0, 0, 0, execution_));
                take(execution_.terms(expressions.size() + 1));
                expressions.push_back(take(detail::make_compound(Kind::Subtract,
                    {power, square}, 0, 0, 0, execution_)));
            }
            const auto ring = take(algebra::algebraize(expressions, {},
                algebra::AlgebraizationPolicy::PolynomialAtoms, context()));
            if (ring) {
                std::vector<Expression> variables;
                take(execution_.terms(ring->variables.size()));
                variables.reserve(ring->variables.size());
                // Outer root symbols precede the generators in their radicands.
                for (auto root = roots.rbegin(); root != roots.rend(); ++root)
                    for (const auto &replacement : ring->restoration)
                        if (take(detail::structural_equal(replacement.right(), *root, execution_))) {
                            variables.push_back(replacement.left());
                            break;
                        }
                for (const auto &variable : ring->variables) {
                    bool found = false;
                    for (const auto &old : variables)
                        if (take(detail::structural_equal(old, variable, execution_))) { found = true; break; }
                    if (!found) variables.push_back(variable);
                }
                algebra::sparse_detail::SparseWork sparse(variables, algebra::MonomialOrder::Lex, context());
                std::vector<algebra::sparse_detail::Polynomial> relations;
                for (std::size_t i = 1; i < ring->expressions.size(); ++i) {
                    take(execution_.terms(relations.size() + 1));
                    relations.push_back(sparse.input(ring->expressions[i]));
                }
                const auto collected = sparse.remainder(sparse.input(ring->expressions.front()), relations);
                // Collect each product before multiplying the next subtree.
                // Expanded expression trees repeat terms that already cancel.
                const auto restored = take(lmcas::substitute(
                    sparse.expression(collected), ring->restoration, context()));
                for (const auto &condition : ring->conditions) append(condition);
                value = restored;
                if (detail::number(value)) return value;
            }
        } catch (const algebra::sparse_detail::Unsupported &) {}
        return value;
    };
    value = polynomial(std::move(value));
    if (detail::number(value)) return value;
    bool changed = false;
    for (const auto &root : roots) {
        try {
            detail::AssumptionScope scope(context(), conditions_);
            ConditionalWork trial(context());
            using Linear = std::pair<Expression, Expression>;
            const auto zero = [](const Expression &coefficient) {
                const auto *number = detail::number(coefficient);
                return number && number->is_zero();
            };
            const auto coefficient = [&](Kind kind, const Expression &left, const Expression &right) {
                if (!zero_test) return trial.arithmetic(kind, left, right);
                step();
                const auto *a = detail::number(left), *b = detail::number(right);
                if (a && b) return take(detail::binary(kind, left, right, execution_));
                // The zero-test domain is retained above; coefficients keep the selected radical basis.
                if (kind == Kind::Add) {
                    if (zero(left)) return right;
                    if (zero(right)) return left;
                } else if (kind == Kind::Subtract) {
                    if (zero(right)) return left;
                    if (take(detail::structural_equal(left, right, execution_))) return zero_;
                } else if (kind == Kind::Multiply) {
                    if (zero(left) || zero(right)) return zero_;
                    if (a && take(numeric_equal(left, one_, context()))) return right;
                    if (b && take(numeric_equal(right, one_, context()))) return left;
                } else if (kind == Kind::Divide) {
                    if (zero(right)) return trial.arithmetic(kind, left, right);
                    if (zero(left)) return zero_;
                    if (b && take(numeric_equal(right, one_, context()))) return left;
                    if (take(detail::structural_equal(left, right, execution_))) return one_;
                }
                return take(detail::make_compound(kind, {left, right}, 0, 0, 0, execution_));
            };
            const auto argument = take(root.child(0));
            const auto square = root.function() == Function::Abs ?
                coefficient(Kind::Power, argument, take(integer(2, context()))) : argument;
            bool reduced = false;
            const auto product = [&](const Linear &left, const Linear &right) -> Linear {
                if (zero(left.second))
                    return {coefficient(Kind::Multiply, left.first, right.first),
                        coefficient(Kind::Multiply, left.first, right.second)};
                if (zero(right.second))
                    return {coefficient(Kind::Multiply, left.first, right.first),
                        coefficient(Kind::Multiply, left.second, right.first)};
                reduced = true;
                return {
                    coefficient(Kind::Add,
                        coefficient(Kind::Multiply, left.first, right.first),
                        coefficient(Kind::Multiply, square,
                            coefficient(Kind::Multiply, left.second, right.second))),
                    coefficient(Kind::Add,
                        coefficient(Kind::Multiply, left.first, right.second),
                        coefficient(Kind::Multiply, left.second, right.first))};
            };
            const auto fold = [&](const auto &self, const Expression &source) -> Linear {
                detail::Recursion recursion(execution_);
                if (!recursion) throw recursion.error();
                step();
                if (take(detail::structural_equal(source, root, execution_))) return {zero_, one_};
                if (source.precision() || source.binding_scope() || !source.child_count())
                    return {source, zero_};
                if (zero_test && root.function() == Function::Sqrt && source.function() == Function::Sqrt) {
                    const auto radicand = take(source.child(0));
                    const auto finite_nonnegative = [&](const Expression &part) {
                        if (const auto properties = part.number_properties())
                            return properties->finite && (!properties->signbit || properties->zero);
                        for (const auto property : {Property::Finite, Property::Nonnegative}) {
                            const auto proof = take(semantics::query(part, property, context()));
                            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return false;
                        }
                        return true;
                    };
                    const auto equal_arguments = take(algebra::cancel(
                        coefficient(Kind::Subtract, radicand, argument), context()));
                    const auto *equal = detail::number(equal_arguments.expression());
                    if (equal && equal->is_zero()) {
                        const auto finite = take(semantics::query(argument, Property::Finite, context()));
                        if (finite.verdict() == Verdict::Proven && finite.conditions().empty()) {
                            for (const auto &condition : equal_arguments.conditions()) trial.append(condition);
                            reduced = true;
                            return {zero_, one_};
                        }
                    }
                    for (const auto &scale : roots) {
                        step();
                        if (scale.function() != Function::Sqrt ||
                            take(detail::structural_equal(scale, root, execution_)) ||
                            take(detail::structural_equal(scale, source, execution_))) continue;
                        const auto square_scale = take(scale.child(0));
                        const auto difference = coefficient(Kind::Subtract, radicand,
                            coefficient(Kind::Multiply, argument, square_scale));
                        const auto identity = take(semantics::detail::polynomial_normal_form(difference, context()));
                        const auto *number = detail::number(identity.expression());
                        if (!number || !number->is_zero() || !finite_nonnegative(square_scale)) continue;
                        // Nonnegative real scales preserve the selected principal-root basis.
                        for (const auto &condition : identity.conditions()) trial.append(condition);
                        reduced = true;
                        return {zero_, scale};
                    }
                }
                if (source.function()) return {source, zero_};
                if (source.kind() == Kind::Power) {
                    auto remaining = take(source.child(1));
                    const auto properties = remaining.number_properties();
                    if (!properties || !properties->finite || !properties->integer ||
                        (properties->signbit && !properties->zero)) return {source, zero_};
                    auto left = self(self, take(source.child(0)));
                    if (zero(left.second)) return {source, zero_};
                    if (properties->zero) {
                        trial.require(take(source.child(0)), Property::Nonzero);
                        return {one_, zero_};
                    }
                    const auto two = take(integer(2, context()));
                    std::optional<Linear> accumulated;
                    while (!remaining.number_properties()->zero) {
                        step();
                        auto division = take(numbers::divmod(remaining, two, context()));
                        if (!division.remainder.number_properties()->zero)
                            accumulated = accumulated ? product(*accumulated, left) : left;
                        remaining = std::move(division.quotient);
                        if (!remaining.number_properties()->zero) left = product(left, left);
                    }
                    return std::move(*accumulated);
                }
                if (source.kind() != Kind::Add && source.kind() != Kind::Subtract &&
                    source.kind() != Kind::Multiply && source.kind() != Kind::Divide &&
                    source.kind() != Kind::NaryAdd && source.kind() != Kind::NaryMultiply && source.kind() != Kind::Negate)
                    return {source, zero_};
                auto left = self(self, take(source.child(0)));
                if (source.kind() == Kind::Negate)
                    return zero(left.second) ? Linear{source, zero_} :
                        Linear{coefficient(Kind::Subtract, zero_, left.first),
                            coefficient(Kind::Subtract, zero_, left.second)};
                for (std::size_t i = 1; i < source.child_count(); ++i) {
                    auto right = self(self, take(source.child(i)));
                    if (source.child_count() == 2 && zero(left.second) && zero(right.second))
                        return {source, zero_};
                    if (source.kind() == Kind::Multiply || source.kind() == Kind::NaryMultiply) {
                        left = product(left, right);
                    } else if (source.kind() == Kind::Divide) {
                        if (!zero(right.second)) throw Unsupported{};
                        left = {coefficient(Kind::Divide, left.first, right.first),
                            coefficient(Kind::Divide, left.second, right.first)};
                    } else {
                        const auto operation = source.kind() == Kind::Subtract ? Kind::Subtract : Kind::Add;
                        left = {coefficient(operation, left.first, right.first),
                            coefficient(operation, left.second, right.second)};
                    }
                }
                return left;
            };
            // Products are reduced by r^2 = square, keeping degree at most one.
            auto coefficients = fold(fold, value);
            if (!reduced) continue;
            value = coefficient(Kind::Add, coefficients.first,
                coefficient(Kind::Multiply, coefficients.second, root));
            for (const auto &condition : trial.conditions()) append(condition);
            changed = true;
            if (detail::number(value)) break;
        } catch (const Unsupported &) {}
    }
    if (!changed) return value;
    if (detail::number(value)) return value;
    if (zero_test) {
        value = polynomial(std::move(value));
        if (detail::number(value)) return value;
        const auto fraction = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::detail::rational_form(value, context()));
        }();
        if (fraction && fraction->denominator) {
            for (const auto &condition : fraction->conditions) append(condition);
            value = fraction->numerator;
        }
    }
    const auto reduced = [&] {
        detail::AssumptionScope scope(context(), conditions_);
        return take(semantics::detail::polynomial_normal_form(value, context()));
    }();
    return normal(result(reduced));
}
bool ConditionalWork::primitive_identity(const Expression &left, const Expression &right) {
    const auto difference = primitive_normal(take(subtract(left, right, context())), true);
    if (const auto *number = detail::number(difference)) return number->is_zero();
    detail::AssumptionScope scope(context(), conditions_);
    if (primitive_detail::primitive_trig_identity(difference, zero_, *this)) return true;
    const auto proof = take(semantics::query(difference, Property::Zero, context()));
    if (proof.verdict() != Verdict::Undetermined)
        return proof.verdict() == Verdict::Proven && proof.conditions().empty();
    semantics::detail::ScopedFacts facts(context());
    const auto *premises = facts.facts();
    if (!premises || std::none_of(premises->begin(), premises->end(), [&](const auto &fact) {
            step();
            return !fact.scope && !detail::number(fact.subject) &&
                ((fact.property == Property::Zero && fact.truth) ||
                 (fact.property == Property::Nonzero && !fact.truth));
        })) return false;
    const auto factored = take(algebra::factor(difference, context()));
    if (factored.kind() == semantics::ResultKind::Unevaluated) return false;
    for (const auto &condition : factored.conditions()) {
        const auto known = take(semantics::query(condition, context()));
        if (known.verdict() != Verdict::Proven || !known.conditions().empty()) return false;
    }
    const auto zero = take(semantics::query(factored.expression(), Property::Zero, context()));
    return zero.verdict() == Verdict::Proven && zero.conditions().empty();
}

std::optional<Expression> primitive_detail::chain_scale(RealPrimitiveWork &work, const Expression &multiplier,
    const Expression &change, const Expression &variable) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    const auto certified = [&](const Expression &scale) -> std::optional<Expression> {
        if (work.depends(scale, variable)) return std::nullopt;
        RealPrimitiveWork trial(work.context(), &work);
        try {
            trial.input(scale);
            if (!trial.primitive_identity(multiplier,
                    trial.arithmetic(Kind::Multiply, scale, change))) return std::nullopt;
            for (const auto &condition : trial.conditions()) work.append(condition);
            return scale;
        } catch (const Unsupported &) {
            return std::nullopt;
        } catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain) return std::nullopt;
            throw;
        }
    };
    if (take(detail::structural_equal(multiplier, change, work.execution()))) return work.one();
    if (take(detail::structural_equal(multiplier, work.negative(change), work.execution())))
        return work.negative(work.one());
    const auto ratio = [&](const Expression &numerator,
                           const Expression &denominator) -> std::optional<Expression> {
        RealPrimitiveWork search(work.context(), &work);
        try {
            search.require(denominator, Property::Nonzero);
            const auto quotient = take(detail::binary(Kind::Divide, numerator, denominator, search.execution()));
            return search.primitive_normal(quotient);
        } catch (const Unsupported &) {
            return std::nullopt;
        } catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain) return std::nullopt;
            throw;
        }
    };
    const auto constant_factor = [&](const auto &self, RealPrimitiveWork &search,
                                     const Expression &value, bool parameters) -> Expression {
        detail::Recursion recursion(search.execution());
        if (!recursion) throw recursion.error();
        search.step();
        if (value.number_properties() || (parameters && !search.depends(value, variable))) return value;
        if (value.kind() == Kind::Negate)
            return search.negative(self(self, search, take(value.child(0)), parameters));
        if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide) return search.one();
        return search.arithmetic(value.kind(),
            self(self, search, take(value.child(0)), parameters),
            self(self, search, take(value.child(1)), parameters));
    };
    bool rational_syntax = false;
    try {
        algebra::polynomial_detail::PolynomialWork polynomial(
            variable, algebra::CoefficientDomain::Symbolic, work.context());
        polynomial.exact_tree(multiplier, true);
        polynomial.exact_tree(change, true);
        try {
            const std::vector<Expression> variables{variable};
            algebra::sparse_detail::SparseWork sparse(
                variables, algebra::MonomialOrder::Lex, work.context());
            const auto coefficients = sparse.input(multiplier);
            const auto derivative = sparse.input(change);
            if (derivative.empty())
                return coefficients.empty() ? certified(work.one()) : std::nullopt;
            if (coefficients.empty()) return certified(work.zero());
            if (coefficients.size() != derivative.size()) return std::nullopt;
            const auto scale = ratio(coefficients.front().coefficient, derivative.front().coefficient);
            if (!scale) return std::nullopt;
            for (std::size_t i = 0; i < derivative.size(); ++i) {
                work.step();
                if (sparse.compare(coefficients[i].powers, derivative[i].powers) != 0 ||
                    !work.is_zero(work.arithmetic(Kind::Subtract, coefficients[i].coefficient,
                        work.arithmetic(Kind::Multiply, *scale, derivative[i].coefficient))))
                    return std::nullopt;
            }
            return certified(*scale);
        } catch (const algebra::sparse_detail::Unsupported &) {}
        rational_syntax = true;
    } catch (const Unsupported &) {}

    // Numeric factors first leave shared parameters free to vanish.
    for (const bool parameters : {false, true}) {
        RealPrimitiveWork search(work.context(), &work);
        const auto numerator = constant_factor(constant_factor, search, multiplier, parameters);
        const auto denominator = constant_factor(constant_factor, search, change, parameters);
        if (const auto scale = ratio(numerator, denominator))
            if (auto accepted = certified(*scale)) return accepted;
    }
    if (const auto scale = ratio(multiplier, change))
        if (auto accepted = certified(*scale)) return accepted;
    if (!rational_syntax) return std::nullopt;
    try {
        algebra::polynomial_detail::PolynomialWork polynomial(
            variable, algebra::CoefficientDomain::Symbolic, work.context());
        const auto coefficients = polynomial.input(multiplier);
        const auto derivative = polynomial.input(change);
        if (coefficients.size() != derivative.size()) return std::nullopt;
        for (std::size_t i = 0; i < derivative.size(); ++i) {
            work.step();
            if (const auto scale = ratio(coefficients[i], derivative[i]))
                if (auto accepted = certified(*scale)) return accepted;
        }
    } catch (const Unsupported &) {}
    return std::nullopt;
}

bool ConditionalWork::equal(const Expression &left, const Expression &right) {
    auto proof = [&] {
        detail::AssumptionScope scope(context(), conditions_);
        return take(semantics::equivalent(left, right, context()));
    }();
    if (proof.verdict() != Verdict::Proven) {
        if (proof.verdict() != Verdict::Undetermined) return false;
        detail::AssumptionScope scope(context(), conditions_);
        return primitive_detail::primitive_trig_identity(left, right, *this);
    }
    for (const auto &condition : proof.conditions()) append(condition);
    return true;
}
bool ConditionalWork::is_zero(const Expression &value) {
    if (const auto *number = detail::number(value)) return number->is_zero();
    return equal(value, zero_);
}
Expression ConditionalWork::arithmetic(Kind kind, const Expression &left, const Expression &right) {
    return normal(take(detail::binary(kind, left, right, execution_)));
}
Expression ConditionalWork::function(Function function, const Expression &value) {
    return normal(take(apply(function, value, context())));
}
Expression ConditionalWork::negative(const Expression &value) { return normal(take(negate(value, context()))); }
Expression primitive_detail::RealPrimitiveWork::differentiate(const Expression &value, const Expression &variable) {
    if (take(detail::structural_equal(value, variable, execution_))) return one_;
    // Sibling substitutions may share a derivative only before either adds local premises.
    auto scope = detail::AssumptionScope::current(context());
    while (scope && scope->conditions() && scope->conditions()->empty() && active_ && scope != active_->scope)
        scope = scope->parent();
    const bool share = active_ && conditions_.empty() && scope == active_->scope &&
        take(detail::structural_equal(variable, *active_->variable, execution_));
    if (share && active_->derivative && take(detail::structural_equal(value, active_->derivative->first, execution_)))
        return active_->derivative->second;
    auto change = differentiate_value(value, variable);
    if (share && conditions_.empty()) active_->derivative.emplace(value, change);
    return change;
}
Expression ConditionalWork::differentiate(const Expression &value, const Expression &variable) {
    if (take(detail::structural_equal(value, variable, execution_))) return one_;
    return differentiate_value(value, variable);
}
Expression ConditionalWork::differentiate_value(const Expression &value, const Expression &variable) {
    auto derivative = [&] {
        detail::AssumptionScope scope(context(), conditions_);
        semantics::detail::ScopedFacts facts(context());
        auto derivative = take(detail::differentiate_with_conditions(value, variable, context()));
        if (derivative.kind() == semantics::ResultKind::Unevaluated) {
            auto request = take(lmcas::derivative(value, {variable, variable, BindingDomain::Real}, context()));
            derivative = take(detail::differentiate_real_with_conditions(std::move(request), context()));
        }
        return derivative;
    }();
    if (derivative.kind() == semantics::ResultKind::Unevaluated) throw Unsupported{};
    return normal(result(std::move(derivative)));
}
Expression ConditionalWork::substitute(const Expression &value, const Expression &variable,
                                      const Expression &replacement) {
    return normal(take(lmcas::substitute(value, take(rule(variable, replacement, context())), context())));
}
Expression ConditionalWork::logarithm(const Expression &value) {
    require(value, Property::Real);
    require(value, Property::Nonzero);
    return function(Function::Ln, function(Function::Abs, value));
}

} // namespace lmcas::calculus

namespace lmcas::calculus::primitive_detail {
Expression RealPrimitiveWork::polynomial(const std::vector<Expression> &coefficients,
                                         const Expression &variable) {
    auto value = zero_;
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
        step();
        if (is_zero(coefficients[i])) continue;
        const auto exponent = take(numbers::from_unsigned(i + 1, context()));
        value = arithmetic(Kind::Add, value, arithmetic(Kind::Multiply,
            arithmetic(Kind::Divide, coefficients[i], exponent), arithmetic(Kind::Power, variable, exponent)));
    }
    return value;
}

std::optional<Expression> RealPrimitiveWork::elementary_product(
    const Expression &left, const Expression &right, const Expression &variable) {
    if (!left.function() || !right.function()) return std::nullopt;
    const auto a = take(left.child(0)), b = take(right.child(0));
    if (*left.function() == Function::Exp && *right.function() == Function::Exp) {
        const auto slope = differentiate(arithmetic(Kind::Add, a, b), variable);
        if (depends(slope, variable) || is_zero(slope)) return std::nullopt;
        require(slope, Property::Nonzero);
        return arithmetic(Kind::Divide, arithmetic(Kind::Multiply, left, right), slope);
    }
    const bool left_sin = *left.function() == Function::Sin, right_sin = *right.function() == Function::Sin;
    if ((!left_sin && *left.function() != Function::Cos) ||
        (!right_sin && *right.function() != Function::Cos)) return std::nullopt;
    if (!equal(a, b)) {
        const auto identity = take(detail::circular_product(left, right, execution_));
        return identity ? std::optional<Expression>{primitive(*identity, variable)} : std::nullopt;
    }
    const auto slope = differentiate(a, variable);
    if (depends(slope, variable) || is_zero(slope)) return std::nullopt;
    require(slope, Property::Nonzero);
    const auto two = take(integer(2, context()));
    const auto denominator = arithmetic(Kind::Multiply, two, slope);
    const auto sine = function(Function::Sin, a), cosine = function(Function::Cos, a);
    if (left_sin != right_sin)
        return arithmetic(Kind::Divide, arithmetic(Kind::Power, sine, two), denominator);
    const auto oscillating = arithmetic(Kind::Divide, arithmetic(Kind::Multiply, sine, cosine), denominator);
    return arithmetic(left_sin ? Kind::Subtract : Kind::Add,
                      arithmetic(Kind::Divide, variable, two), oscillating);
}

std::optional<Expression> RealPrimitiveWork::polynomial_product(
    const Expression &polynomial, const Expression &function, const Expression &variable) {
    const auto kind = function.function();
    if (kind != Function::Exp && kind != Function::Sin && kind != Function::Cos) return {};
    const auto slope = differentiate(take(function.child(0)), variable);
    if (depends(slope, variable)) {
        if (kind != Function::Exp) return {};
        try {
            algebra::polynomial_detail::PolynomialWork exact(
                variable, algebra::CoefficientDomain::Symbolic, context());
            exact.exact_tree(polynomial, true);
            exact.exact_tree(slope, true);
            const std::vector<Expression> variables{variable};
            algebra::sparse_detail::SparseWork sparse(
                variables, algebra::MonomialOrder::Lex, context());
            auto residual = sparse.input(polynomial);
            const auto change = sparse.input(slope);
            if (change.empty() || sparse.zero(change.front().powers, 0)) return {};
            algebra::sparse_detail::Polynomial factor;
            while (!residual.empty()) {
                step();
                if (sparse.compare(residual.front().powers, change.front().powers) < 0) return {};
                auto powers = sparse.difference(residual.front().powers, change.front().powers);
                auto coefficient = take(divide(
                    residual.front().coefficient, change.front().coefficient, context()));
                for (const auto &term : change) {
                    auto shifted = sparse.shifted(term.powers, powers);
                    sparse.insert(residual, std::move(shifted),
                        take(negate(take(multiply(coefficient, term.coefficient, context())), context())));
                }
                if (!sparse.zero(powers, 0)) {
                    auto differentiated = sparse.copy(powers);
                    sparse.set_power(differentiated, 0, take(subtract(sparse.power_at(powers, 0), one_, context())));
                    sparse.insert(residual, std::move(differentiated),
                        take(negate(take(multiply(coefficient, sparse.power_at(powers, 0), context())), context())));
                }
                sparse.insert(factor, std::move(powers), std::move(coefficient));
            }
            return arithmetic(Kind::Multiply, sparse.expression(factor), function);
        } catch (const algebra::sparse_detail::Unsupported &) {
        } catch (const Unsupported &) {}
        const auto source = take(algebra::coefficients(polynomial, variable,
            algebra::CoefficientDomain::Symbolic, context()));
        const auto change = take(algebra::coefficients(slope, variable,
            algebra::CoefficientDomain::Symbolic, context()));
        if (!source || !change || change->coefficients.size() < 2 ||
            source->coefficients.size() < change->coefficients.size()) return {};
        const auto degree = change->coefficients.size() - 1;
        const auto order = source->coefficients.size() - 1 - degree;
        RealPrimitiveWork search(context(), this);
        for (const auto &condition : source->conditions) search.append(condition);
        for (const auto &condition : change->conditions) search.append(condition);
        search.require(change->coefficients.back(), Property::Nonzero);
        auto candidate = zero_, factor = zero_;
        {
            detail::AssumptionScope scope(context(), search.conditions());
            take(execution_.terms(order + 1));
            std::vector<Expression> coefficients(order + 1, zero_);
            for (std::size_t k = order + 1; k-- != 0;) {
                step();
                const auto row = k + degree;
                auto residual = source->coefficients[row];
                if (row < order)
                    residual = search.arithmetic(Kind::Subtract, residual, search.arithmetic(Kind::Multiply,
                        take(numbers::from_unsigned(row + 1, context())), coefficients[row + 1]));
                for (std::size_t j = 0; j < degree; ++j) {
                    step();
                    if (row - j <= order)
                        residual = search.arithmetic(Kind::Subtract, residual, search.arithmetic(Kind::Multiply,
                            change->coefficients[j], coefficients[row - j]));
                }
                coefficients[k] = search.primitive_normal(
                    search.arithmetic(Kind::Divide, residual, change->coefficients.back()));
            }
            for (std::size_t row = 0; row < degree; ++row) {
                step();
                auto residual = source->coefficients[row];
                if (row < order)
                    residual = search.arithmetic(Kind::Subtract, residual, search.arithmetic(Kind::Multiply,
                        take(numbers::from_unsigned(row + 1, context())), coefficients[row + 1]));
                for (std::size_t j = 0; j <= row; ++j) {
                    step();
                    if (row - j <= order)
                        residual = search.arithmetic(Kind::Subtract, residual, search.arithmetic(Kind::Multiply,
                            change->coefficients[j], coefficients[row - j]));
                }
                if (!search.is_zero(residual)) return {};
            }
            for (std::size_t k = coefficients.size(); k-- != 0;)
                factor = search.arithmetic(Kind::Add,
                    search.arithmetic(Kind::Multiply, factor, variable), coefficients[k]);
            candidate = search.arithmetic(Kind::Multiply, factor, function);
        }
        RealPrimitiveWork proof(context(), this);
        for (const auto &condition : source->conditions) proof.append(condition);
        for (const auto &condition : change->conditions) proof.append(condition);
        const auto reconstructed = proof.arithmetic(Kind::Add, proof.differentiate(factor, variable),
            proof.arithmetic(Kind::Multiply, slope, factor));
        const auto &conditions = proof.primitive_identity(reconstructed, polynomial) ?
            proof.conditions() : search.conditions();
        for (const auto &condition : conditions) append(condition);
        return candidate;
    }
    if (is_zero(slope)) return {};
    const auto coefficients = take(algebra::coefficients(polynomial, variable,
        algebra::CoefficientDomain::Symbolic, context()));
    if (!coefficients) return {};
    for (const auto &condition : coefficients->conditions) append(condition);
    require(slope, Property::Nonzero);
    auto q = zero_, r = zero_, q_polynomial = zero_, r_polynomial = zero_;
    for (std::size_t k = coefficients->coefficients.size(); k-- != 0;) {
        step();
        const auto factor = take(numbers::from_unsigned(k + 1, context()));
        const auto dq = arithmetic(Kind::Multiply, factor, q);
        const auto dr = arithmetic(Kind::Multiply, factor, r);
        const auto &coefficient = coefficients->coefficients[k];
        if (kind == Function::Exp) {
            q = arithmetic(Kind::Divide, arithmetic(Kind::Subtract, coefficient, dq), slope);
        } else if (kind == Function::Sin) {
            q = negative(arithmetic(Kind::Divide, dr, slope));
            r = arithmetic(Kind::Divide, arithmetic(Kind::Subtract, dq, coefficient), slope);
        } else {
            q = arithmetic(Kind::Divide, arithmetic(Kind::Subtract, coefficient, dr), slope);
            r = arithmetic(Kind::Divide, dq, slope);
        }
        q_polynomial = arithmetic(Kind::Add, arithmetic(Kind::Multiply, q_polynomial, variable), q);
        if (kind != Function::Exp)
            r_polynomial = arithmetic(Kind::Add, arithmetic(Kind::Multiply, r_polynomial, variable), r);
    }
    if (kind == Function::Exp) return arithmetic(Kind::Multiply, q_polynomial, function);
    const auto argument = take(function.child(0));
    return arithmetic(Kind::Add,
        arithmetic(Kind::Multiply, q_polynomial, this->function(Function::Sin, argument)),
        arithmetic(Kind::Multiply, r_polynomial, this->function(Function::Cos, argument)));
}

std::optional<Expression> RealPrimitiveWork::special_quotient(
    const Expression &numerator, const Expression &denominator, const Expression &variable) {
    Expression argument = denominator, multiplier = numerator;
    Function target = Function::Li;
    if (denominator.function() == Function::Ln) {
        argument = take(denominator.child(0));
    } else {
        std::optional<Expression> call;
        const auto collect = [&](const auto &self, const Expression &value) -> void {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            if (value.kind() == Kind::Multiply) {
                self(self, take(value.child(0)));
                self(self, take(value.child(1)));
            } else if (!call && (value.function() == Function::Exp ||
                       value.function() == Function::Sin || value.function() == Function::Cos)) {
                call = value;
            } else multiplier = arithmetic(Kind::Multiply, multiplier, value);
        };
        multiplier = one_;
        collect(collect, numerator);
        if (!call) return std::nullopt;
        argument = take(call->child(0));
        target = call->function() == Function::Exp ? Function::Ei :
            call->function() == Function::Sin ? Function::Si : Function::Ci;
        multiplier = arithmetic(Kind::Multiply, multiplier, arithmetic(Kind::Divide, argument, denominator));
    }
    const auto change = differentiate(argument, variable);
    if (is_zero(change)) return std::nullopt;
    const auto scale = chain_scale(*this, multiplier, change, variable);
    if (!scale) return std::nullopt;
    if (target == Function::Li) {
        require(argument, Property::Positive);
        require(denominator, Property::Nonzero);
    } else require(argument, Property::Nonzero);
    const auto result_argument = target == Function::Ci ? function(Function::Abs, argument) : argument;
    return arithmetic(Kind::Multiply, *scale, function(target, result_argument));
}

std::optional<Expression> RealPrimitiveWork::gaussian(
    const Expression &value, const Expression &variable) {
    if (value.function() != Function::Exp) return std::nullopt;
    const auto phase = take(value.child(0));
    {
        algebra::polynomial_detail::PolynomialWork exact(
            variable, algebra::CoefficientDomain::Rational, context());
        exact.exact_tree(phase);
    }
    // Reject high powers while they are still compact, before allocating a dense prefix.
    const auto slope = differentiate(phase, variable);
    if (depends(differentiate(slope, variable), variable)) return std::nullopt;
    const auto polynomial = take(algebra::coefficients(phase, variable, algebra::CoefficientDomain::Symbolic, context()));
    if (!polynomial || polynomial->coefficients.size() != 3) return std::nullopt;
    for (const auto &condition : polynomial->conditions) append(condition);
    const auto &linear = polynomial->coefficients[1];
    const auto &quadratic = polynomial->coefficients[2];
    const auto sign = take(semantics::query(quadratic, Property::Negative, context()));
    if (sign.verdict() != Verdict::Proven) return std::nullopt;
    for (const auto &condition : sign.conditions()) append(condition);
    require(linear, Property::Real);
    require(polynomial->coefficients.front(), Property::Real);
    const auto two = take(integer(2, context()));
    const auto c = negative(quadratic);
    const auto root = function(Function::Sqrt, c);
    auto shift = arithmetic(Kind::Divide, linear, arithmetic(Kind::Multiply, two, c));
    if (!shift.number_properties()) shift = normal(result(take(algebra::cancel(shift, context()))));
    const auto argument = arithmetic(Kind::Multiply, root, arithmetic(Kind::Subtract, variable, shift));
    const auto constant = substitute(phase, variable, shift);
    const auto scale = arithmetic(Kind::Divide,
        arithmetic(Kind::Multiply, function(Function::Sqrt, function(Function::Acos, take(integer(-1, context())))),
            function(Function::Exp, constant)), arithmetic(Kind::Multiply, two, root));
    return arithmetic(Kind::Multiply, scale, function(Function::Erf, argument));
}

void PrimitiveParts::negate_remainder(detail::Execution &execution) {
    if (!zero(remainder))
        remainder = take(detail::make_compound(Kind::Negate, std::move(remainder), 0, 0, 0, execution));
}

void PrimitiveParts::scale_remainder(Kind operation, const Expression &coefficient,
    bool right_constant, detail::Execution &execution) {
    if (zero(remainder)) return;
    auto children = right_constant ? detail::Children(std::move(remainder), coefficient) :
        detail::Children(coefficient, std::move(remainder));
    remainder = take(detail::make_compound(operation, std::move(children), 0, 0, 0, execution));
}

PrimitiveParts RealPrimitiveWork::integrate_parts(const Expression &raw, const Expression &variable) {
#ifdef LMCAS_KERNEL_PROFILE
    LMCAS_PROFILE_STRATEGY(IntegrateParts, *this, raw, variable, allow_parts_);
    const auto integrate = [&]() -> PrimitiveParts {
#endif
    detail::Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    step();
    const auto zero = PrimitiveParts::zero;
    switch (raw.kind()) {
    case Kind::Add: case Kind::Subtract: case Kind::NaryAdd: {
        if (!raw.child_count()) return {zero_, zero_};
        auto left = integrate_parts(take(raw.child(0)), variable);
        const auto operation = raw.kind() == Kind::Subtract ? Kind::Subtract : Kind::Add;
        for (std::size_t i = 1; i < raw.child_count(); ++i) {
            auto right = integrate_parts(take(raw.child(i)), variable);
            left.accumulate(std::move(right), operation, execution_,
                [&](const Expression &a, const Expression &b) { return arithmetic(operation, a, b); },
                [&](Expression a, Expression b) {
                    auto remainder = take(detail::make_compound(operation,
                        {std::move(a), std::move(b)}, 0, 0, 0, execution_));
                    auto reduced = primitive_normal(remainder);
                    if (zero(reduced) || detail::ExpressionAccess::get(reduced)->occurrences <
                            detail::ExpressionAccess::get(remainder)->occurrences)
                        return reduced;
                    return remainder;
                });
        }
        return left;
    }
    case Kind::Negate: {
        auto parts = integrate_parts(take(raw.child(0)), variable);
        parts.primitive = negative(parts.primitive);
        parts.negate_remainder(execution_);
        return parts;
    }
    case Kind::Multiply: case Kind::Divide: {
        const auto unit = [&](const Expression &value) {
            if (detail::ExpressionAccess::get(value) == detail::ExpressionAccess::get(one_)) return true;
            const auto *number = detail::number(value);
            return number && take(number->compare(*detail::number(one_), execution_)) == 0;
        };
        const auto split = [&](const auto &self, const Expression &value) -> std::pair<Expression, Expression> {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            if (value.kind() == Kind::Negate) {
                auto factors = self(self, take(value.child(0)));
                factors.first = negative(factors.first);
                return factors;
            }
            if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide)
                return depends(value, variable) ? std::pair<Expression, Expression>{one_, value} :
                    std::pair<Expression, Expression>{value, one_};
            auto left = self(self, take(value.child(0))), right = self(self, take(value.child(1)));
            if (unit(left.second) && unit(right.second)) return {value, one_};
            if (unit(left.first) && unit(right.first)) return {one_, value};
            auto coefficient = arithmetic(value.kind(), left.first, right.first);
            if (unit(coefficient)) return {one_, value};
            auto dependent = arithmetic(value.kind(), left.second, right.second);
            return {std::move(coefficient), std::move(dependent)};
        };
        auto factors = split(split, raw);
        if (!unit(factors.first)) {
            if (is_zero(factors.first)) return {zero_, zero_};
            auto parts = integrate_parts(factors.second, variable);
            if (parts.stalled()) return {zero_, raw};
            auto solved = split(split, parts.primitive);
            const bool left_ratio = factors.first.kind() == Kind::Divide;
            const bool right_ratio = solved.first.kind() == Kind::Divide;
            auto coefficient = one_;
            if (left_ratio || right_ratio) {
                const auto numerator = arithmetic(Kind::Multiply,
                    left_ratio ? take(factors.first.child(0)) : factors.first,
                    right_ratio ? take(solved.first.child(0)) : solved.first);
                const auto denominator = arithmetic(Kind::Multiply,
                    left_ratio ? take(factors.first.child(1)) : one_,
                    right_ratio ? take(solved.first.child(1)) : one_);
                const auto scale = chain_scale(*this, numerator, denominator, variable);
                coefficient = scale ? *scale : arithmetic(Kind::Divide, numerator, denominator);
            } else coefficient = arithmetic(Kind::Multiply, factors.first, solved.first);
            parts.primitive = unit(solved.second) ? coefficient : unit(coefficient) ? solved.second :
                arithmetic(Kind::Multiply, coefficient, solved.second);
            parts.scale_remainder(Kind::Multiply, factors.first, false, execution_);
            return parts;
        }
        const auto left = take(raw.child(0)), right = take(raw.child(1));
        if (raw.kind() == Kind::Multiply) {
            if (left.kind() == Kind::Divide) {
                if (right.kind() == Kind::Divide)
                    return integrate_parts(arithmetic(Kind::Divide,
                        arithmetic(Kind::Multiply, take(left.child(0)), take(right.child(0))),
                        arithmetic(Kind::Multiply, take(left.child(1)), take(right.child(1)))), variable);
                return integrate_parts(arithmetic(Kind::Divide,
                    arithmetic(Kind::Multiply, take(left.child(0)), right), take(left.child(1))), variable);
            }
            if (right.kind() == Kind::Divide)
                return integrate_parts(arithmetic(Kind::Divide,
                    arithmetic(Kind::Multiply, left, take(right.child(0))), take(right.child(1))), variable);
        }
        break;
    }
    default: break;
    }
    const auto value = normal(raw);
    if (!depends(value, variable)) return {arithmetic(Kind::Multiply, value, variable), zero_};
    for (auto frame = active_; frame; frame = frame->parent)
        if (take(detail::structural_equal(value, *frame->value, execution_)) &&
            take(detail::structural_equal(variable, *frame->variable, execution_)))
            return {zero_, raw};
    struct Guard {
        const ActivePrimitive *&slot;
        ActivePrimitive frame;
        ~Guard() { slot = frame.parent; }
    } guard{active_, {&value, &variable, active_, detail::AssumptionScope::current(context()), {}}};
    active_ = &guard.frame;
    const auto attempt = [&](const auto &candidate) -> std::optional<PrimitiveParts> {
        detail::AssumptionScope scope(context(), conditions_);
        RealPrimitiveWork trial(context(), this);
        try {
            auto parts = candidate(trial);
            if (!parts) return std::nullopt;
            if (parts->stalled()) return std::nullopt;
            for (const auto &condition : trial.conditions()) append(condition);
            return parts;
        } catch (const Unsupported &) {
            return std::nullopt;
        } catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain) return std::nullopt;
            throw;
        }
    };
    const auto complete = [&](const auto &candidate) {
        return attempt([&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
            auto primitive = candidate(trial);
            if (!primitive) return std::nullopt;
            return PrimitiveParts{std::move(*primitive), zero_};
        });
    };
    // Constant-slope substitution integrates powers in their compact representation.
    if (value.kind() == Kind::Power)
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.substitution(value, one_, variable);
        })) return std::move(*parts);
    if (auto parts = complete([&](RealPrimitiveWork &trial) -> std::optional<Expression> {
        const auto coefficients = take(algebra::coefficients(
            value, variable, algebra::CoefficientDomain::Symbolic, context()));
        if (!coefficients) return std::nullopt;
        for (const auto &condition : coefficients->conditions) trial.append(condition);
        return trial.polynomial(coefficients->coefficients, variable);
    })) return std::move(*parts);
    if (auto parts = attempt([&](RealPrimitiveWork &trial) {
        return rational_primitive(trial, value, variable);
    })) return std::move(*parts);
    if (auto parts = attempt([&](RealPrimitiveWork &trial) {
        return quadratic_root_primitive(trial, value, variable);
    })) return std::move(*parts);
    if (auto parts = complete([&](RealPrimitiveWork &trial) {
        return elementary_primitive(trial, value, variable);
    })) return std::move(*parts);
    if (auto parts = attempt([&](RealPrimitiveWork &trial) {
        return trigonometric_primitive(trial, value, variable);
    })) return std::move(*parts);
    // Reduce a quotient before normalization distributes its numerator and
    // integration by parts introduces separate elliptic charts. Keep partial
    // reductions for the fallback after the elementary strategies.
    if (raw.kind() == Kind::Divide)
        if (auto parts = attempt([&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
            auto result = algebraic_integral(trial, raw, variable, IntegralGoal::Primitive);
            if (!result) return {};
            auto &parts = std::get<PrimitiveParts>(*result);
            if (!zero(parts.remainder)) return {};
            return std::move(parts);
        })) return std::move(*parts);
    if (allow_parts_)
        if (auto parts = attempt([&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
            auto parts = parts_primitive(trial, value, variable, true);
            if (!parts) return std::nullopt;
            const auto remainder = trial.primitive_normal(parts->remainder);
            const auto tail = rational_primitive(trial, remainder, variable);
            if (!tail || !zero(tail->remainder)) return std::nullopt;
            return PrimitiveParts{trial.arithmetic(Kind::Add, parts->primitive, tail->primitive), zero_};
        })) return std::move(*parts);
    if (auto parts = attempt([&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
        const auto reduced = trial.primitive_normal(value);
        if (take(detail::structural_equal(value, reduced, execution_))) return std::nullopt;
        return trial.integrate_parts(reduced, variable);
    })) return std::move(*parts);
    switch (value.kind()) {
    case Kind::Multiply: {
        const auto left = take(value.child(0)), right = take(value.child(1));
        const auto reciprocal = [&](const Expression &factor) {
            if (factor.kind() != Kind::Power) return false;
            const auto exponent = take(factor.child(1));
            const auto *number = detail::number(exponent);
            return number && !exponent.precision() &&
                take(number->compare(*detail::number(negative(one_)), execution_)) == 0;
        };
        if (reciprocal(right))
            if (auto parts = complete([&](RealPrimitiveWork &trial) {
                return trial.special_quotient(left, take(right.child(0)), variable);
            })) return std::move(*parts);
        if (reciprocal(left))
            if (auto parts = complete([&](RealPrimitiveWork &trial) {
                return trial.special_quotient(right, take(left.child(0)), variable);
            })) return std::move(*parts);
        if (left.kind() == Kind::Divide) {
            if (right.kind() == Kind::Divide)
                return integrate_parts(arithmetic(Kind::Divide,
                    arithmetic(Kind::Multiply, take(left.child(0)), take(right.child(0))),
                    arithmetic(Kind::Multiply, take(left.child(1)), take(right.child(1)))), variable);
            return integrate_parts(arithmetic(Kind::Divide,
                arithmetic(Kind::Multiply, take(left.child(0)), right), take(left.child(1))), variable);
        }
        if (right.kind() == Kind::Divide)
            return integrate_parts(arithmetic(Kind::Divide,
                arithmetic(Kind::Multiply, left, take(right.child(0))), take(right.child(1))), variable);
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.elementary_product(left, right, variable);
        })) return std::move(*parts);
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.polynomial_product(left, right, variable);
        })) return std::move(*parts);
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.polynomial_product(right, left, variable);
        })) return std::move(*parts);
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.substitution(left, right, variable);
        })) return std::move(*parts);
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.substitution(right, left, variable);
        })) return std::move(*parts);
        break;
    }
    case Kind::Divide: {
        const auto numerator = take(value.child(0)), denominator = take(value.child(1));
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.special_quotient(numerator, denominator, variable);
        })) return std::move(*parts);
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            const auto inverse = trial.arithmetic(Kind::Power, denominator, trial.negative(one_));
            return trial.substitution(inverse, numerator, variable);
        })) return std::move(*parts);
        break;
    }
    case Kind::Power: {
        const auto base = take(value.child(0)), exponent = take(value.child(1));
        if (const auto *number = detail::number(exponent); number && !exponent.precision() &&
            take(number->compare(*detail::number(negative(one_)), execution_)) == 0)
            if (auto parts = complete([&](RealPrimitiveWork &trial) {
                return trial.special_quotient(one_, base, variable);
            })) return std::move(*parts);
        if (equal(exponent, take(integer(2, context()))))
            if (auto parts = complete([&](RealPrimitiveWork &trial) {
                return trial.elementary_product(base, base, variable);
            })) return std::move(*parts);
        if (base.function() == Function::Exp && !depends(exponent, variable)) {
            if (auto parts = complete([&](RealPrimitiveWork &trial) -> std::optional<Expression> {
                const auto slope = trial.arithmetic(Kind::Multiply, exponent,
                    trial.differentiate(take(base.child(0)), variable));
                if (trial.depends(slope, variable) || trial.is_zero(slope)) return std::nullopt;
                trial.require(slope, Property::Nonzero);
                return trial.arithmetic(Kind::Divide, value, slope);
            })) return std::move(*parts);
        }
        break;
    }
    case Kind::Call:
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.gaussian(value, variable);
        })) {
            // The polynomial coefficients and the sign of the quadratic
            // term certify completion of the square on the real domain.
            parts->certified = true;
            parts->form = PrimitiveForm::Preserve;
            return std::move(*parts);
        }
        if (auto parts = complete([&](RealPrimitiveWork &trial) {
            return trial.substitution(value, one_, variable);
        })) return std::move(*parts);
        break;
    default: break;
    }
    if (auto parts = attempt([&](RealPrimitiveWork &trial) {
        return fractional_primitive(trial, value, variable);
    })) return std::move(*parts);
    if (auto parts = attempt([&](RealPrimitiveWork &trial) {
        return compound_substitution(trial, raw, variable);
    })) return std::move(*parts);
    const auto count = conditions_.size();
    const auto distributed = expanded(value);
    if (!take(detail::structural_equal(distributed, value, execution_))) {
        auto parts = integrate_parts(distributed, variable);
        if (!parts.stalled()) return parts;
    }
    conditions_.erase(conditions_.begin() + count, conditions_.end());
    if (allow_parts_)
        if (auto parts = attempt([&](RealPrimitiveWork &trial) {
            return parts_primitive(trial, value, variable);
        })) return std::move(*parts);
    return {zero_, raw};
#ifdef LMCAS_KERNEL_PROFILE
    };
    auto result = integrate();
    lmcas_profile_strategy.result(detail::profile::Event::IntegratePartsHit, result);
    return result;
#endif
}

std::optional<std::vector<Expression>> RealPrimitiveWork::primitive_zeros(
    const Expression &source, const Expression &variable) {
    detail::Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    step();
    auto value = normal(source);
    if (!depends(value, variable)) {
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(value, Property::Nonzero, context()));
        if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return std::vector<Expression>{};
        return std::nullopt;
    }
    if (value.function() == Function::Sqrt || value.function() == Function::Abs ||
        (value.kind() == Kind::Power && !depends(take(value.child(1)), variable)))
        return primitive_zeros(take(value.child(0)), variable);
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
        // Isolate each factor's zeros and poles before expanding their product.
        auto points = primitive_zeros(take(value.child(0)), variable);
        if (points) {
            auto other = primitive_zeros(take(value.child(1)), variable);
            if (other) {
                for (auto &point : *other) {
                    const bool duplicate = std::any_of(points->begin(), points->end(), [&](const auto &old) {
                        return take(detail::structural_equal(old, point, execution_));
                    });
                    if (duplicate) continue;
                    take(execution_.terms(points->size() + 1));
                    points->push_back(std::move(point));
                }
                return points;
            }
        }
    }
    const auto proven = [&](const Expression &subject, Property property) {
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(subject, property, context()));
        return proof.verdict() == Verdict::Proven && proof.conditions().empty();
    };
    const auto polynomial_roots = [&](const Expression &polynomial,
                                      const Expression &coordinate) -> std::optional<std::vector<Expression>> {
        auto exact = take(solve::polynomial(polynomial, coordinate, solve::RootDomain::Real, context()));
        if (exact) {
            if (auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*exact)) {
                std::vector<Expression> roots;
                take(execution_.terms(finite->roots.size()));
                roots.reserve(finite->roots.size());
                for (auto &root : finite->roots) roots.push_back(std::move(root.value));
                return roots;
            }
            if (std::holds_alternative<solve::NoPolynomialSolutions>(*exact))
                return std::vector<Expression>{};
            return std::nullopt;
        }
        auto projected = take(algebra::coefficients(
            polynomial, coordinate, algebra::CoefficientDomain::Symbolic, context()));
        if (!projected) return std::nullopt;
        for (const auto &condition : projected->conditions) {
            const auto proof = take(semantics::query(condition, context()));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return std::nullopt;
        }
        auto coefficients = std::move(projected->coefficients);
        while (!coefficients.empty() && is_zero(coefficients.back())) coefficients.pop_back();
        if (coefficients.size() > 2) {
            algebra::polynomial_detail::PolynomialWork squarefree(
                coordinate, algebra::CoefficientDomain::Symbolic, context());
            const auto common = squarefree.gcd(squarefree.copy(coefficients),
                squarefree.differentiated(coefficients), algebra::CoefficientDomain::Symbolic);
            if (common.size() > 1)
                coefficients = squarefree.division(std::move(coefficients), common, false,
                    algebra::CoefficientDomain::Symbolic).quotient;
            for (const auto &fact : squarefree.premises()) {
                const auto proof = take(semantics::query(fact, context()));
                if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return std::nullopt;
            }
        }
        if (coefficients.empty()) return std::nullopt;
        if (coefficients.size() == 1) {
            if (proven(coefficients[0], Property::Nonzero)) return std::vector<Expression>{};
            return std::nullopt;
        }
        if (coefficients.size() == 2) {
            if (!proven(coefficients[1], Property::Nonzero)) return std::nullopt;
            return std::vector<Expression>{arithmetic(Kind::Divide,
                negative(coefficients[0]), coefficients[1])};
        }
        if (coefficients.size() != 3 || !proven(coefficients[2], Property::Nonzero))
            return std::nullopt;
        const auto discriminant = expanded(arithmetic(Kind::Subtract,
            arithmetic(Kind::Multiply, coefficients[1], coefficients[1]),
            arithmetic(Kind::Multiply, take(integer(4, context())),
                arithmetic(Kind::Multiply, coefficients[2], coefficients[0]))));
        if (proven(discriminant, Property::Negative)) return std::vector<Expression>{};
        if (!proven(discriminant, Property::Nonnegative)) return std::nullopt;
        const auto radical = function(Function::Sqrt, discriminant);
        const auto denominator = arithmetic(Kind::Multiply, take(integer(2, context())), coefficients[2]);
        return std::vector<Expression>{
            arithmetic(Kind::Divide, arithmetic(Kind::Subtract, negative(coefficients[1]), radical), denominator),
            arithmetic(Kind::Divide, arithmetic(Kind::Add, negative(coefficients[1]), radical), denominator)};
    };
    try {
        algebra::polynomial_detail::RationalProjection projection(
            variable, context(), algebra::CoefficientDomain::Symbolic);
        auto fraction = projection.input(value);
        auto &polynomial = projection.work();
        const auto common = polynomial.gcd(polynomial.copy(fraction.numerator),
            polynomial.copy(fraction.denominator), algebra::CoefficientDomain::Symbolic);
        if (common.size() > 1) {
            fraction.numerator = polynomial.division(std::move(fraction.numerator), common, false,
                algebra::CoefficientDomain::Symbolic).quotient;
            fraction.denominator = polynomial.division(std::move(fraction.denominator), common, false,
                algebra::CoefficientDomain::Symbolic).quotient;
        }
        for (const auto &fact : polynomial.premises()) {
            const auto proof = take(semantics::query(fact, context()));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return std::nullopt;
        }
        std::vector<Expression> points;
        const auto include = [&](const std::vector<Expression> &coefficients) {
            auto roots = polynomial_roots(projection.work().output(coefficients), variable);
            if (!roots) return false;
            take(execution_.terms(points.size() + roots->size()));
            for (auto &point : *roots) points.push_back(std::move(point));
            return true;
        };
        if (!include(fraction.numerator) || !include(fraction.denominator)) return std::nullopt;
        for (const auto &hole : projection.holes()) if (!include(hole)) return std::nullopt;
        return points;
    } catch (const Unsupported &) {}
    std::vector<Expression> generators;
    const auto collect = [&](const auto &self, const Expression &node) -> void {
        detail::Recursion nested(execution_);
        if (!nested) throw nested.error();
        step();
        if (node.binding_scope() || node.precision()) return;
        if ((node.function() == Function::Exp || node.function() == Function::Ln ||
                node.function() == Function::Sqrt) && depends(node, variable)) {
            for (const auto &old : generators)
                if (take(detail::structural_equal(old, node, execution_))) return;
            take(execution_.terms(generators.size() + 1));
            generators.push_back(node);
        }
        for (std::size_t i = 0; i < node.child_count(); ++i) self(self, take(node.child(i)));
    };
    collect(collect, value);
    for (const auto &generator : generators) {
        if (generator.function() == Function::Sqrt) {
            const auto coordinate = take(detail::fresh_variable("_primitive_radical_zero",
                {&value, &variable}, execution_));
            const auto mapped = take(lmcas::substitute(value,
                take(rule(generator, coordinate, context())), context()));
            auto projected = take(algebra::coefficients(
                mapped, coordinate, algebra::CoefficientDomain::Symbolic, context()));
            if (!projected) continue;
            bool justified = true;
            for (const auto &fact : projected->conditions) {
                const auto proof = take(semantics::query(fact, context()));
                if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) {
                    justified = false;
                    break;
                }
            }
            if (!justified) continue;
            const auto argument = take(generator.child(0));
            RealPrimitiveWork norm(context(), this);
            const auto binary = [&](Kind kind, const Expression &left, const Expression &right) {
                return take(detail::binary(kind, left, right, execution_));
            };
            auto even = zero_, odd = zero_;
            // Horner reduction modulo t^2 = argument keeps the zero calculation
            // independent of realness inference for an expanded radicand.
            for (std::size_t i = projected->coefficients.size(); i-- > 0;) {
                step();
                auto &part = i % 2 ? odd : even;
                part = norm.expanded(binary(Kind::Add,
                    binary(Kind::Multiply, part, argument), projected->coefficients[i]));
            }
            const auto zero = [](const Expression &part) {
                const auto *number = detail::number(part);
                return number && number->is_zero();
            };
            Expression polynomial = zero(even) ? odd : zero(odd) ? even :
                binary(Kind::Subtract, binary(Kind::Multiply, even, even),
                    binary(Kind::Multiply, binary(Kind::Multiply, odd, odd), argument));
            for (const auto &fact : norm.conditions()) {
                const auto proof = take(semantics::query(fact, context()));
                if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) {
                    justified = false;
                    break;
                }
            }
            // The norm contains every radical zero; the radicand also retains
            // its original poles. Extra candidate zeros undergo the same source check.
            if (justified)
                if (auto points = primitive_zeros(binary(Kind::Multiply, polynomial, argument), variable))
                    return points;
            continue;
        }
        const auto coordinate = take(detail::fresh_variable("_primitive_zero", {&value, &variable}, execution_));
        const auto mapped = substitute(value, generator, coordinate);
        if (depends(mapped, variable)) continue;
        auto roots = polynomial_roots(mapped, coordinate);
        if (!roots) continue;
        std::vector<Expression> points;
        bool complete = true;
        for (const auto &root : *roots) {
            Expression target = root;
            if (generator.function() == Function::Exp) {
                if (proven(root, Property::Nonpositive)) continue;
                if (!proven(root, Property::Positive)) { complete = false; break; }
                target = function(Function::Ln, root);
            } else {
                target = function(Function::Exp, root);
            }
            auto inverse = primitive_zeros(arithmetic(Kind::Subtract, take(generator.child(0)), target), variable);
            if (!inverse) { complete = false; break; }
            take(execution_.terms(points.size() + inverse->size()));
            for (auto &point : *inverse) points.push_back(std::move(point));
        }
        if (complete) return points;
    }
    return std::nullopt;
}

bool RealPrimitiveWork::primitive_removable(const semantics::Condition &condition,
    const Expression &primitive, const Expression &source, const Expression &variable,
    const Premises &neighborhood) {
    detail::Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    step();
    if (condition.scope || !condition.truth || !depends(condition.subject, variable)) return false;
    bool source_covered = false;
    if (condition.property == Property::Nonzero) {
        RealPrimitiveWork regular(context(), this);
        regular.domain(condition.subject, false);
        source_covered = true;
        for (const auto &fact : regular.conditions()) {
            const auto proof = take(semantics::query(fact, context()));
            if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) continue;
            if (!primitive_removable(fact, primitive, source, variable, neighborhood)) {
                source_covered = false;
                break;
            }
        }
        const auto numerator = regular.primitive_normal(condition.subject, true);
        const auto proof = take(semantics::query(numerator, Property::Nonzero, context()));
        if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) {
            bool justified = true;
            for (const auto &fact : regular.conditions()) {
                const auto known = take(semantics::query(fact, context()));
                if (known.verdict() != Verdict::Proven || !known.conditions().empty()) {
                    justified = false;
                    break;
                }
            }
            if (justified) return true;
        }
    }
    if (condition.property == Property::Defined || condition.property == Property::Finite ||
        condition.property == Property::Real) {
        RealPrimitiveWork witness(context(), this);
        witness.domain(condition.subject, condition.property == Property::Real);
        for (const auto &fact : witness.conditions()) {
            const auto proof = take(semantics::query(fact, context()));
            if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) continue;
            if (take(semantics::detail::condition_equal(fact, condition, execution_)) ||
                !primitive_removable(fact, primitive, source, variable, neighborhood)) return false;
        }
        return true;
    }
    if (condition.property != Property::Nonzero) {
        const auto weaker = condition.property == Property::Positive ||
            condition.property == Property::PrincipalLogInterior ? Property::Nonnegative :
            condition.property == Property::Negative ? Property::Nonpositive : Property::Defined;
        if (weaker == Property::Defined) return false;
        const auto proof = take(semantics::query(condition.subject, weaker, context()));
        if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) return false;
    }
    auto points = primitive_zeros(condition.subject, variable);
    if (!points) return false;
    bool extended = false;
    const auto point_condition = [&](const semantics::Condition &fact, const Expression &point) {
        auto replaced = semantics::substitute(fact, take(rule(variable, point, context())), context());
        if (!replaced) {
            if (replaced.error().code == ErrorCode::Domain) return Verdict::Disproven;
            throw replaced.error();
        }
        const auto queried = semantics::query(replaced.value(), context());
        if (!queried) {
            if (queried.error().code == ErrorCode::Domain) return Verdict::Disproven;
            throw queried.error();
        }
        const auto &proof = queried.value();
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) return proof.verdict();
        const auto expanded = algebra::expand(replaced.value().subject, context());
        if (!expanded) {
            if (expanded.error().code != ErrorCode::Domain) throw expanded.error();
            return fact.property == Property::Defined && !fact.truth ? Verdict::Proven : Verdict::Disproven;
        }
        if (!expanded.value().conditions().empty()) return Verdict::Undetermined;
        const auto normalized = semantics::simplify(expanded.value().expression(), context());
        if (!normalized) {
            if (normalized.error().code != ErrorCode::Domain) throw normalized.error();
            return fact.property == Property::Defined && !fact.truth ? Verdict::Proven : Verdict::Disproven;
        }
        if (!normalized.value().conditions().empty() || take(detail::structural_equal(
                normalized.value().expression(), replaced.value().subject, execution_))) return Verdict::Undetermined;
        replaced.value().subject = normalized.value().expression();
        const auto canonical = semantics::query(replaced.value(), context());
        if (!canonical) {
            if (canonical.error().code == ErrorCode::Domain) return Verdict::Disproven;
            throw canonical.error();
        }
        return canonical.value().conditions().empty() ? canonical.value().verdict() : Verdict::Undetermined;
    };
    const auto predicate = [&](const semantics::Condition &fact) -> std::optional<Expression> {
        if (fact.scope) return std::nullopt;
        if (fact.property == Property::Truth)
            return fact.truth ? fact.subject : take(relations::logical_not(fact.subject, context()));
        if (fact.property == Property::Real) {
            const bool truth = fact.truth;
            auto subject = fact.subject;
            RelationOp operation = RelationOp::GreaterEqual;
            if (subject.kind() == Kind::Power) {
                const auto *exponent = detail::number(take(subject.child(1)));
                if (!exponent || !exponent->is_finite() || exponent->is_integer()) return std::nullopt;
                subject = take(subject.child(0));
            } else if (const auto function = subject.function()) {
                const auto argument = take(subject.child(0));
                switch (*function) {
                case Function::Ln: case Function::Log10:
                    subject = argument; operation = RelationOp::Greater; break;
                case Function::Log1p:
                    subject = arithmetic(Kind::Add, one_, argument); operation = RelationOp::Greater; break;
                case Function::Asin: case Function::Acos:
                    subject = arithmetic(Kind::Subtract, one_,
                        arithmetic(Kind::Multiply, argument, argument)); break;
                case Function::Acosh: subject = arithmetic(Kind::Subtract, argument, one_); break;
                case Function::Atanh:
                    subject = arithmetic(Kind::Subtract, one_,
                        arithmetic(Kind::Multiply, argument, argument));
                    operation = RelationOp::Greater; break;
                case Function::Sqrt: subject = argument; break;
                default: return std::nullopt;
                }
            } else {
                return std::nullopt;
            }
            auto result = take(relations::relation(operation, subject, zero_, context()));
            return truth ? result : take(relations::logical_not(result, context()));
        }
        RelationOp operation;
        switch (fact.property) {
        case Property::Zero: operation = RelationOp::Equal; break;
        case Property::Nonzero: operation = RelationOp::NotEqual; break;
        case Property::Positive: operation = RelationOp::Greater; break;
        case Property::Nonnegative: operation = RelationOp::GreaterEqual; break;
        case Property::Negative: operation = RelationOp::Less; break;
        case Property::Nonpositive: operation = RelationOp::LessEqual; break;
        default: return std::nullopt;
        }
        auto result = take(relations::relation(operation, fact.subject, zero_, context()));
        return fact.truth ? result : take(relations::logical_not(result, context()));
    };
    const auto near = [&](const Expression &test, const Expression &point, LimitDirection direction) {
        const LimitPoint limit_point{variable, point, BindingDomain::Real, direction};
        if (test.kind() == Kind::Relation) {
            try {
                algebra::polynomial_detail::RationalProjection projection(
                    variable, context(), algebra::CoefficientDomain::Symbolic);
                const auto difference = take(detail::binary(Kind::Subtract,
                    take(test.child(0)), take(test.child(1)), execution_));
                const auto fraction = projection.input(difference);
                const auto sign = [&](const std::vector<Expression> &coefficients) -> std::optional<int> {
                    const auto polynomial = projection.work().output(coefficients);
                    for (const auto operation : {RelationOp::Equal, RelationOp::Greater, RelationOp::Less}) {
                        const auto predicate = take(relations::relation(operation, polynomial, zero_, context()));
                        if (take(detail::predicate_near(predicate, limit_point, context())) == Verdict::Proven)
                            return operation == RelationOp::Equal ? 0 : operation == RelationOp::Greater ? 1 : -1;
                    }
                    return std::nullopt;
                };
                // Polynomial germs avoid a symbolic reciprocal series whose leading
                // coefficient may cancel only after rational normalization.
                const auto numerator = sign(fraction.numerator), denominator = sign(fraction.denominator);
                bool regular = numerator && denominator && *denominator != 0;
                if (regular) for (const auto &hole : projection.holes()) {
                    const auto value = sign(hole);
                    if (!value || !*value) { regular = false; break; }
                }
                if (regular) for (const auto &fact : projection.work().premises()) {
                    const auto proof = take(semantics::query(fact, context()));
                    if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) {
                        regular = false;
                        break;
                    }
                }
                if (regular) {
                    const auto value = *numerator * *denominator;
                    bool truth = false;
                    switch (*test.relation_op()) {
                    case RelationOp::Equal: truth = value == 0; break;
                    case RelationOp::NotEqual: truth = value != 0; break;
                    case RelationOp::Greater: truth = value > 0; break;
                    case RelationOp::GreaterEqual: truth = value >= 0; break;
                    case RelationOp::Less: truth = value < 0; break;
                    case RelationOp::LessEqual: truth = value <= 0; break;
                    }
                    return truth ? Verdict::Proven : Verdict::Disproven;
                }
            } catch (const Unsupported &) {}
        }
        return take(detail::predicate_near(test, limit_point, context()));
    };
    for (const auto &point : *points) {
        bool excluded = false;
        bool below = true, above = true;
        bool below_excluded = false, above_excluded = false;
        {
            detail::AssumptionScope local(context(), variable, BindingDomain::Real);
            // The source snapshot makes extension independent of earlier derivative exclusions.
            for (const auto &reference : neighborhood) {
                const auto &fact = (*reference.first)[reference.second];
                if (point_condition(fact, point) == Verdict::Disproven) {
                    excluded = true;
                    break;
                }
            }
        }
        if (excluded) continue;
        extended = true;
        {
            detail::AssumptionScope local(context(), variable, BindingDomain::Real);
            for (const auto &reference : neighborhood) {
                const auto &fact = (*reference.first)[reference.second];
                const auto test = predicate(fact);
                if (!test) continue;
                if (!below_excluded) {
                    const auto truth = near(*test, point, LimitDirection::FromBelow);
                    below &= truth == Verdict::Proven;
                    below_excluded = truth == Verdict::Disproven;
                }
                if (!above_excluded) {
                    const auto truth = near(*test, point, LimitDirection::FromAbove);
                    above &= truth == Verdict::Proven;
                    above_excluded = truth == Verdict::Disproven;
                }
            }
        }
        if (!below && !above) {
            const auto coefficients = take(algebra::coefficients(condition.subject, variable,
                algebra::CoefficientDomain::Symbolic, context()));
            if (!coefficients || !coefficients->conditions.empty() || coefficients->coefficients.size() != 2)
                return false;
            const auto &slope = coefficients->coefficients[1];
            const auto known = [&](Property property) {
                detail::AssumptionScope scope(context(), conditions_);
                const auto proof = take(semantics::query(slope, property, context()));
                return proof.verdict() == Verdict::Proven && proof.conditions().empty();
            };
            if (!known(Property::Real) || !known(Property::Nonzero) ||
                known(Property::Positive) || known(Property::Negative)) return false;
            // Each real nonzero slope admits its corresponding side of the source boundary.
            for (const auto sign : {Property::Positive, Property::Negative}) {
                RealPrimitiveWork side(context(), this);
                side.append({slope, sign});
                detail::AssumptionScope scope(context(), side.conditions());
                if (!side.primitive_removable(condition, primitive, source, variable, neighborhood)) return false;
            }
            return true;
        }
        if ((!below && !below_excluded) || (!above && !above_excluded)) return false;
        std::unordered_map<const detail::Node *, bool> continuity_cache;
        const auto relative_continuity = [&](const auto &self, const Expression &value) -> bool {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            const auto [cached, inserted] = continuity_cache.try_emplace(detail::ExpressionAccess::get(value), false);
            if (!inserted) return cached->second;
            bool &continuous = cached->second;
            if (value.precision() || value.binding_scope()) return false;
            if (!depends(value, variable) || same_structure(value, variable)) return continuous = true;
            const auto at = [&](const Expression &subject, Property property) {
                return point_condition({subject, property}, point) == Verdict::Proven;
            };
            const auto on_sides = [&](const Expression &subject, RelationOp operation) {
                const auto test = take(relations::relation(operation, subject, zero_, context()));
                return (!below || near(test, point, LimitDirection::FromBelow) == Verdict::Proven) &&
                    (!above || near(test, point, LimitDirection::FromAbove) == Verdict::Proven);
            };
            for (std::size_t i = 0; i < value.child_count(); ++i)
                if (!self(self, take(value.child(i)))) return false;
            switch (value.kind()) {
            case Kind::Add: case Kind::Subtract: case Kind::Multiply:
            case Kind::NaryAdd: case Kind::NaryMultiply: case Kind::Negate:
            case Kind::Complex: return continuous = true;
            case Kind::Divide: return continuous = at(take(value.child(1)), Property::Nonzero);
            case Kind::Power: {
                const auto base = take(value.child(0)), exponent = take(value.child(1));
                const auto *number = detail::number(exponent);
                if (!number || !number->is_finite()) return false;
                if (number->is_integer())
                    return continuous = (!number->is_zero() && !number->is_negative()) || at(base, Property::Nonzero);
                return continuous = (at(base, Property::Positive) ||
                    (!number->is_negative() && at(base, Property::Nonnegative))) &&
                    on_sides(base, number->is_negative() ? RelationOp::Greater : RelationOp::GreaterEqual);
            }
            case Kind::Call: break;
            default: return false;
            }
            if (!value.function()) return false;
            const auto target = *value.function();
            if (target == Function::Atan2 && value.child_count() == 2)
                return continuous = at(take(value.child(0)), Property::Nonzero) ||
                    at(take(value.child(1)), Property::Positive);
            if (value.child_count() != 1) return false;
            const auto argument = take(value.child(0));
            switch (target) {
            case Function::RealPart: case Function::ImagPart: case Function::Conjugate:
                return continuous = true;
            case Function::Arg:
                if (argument.kind() == Kind::Complex)
                    return continuous = at(take(argument.child(0)), Property::Positive) ||
                        at(take(argument.child(1)), Property::Nonzero);
                return continuous = at(argument, Property::Positive);
            case Function::Sin: case Function::Cos: case Function::Exp: case Function::Expm1:
            case Function::Sinh: case Function::Cosh: case Function::Tanh: case Function::Asinh:
            case Function::Atan: case Function::Abs: case Function::Erf: case Function::Erfc:
            case Function::Si: return continuous = at(argument, Property::Real);
            case Function::Sqrt:
                return continuous = at(argument, Property::Nonnegative) && on_sides(argument, RelationOp::GreaterEqual);
            case Function::Asin: case Function::Acos: {
                const auto margin = take(detail::binary(Kind::Subtract, one_,
                    take(detail::binary(Kind::Multiply, argument, argument, execution_)), execution_));
                return continuous = at(argument, Property::Real) && at(margin, Property::Nonnegative) &&
                    on_sides(margin, RelationOp::GreaterEqual);
            }
            case Function::Acosh: {
                const auto margin = take(detail::binary(Kind::Subtract, argument, one_, execution_));
                return continuous = at(margin, Property::Nonnegative) && on_sides(margin, RelationOp::GreaterEqual);
            }
            case Function::Ln: case Function::Log10:
                return continuous = at(argument, Property::Positive) && on_sides(argument, RelationOp::Greater);
            default: return false;
            }
        };
        for (const auto &value : {primitive, source}) {
            if (below && above) {
                const auto continuity = calculus::continuity_at(value, variable, point, context());
                if (!continuity) {
                    if (continuity.error().code == ErrorCode::Domain) return false;
                    throw continuity.error();
                }
                if (!continuity.value() || *continuity.value() != Continuity::Continuous) return false;
                continue;
            }
            // The admitted side supplies continuity relative to the real source domain.
            detail::AssumptionScope local(context(), variable, BindingDomain::Real);
            try {
                const auto at = take(lmcas::substitute(value, take(rule(variable, point, context())), context()));
                const auto normalized = take(semantics::simplify(at, context()));
                if (!normalized.conditions().empty()) return false;
                const auto real = take(semantics::query(normalized.expression(), Property::Real, context()));
                if (real.verdict() != Verdict::Proven || !real.conditions().empty()) return false;
                // Closed real sqrt and inverse-trig branches are continuous at
                // their endpoints even when their ordinary derivatives are not.
                if (relative_continuity(relative_continuity, value)) continue;
                const auto limit = take(calculus::limit(take(lmcas::limit(value,
                    {variable, point, BindingDomain::Real,
                        below ? LimitDirection::FromBelow : LimitDirection::FromAbove}, context())), context()));
                const auto *known = std::get_if<semantics::Result>(&limit);
                if (!known || known->kind() != semantics::ResultKind::Value || !known->conditions().empty())
                    return false;
                const auto same = take(semantics::equivalent(
                    normalized.expression(), known->expression(), context()));
                if (same.verdict() != Verdict::Proven || !same.conditions().empty()) return false;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                return false;
            }
        }
    }
    // Source-covered domain witnesses add no exclusion when all zeros are outside the source.
    return extended || source_covered;
}

bool RealPrimitiveWork::primitive_certificate(const PrimitiveParts &parts,
    const Expression &source, const Expression &variable, bool source_checked) {
    LMCAS_PROFILE_SCOPE(PrimitiveCandidate);
    std::optional<Expression> residual_source;
    const auto target = [&]() -> const Expression & {
        const auto *remainder = detail::number(parts.remainder);
        if (remainder && remainder->is_zero()) return source;
        if (!residual_source)
            residual_source = take(detail::make_compound(Kind::Subtract,
                {source, parts.remainder}, 0, 0, 0, execution_));
        return *residual_source;
    };
    // Caller premises define the source neighborhood before candidate exclusions.
    const auto *source_scope = detail::AssumptionScope::current(context());
    std::optional<Premises> neighborhood;
    const auto source_neighborhood = [&]() -> const Premises & {
        if (!neighborhood) {
            neighborhood.emplace();
            const auto include = [&](const std::vector<semantics::Condition> &facts) {
                const auto count = facts.size();
                for (std::size_t i = 0; i < count; ++i) {
                    const auto &fact = facts[i];
                    if (fact.scope || !depends(fact.subject, variable)) continue;
                    const auto proof = take(semantics::query(fact, context()));
                    if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) continue;
                    take(execution_.terms(neighborhood->size() + 1));
                    neighborhood->push_back({&facts, i});
                }
            };
            for (auto scope = source_scope; scope; scope = scope->parent())
                if (scope->conditions() && scope->conditions() != &conditions_) include(*scope->conditions());
            if (context().assumptions()) include(semantics::detail::SemanticAccess::roots(*context().assumptions()));
        }
        return *neighborhood;
    };
    const auto certify = [&](const auto &self, RealPrimitiveWork &work, const Expression &primitive,
                             const Expression &remainder, const Expression &input,
                             const std::vector<semantics::Condition> &region) -> bool {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        // Proof snapshots stay fixed while candidate requirements accumulate.
        const auto declared_conditions = work.conditions();
        detail::AssumptionScope declared(context(), declared_conditions);
        semantics::detail::ScopedFacts declared_facts(context());
        const auto find = [&](const auto &visit, const Expression &value) -> std::optional<Expression> {
            if (value.kind() == Kind::Piecewise) return value;
            if (value.binding_scope()) return std::nullopt;
            for (std::size_t i = 0; i < value.child_count(); ++i)
                if (auto found = visit(visit, take(value.child(i)))) return found;
            return std::nullopt;
        };
        auto choice = find(find, primitive);
        if (!choice) choice = find(find, remainder);
        if (!choice) choice = find(find, input);
        if (choice) {
            source_neighborhood();
            auto guard = take(relations::relation(RelationOp::Equal, zero_, zero_, context()));
            std::vector<semantics::Condition> path;
            std::vector<std::pair<semantics::Condition, Expression>> domains;
            const auto publish = [&] {
                if (domains.empty()) return;
                detail::AssumptionScope declared_source(context(), work.conditions());
                semantics::detail::ScopedFacts source_facts(context());
                std::vector<semantics::Condition> pending;
                std::vector<std::pair<Expression, std::vector<Expression>>> norms;
                RealPrimitiveWork projection(context(), &work);
                // Project against the source domain, then validate the combined premises once.
                for (const auto &domain : domains) {
                    const auto &premise = domain.first;
                    if (premise.truth && premise.property == Property::Nonzero && !premise.scope) {
                        const bool certified = [&] {
                            const auto defined = take(semantics::query(domain.second, Property::Defined, context()));
                            if (defined.verdict() != Verdict::Proven || !defined.conditions().empty()) return false;
                            const auto truth = take(semantics::query(domain.second, Property::Truth, context()));
                            if (truth.verdict() == Verdict::Disproven && truth.conditions().empty()) return true;
                            const std::vector<semantics::Condition> selected{{domain.second, Property::Truth}};
                            detail::AssumptionScope region(context(), selected);
                            auto entry = std::find_if(norms.begin(), norms.end(), [&](const auto &old) {
                                step();
                                return same_structure(old.first, domain.second);
                            });
                            if (entry == norms.end()) {
                                take(execution_.terms(norms.size() + 1));
                                norms.emplace_back(domain.second, std::vector<Expression>{});
                                entry = norms.end() - 1;
                            }
                            return certify_radical_nonzero(work, premise.subject, variable, &entry->second);
                        }();
                        if (certified) continue;
                    }
                    projection.append_guarded(domain.first, domain.second);
                    for (auto &condition : projection.conditions_) {
                        if (contains_condition(work.conditions_, condition, execution_) ||
                            contains_condition(pending, condition, execution_)) continue;
                        take(execution_.terms(work.conditions_.size() + pending.size() + 1));
                        pending.push_back(std::move(condition));
                    }
                    projection.conditions_.clear();
                }
                if (pending.empty()) return;
                {
                    detail::AssumptionScope scope(context(), pending);
                    semantics::detail::ScopedFacts facts(context());
                }
                work.conditions_.reserve(work.conditions_.size() + pending.size());
                for (auto &condition : pending) work.conditions_.push_back(std::move(condition));
            };
            const auto branch = [&](const Expression &value, const Expression &selected,
                                    const std::vector<semantics::Condition> &premises) {
                RealPrimitiveWork trial(context(), &work);
                {
                    detail::AssumptionScope outer(context(), work.conditions());
                    detail::AssumptionScope scope(context(), premises);
                    // Dependent guards can select an empty parameter region.
                    std::optional<semantics::detail::ScopedFacts> facts;
                    try {
                        facts.emplace(context());
                    } catch (const Failure &failure) {
                        if (failure.code == ErrorCode::ConflictingRules) return true;
                        throw;
                    }
                    // Branch selection stays structural until a complete leaf is validated.
                    const auto replace = [&](const auto &visit, const Expression &part) -> Expression {
                        detail::Recursion recursion(work.execution());
                        if (!recursion) throw recursion.error();
                        work.step();
                        if (same_structure(part, *choice)) return value;
                        const auto count = part.child_count();
                        if (!count || part.binding_scope()) return part;
                        if (count <= 2) {
                            const auto left = take(part.child(0));
                            auto first = visit(visit, left);
                            if (count == 1)
                                return same_structure(first, left) ? part : take(detail::rebuild_structure(
                                    part, detail::Children(std::move(first)), work.execution()));
                            const auto right = take(part.child(1));
                            auto second = visit(visit, right);
                            if (same_structure(first, left) && same_structure(second, right)) return part;
                            return take(detail::rebuild_structure(part,
                                detail::Children(std::move(first), std::move(second)), work.execution()));
                        }
                        std::vector<Expression> children;
                        for (std::size_t i = 0; i < count; ++i) {
                            const auto child = take(part.child(i));
                            auto mapped = visit(visit, child);
                            if (children.empty() && !same_structure(child, mapped)) {
                                take(work.execution().terms(count));
                                children.reserve(count);
                                for (std::size_t j = 0; j < i; ++j) children.push_back(take(part.child(j)));
                                children.push_back(std::move(mapped));
                            } else if (!children.empty()) children.push_back(std::move(mapped));
                        }
                        return children.empty() ? part : take(detail::rebuild_structure(
                            part, detail::Children(std::move(children)), work.execution()));
                    };
                    const auto a = replace(replace, primitive);
                    const auto r = replace(replace, remainder);
                    const auto f = replace(replace, input);
                    auto selected_region = region;
                    selected_region.insert(selected_region.end(), premises.begin(), premises.end());
                    if (!self(self, trial, a, r, f, selected_region)) return false;
                }
                for (const auto &condition : trial.conditions()) {
                    take(work.execution().terms(domains.size() + 1));
                    domains.emplace_back(condition, selected);
                }
                return true;
            };
            for (std::size_t i = 0; i + 1 < choice->child_count(); i += 2) {
                const auto test = take(choice->child(i + 1));
                RealPrimitiveWork predicate(context(), &work);
                Verdict truth;
                {
                    detail::AssumptionScope scope(context(), path);
                    semantics::detail::ScopedFacts facts(context());
                    predicate.require(test, Property::Defined);
                    const auto proof = take(semantics::query(test, Property::Truth, context()));
                    truth = proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
                }
                for (const auto &condition : predicate.conditions()) work.append_guarded(condition, guard);
                if (truth != Verdict::Disproven) {
                    auto selected_path = path;
                    selected_path.push_back({test, Property::Truth});
                    if (!branch(take(choice->child(i)),
                            take(relations::logical_and(guard, test, context())), selected_path)) return false;
                    if (truth == Verdict::Proven) {
                        publish();
                        return true;
                    }
                }
                path.push_back({test, Property::Truth, false});
                guard = take(relations::logical_and(guard, take(relations::logical_not(test, context())), context()));
            }
            if (choice->child_count() % 2) {
                if (!branch(take(choice->child(choice->child_count() - 1)), guard, path)) return false;
            } else {
                work.append({take(relations::logical_not(guard, context())), Property::Truth});
            }
            publish();
            return true;
        }
        std::vector<semantics::Condition> canonical_facts;
        {
            semantics::detail::ScopedFacts declared(context());
            const auto *facts = declared.facts();
            const bool zero_stratum = facts && std::any_of(facts->begin(), facts->end(), [&](const auto &fact) {
                work.step();
                return !fact.scope && !detail::number(fact.subject) &&
                    ((fact.property == Property::Zero && fact.truth) ||
                     (fact.property == Property::Nonzero && !fact.truth));
            });
            if (zero_stratum) for (const auto &fact : *facts) {
                work.step();
                if (fact.scope || fact.property != Property::Nonzero || !fact.truth ||
                    fact.subject.precision() || detail::number(fact.subject)) continue;
                RealPrimitiveWork reduction(context(), &work);
                auto normalized = reduction.primitive_normal(fact.subject, true);
                if (same_structure(normalized, fact.subject)) continue;
                bool justified = true;
                for (const auto &condition : reduction.conditions()) {
                    const auto proof = take(semantics::query(condition, context()));
                    if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) {
                        justified = false;
                        break;
                    }
                }
                if (!justified) continue;
                if (const auto *number = detail::number(normalized)) {
                    if (number->is_zero()) return true;
                    continue;
                }
                take(work.execution().terms(canonical_facts.size() + 1));
                canonical_facts.push_back({std::move(normalized), Property::Nonzero});
            }
        }
        detail::AssumptionScope canonical(context(), canonical_facts);
        // Selected leaves keep realness and source holes on their own region.
        {
            semantics::detail::ScopedFacts facts(context());
            work.input(primitive);
            if (!source_checked || detail::ExpressionAccess::get(input) != detail::ExpressionAccess::get(source))
                work.input(input);
        }
        std::vector<Expression> boundaries;
        const auto collect = [&](const auto &visit, const Expression &predicate) -> bool {
            if (!work.depends(predicate, variable)) return true;
            if (predicate.kind() == Kind::Relation) {
                const auto boundary = work.arithmetic(Kind::Subtract,
                    take(predicate.child(0)), take(predicate.child(1)));
                if (!work.depends(boundary, variable)) return true;
                for (const auto &old : boundaries)
                    if (take(detail::structural_equal(old, boundary, execution_))) return true;
                take(execution_.terms(boundaries.size() + 1));
                boundaries.push_back(boundary);
                return true;
            }
            if (predicate.kind() == Kind::LogicalNot)
                return visit(visit, take(predicate.child(0)));
            if (predicate.kind() == Kind::LogicalAnd || predicate.kind() == Kind::LogicalOr ||
                predicate.kind() == Kind::LogicalImplies)
                return visit(visit, take(predicate.child(0))) && visit(visit, take(predicate.child(1)));
            return false;
        };
        for (const auto &fact : region)
            if (!collect(collect, fact.subject)) return false;
        bool isolated = false;
        std::vector<Expression> joined;
        for (const auto &boundary : boundaries) {
            detail::AssumptionScope scope(context(), work.conditions());
            const auto zero = take(semantics::query(boundary, Property::Zero, context()));
            if (zero.verdict() == Verdict::Proven && zero.conditions().empty() &&
                work.primitive_zeros(boundary, variable)) isolated = true;
            if (work.primitive_removable({boundary, Property::Nonzero},
                    parts.primitive, target(), variable, source_neighborhood()))
                joined.push_back(boundary);
            else
                work.append({boundary, Property::Nonzero});
        }
        if (isolated) return true;
        RealPrimitiveWork differential(context(), &work);
        {
            detail::AssumptionScope scope(context(), work.conditions());
            // A fixed source region shares its closure across derivative checks.
            semantics::detail::ScopedFacts facts(context());
            const auto derivative = differential.differentiate(primitive, variable);
            const auto derivative_conditions = differential.conditions();
            detail::AssumptionScope derivative_scope(context(), derivative_conditions);
            semantics::detail::ScopedFacts derivative_facts(context());
            if (!differential.primitive_identity(
                    differential.arithmetic(Kind::Add, derivative, remainder), input)) return false;
        }
        for (const auto &condition : differential.conditions()) {
            const bool covered = [&] {
                detail::AssumptionScope domain_scope(context(), work.conditions());
                semantics::detail::ScopedFacts domain_facts(context());
                const auto proof = take(semantics::query(condition, context()));
                if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return true;
                for (const auto &boundary : joined)
                    if (condition.truth && condition.property == Property::Nonzero &&
                        take(detail::structural_equal(condition.subject, boundary, execution_))) return true;
                if (!condition.scope && condition.truth && condition.property == Property::Nonzero &&
                    certify_radical_nonzero(work, condition.subject, variable)) return true;
                const auto &source_facts = source_neighborhood();
                // Continuity extends the identity across isolated source-regular points.
                return work.primitive_removable(condition, parts.primitive, target(), variable, source_facts);
            }();
            if (!covered) work.append(condition);
        }
        return true;
    };
    return certify(certify, *this, parts.primitive, parts.remainder, source, {});
}

Expression RealPrimitiveWork::direct_primitive(const Expression &value, const Expression &variable) {
    detail::AssumptionScope scope(context(), conditions_);
    RealPrimitiveWork trial(context(), this);
    trial.allow_parts_ = false;
    auto primitive = trial.primitive(value, variable);
    for (const auto &condition : trial.conditions()) append(condition);
    return primitive;
}

PrimitiveParts RealPrimitiveWork::primitive_parts(const Expression &value, const Expression &variable) {
    LMCAS_PROFILE_SCOPE(Primitive);
#ifdef LMCAS_KERNEL_PROFILE
    LMCAS_PROFILE_STRATEGY(PrimitiveParts, *this, value, variable, allow_parts_);
    const auto integrate = [&]() -> PrimitiveParts {
#endif
    this->variable(variable);
    take(detail::measure(value, execution_));
    if (auto parts = whole_primitive(value, variable)) return std::move(*parts);
    if (!value.precision() && !value.quantity() && (value.kind() == Kind::Divide || value.kind() == Kind::Power)) {
        detail::AssumptionScope scope(context(), conditions_);
        RealPrimitiveWork chart(context(), this);
        std::optional<Expression> primitive;
        try {
            primitive = chart.reciprocal_primitive(value, variable);
        } catch (const Unsupported &) {
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
        if (primitive) {
            for (const auto &condition : chart.conditions()) append(condition);
            return {std::move(*primitive), zero_, true, PrimitiveForm::Preserve};
        }
    }
    domain(value);
    const auto declared = conditions_;
    detail::AssumptionScope scope(context(), declared);
    semantics::detail::ScopedFacts facts(context());
    RealPrimitiveWork trial(context(), this);
    auto parts = trial.integrate_parts(value, variable);
    if (parts.certified) {
        for (const auto &condition : trial.conditions()) append(condition);
        return parts;
    }
    const auto zero = PrimitiveParts::zero;
    if (!zero(parts.primitive) && !zero(parts.remainder)) {
        auto previous = value;
        const auto advance = [&](bool allow_parts) {
            RealPrimitiveWork tail(context(), &trial);
            tail.allow_parts_ = allow_parts;
            auto next = [&] {
                detail::AssumptionScope premises(context(), trial.conditions());
                const auto remainder = tail.primitive_normal(parts.remainder);
                tail.input(remainder);
                return tail.integrate_parts(remainder, variable);
            }();
            if (zero(next.primitive)) return false;
            for (const auto &condition : tail.conditions()) trial.append(condition);
            parts.primitive = trial.arithmetic(Kind::Add, parts.primitive, next.primitive);
            parts.remainder = std::move(next.remainder);
            return true;
        };
        while (!zero(parts.remainder)) {
            step();
            advance(false);
            if (zero(parts.remainder) || !allow_parts_ ||
                !parts_descends(trial, previous, parts.remainder, variable)) break;
            previous = parts.remainder;
            if (!advance(true)) break;
        }
    }
    const auto algebraic = [&]() -> PrimitiveParts {
        RealPrimitiveWork extension(context(), this);
        if (auto result = algebraic_integral(extension, value, variable, IntegralGoal::Primitive)) {
            for (const auto &condition : extension.conditions()) append(condition);
            return std::get<PrimitiveParts>(std::move(*result));
        }
        return {zero_, value};
    };
    if (parts.stalled()) return algebraic();
    if (!zero(parts.primitive)) {
        RealPrimitiveWork clean(context(), this);
        bool certified = false;
        try {
            certified = clean.primitive_certificate(parts, value, variable, true);
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
        if (certified) {
            for (const auto &condition : clean.conditions()) append(condition);
            return parts;
        }
        if (trial.conditions().empty() || !trial.primitive_certificate(parts, value, variable, true))
            return algebraic();
    }
    for (const auto &condition : trial.conditions()) append(condition);
    return parts;
#ifdef LMCAS_KERNEL_PROFILE
    };
    auto result = integrate();
    lmcas_profile_strategy.result(detail::profile::Event::PrimitivePartsHit, result);
    return result;
#endif
}

Expression RealPrimitiveWork::primitive(const Expression &value, const Expression &variable) {
    auto parts = primitive_parts(value, variable);
    const auto *remainder = detail::number(parts.remainder);
    if (!remainder || !remainder->is_zero()) throw Unsupported{};
    return std::move(parts.primitive);
}

} // namespace lmcas::calculus::primitive_detail
