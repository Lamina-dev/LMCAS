#include "tasks_internal.hpp"
#include <lmcas/inequalities.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>

namespace lmcas::semantics::detail {
namespace {
using lmcas::detail::Execution;
using Kind = ExpressionKind;

bool unrounded(const Expression &value, Execution &execution) {
    lmcas::detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (value.precision() != 0) return false;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!unrounded(take(value.child(i)), execution)) return false;
    return true;
}

class Properties {
public:
    explicit Properties(Context &context) : execution_(context) {}

    Verdict infer(const Expression &value, Property property) {
        lmcas::detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        auto result = intrinsic(value, property);
        each_fact(execution_, [&](const Condition &fact) {
            if (fact.scope) return;
            if (!take(lmcas::detail::structural_equal(value, fact.subject, execution_))) return;
            Verdict declared = Verdict::Undetermined;
            if (fact.property == property) declared = verdict(fact.truth);
            if ((property == Property::Even && fact.property == Property::Odd) ||
                (property == Property::Odd && fact.property == Property::Even)) {
                if (fact.truth || is(value, Property::Integer)) declared = verdict(!fact.truth);
            }
            if ((property == Property::Bounded && fact.property == Property::Unbounded) ||
                (property == Property::Unbounded && fact.property == Property::Bounded))
                declared = verdict(!fact.truth);
            if (property == Property::Algebraic) {
                if (fact.property == Property::Transcendental &&
                    (fact.truth || is(value, Property::Finite))) declared = verdict(!fact.truth);
                if (fact.truth && (fact.property == Property::Rational || fact.property == Property::Integer ||
                    fact.property == Property::Natural || fact.property == Property::PositiveInteger ||
                    fact.property == Property::Zero)) declared = Verdict::Proven;
            } else if (property == Property::Transcendental) {
                if (fact.property == Property::Algebraic &&
                    (fact.truth || is(value, Property::Finite))) declared = verdict(!fact.truth);
                if (fact.truth && (fact.property == Property::Rational || fact.property == Property::Integer ||
                    fact.property == Property::Natural || fact.property == Property::PositiveInteger ||
                    fact.property == Property::Zero)) declared = Verdict::Disproven;
            } else if (property == Property::Rational) {
                if (fact.truth && (fact.property == Property::Integer || fact.property == Property::Natural ||
                    fact.property == Property::PositiveInteger || fact.property == Property::Zero)) declared = Verdict::Proven;
                if ((fact.property == Property::Algebraic && !fact.truth) ||
                    (fact.property == Property::Transcendental && fact.truth)) declared = Verdict::Disproven;
            } else if (property == Property::PositiveSemidefinite &&
                       fact.property == Property::PositiveDefinite && fact.truth) declared = Verdict::Proven;
            else if (property == Property::PositiveDefinite &&
                     fact.property == Property::PositiveSemidefinite && !fact.truth) declared = Verdict::Disproven;
            result = merge(result, declared);
        });
        return result;
    }
private:
    Context &context() { return execution_.context(); }
    Verdict query(const Expression &value, Property property) {
        if (property != Property::Defined && property != Property::Finite)
            return take(semantics::query(value, property, context())).verdict();
        take(execution_.step());
        const auto *node = lmcas::detail::ExpressionAccess::get(value);
        for (const auto &old : preconditions_)
            if (old.property == property && lmcas::detail::ExpressionAccess::get(old.value) == node)
                return old.result;
        const auto result = take(semantics::query(value, property, context())).verdict();
        take(execution_.terms(preconditions_.size() + 1));
        preconditions_.push_back({value, property, result});
        return result;
    }
    bool is(const Expression &value, Property property) { return query(value, property) == Verdict::Proven; }
    bool number_is(const Expression &value, std::int64_t number) {
        if (!value.number_properties()) return false;
        return take(numeric_compare(value, take(integer(number, context())), context())) == 0;
    }
    Verdict intrinsic(const Expression &value, Property property) {
        if (property == Property::Continuous || property == Property::Differentiable ||
            property == Property::Increasing || property == Property::Decreasing ||
            property == Property::Nondecreasing || property == Property::Nonincreasing)
            throw Failure{ErrorCode::InvalidArgument, "functional property requires a coordinate and interval"};
        if (property == Property::Unbounded) return opposite(infer(value, Property::Bounded));
        if (property == Property::Bounded) {
            if (!value.shape()) return Verdict::Undetermined;
            if (value.shape()->kind != ShapeKind::Scalar)
                throw Failure{ErrorCode::InvalidArgument, "boundedness requires a scalar expression"};
            const auto domain = query(value, Property::Defined);
            if (domain == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "boundedness of an undefined expression"};
            if (domain != Verdict::Proven) return Verdict::Undetermined;
            if (value.number_properties()) return verdict(value.number_properties()->finite);
            if (!unrounded(value, execution_)) return Verdict::Undetermined;
            if (value.kind() == Kind::Negate) return infer(take(value.child(0)), property);
            if (value.kind() == Kind::Add || value.kind() == Kind::Subtract || value.kind() == Kind::Multiply) {
                if (infer(take(value.child(0)), property) == Verdict::Proven &&
                    infer(take(value.child(1)), property) == Verdict::Proven) return Verdict::Proven;
            }
            if (value.kind() == Kind::Power) {
                const auto exponent = take(value.child(1));
                const auto number = lmcas::detail::number(exponent);
                if (number && number->is_integer() && number->is_finite() && !number->is_negative()) {
                    if (number->is_zero()) return Verdict::Proven;
                    if (infer(take(value.child(0)), property) == Verdict::Proven) return Verdict::Proven;
                }
            }
            if (value.function() && value.child_count() == 1 &&
                (*value.function() == Function::Sin || *value.function() == Function::Cos ||
                 *value.function() == Function::Atan) && is(take(value.child(0)), Property::Real))
                return Verdict::Proven;
            return Verdict::Undetermined;
        }
        if (property == Property::Even || property == Property::Odd) {
            const auto integral = query(value, Property::Integer);
            if (integral == Verdict::Disproven) return Verdict::Disproven;
            if (integral != Verdict::Proven) return Verdict::Undetermined;
            if (const auto number = lmcas::detail::number(value)) {
                const bool even = number->is_zero() || take(number->trailing_zeros(execution_)) != 0;
                return verdict(even == (property == Property::Even));
            }
            if (!unrounded(value, execution_)) return Verdict::Undetermined;
            if (value.kind() == Kind::Negate) return infer(take(value.child(0)), property);
            if (value.kind() == Kind::Add || value.kind() == Kind::Subtract || value.kind() == Kind::Multiply) {
                const auto a = take(value.child(0)), b = take(value.child(1));
                const auto ae = infer(a, Property::Even), be = infer(b, Property::Even);
                const auto ao = infer(a, Property::Odd), bo = infer(b, Property::Odd);
                if (value.kind() == Kind::Multiply) {
                    if (ae == Verdict::Proven || be == Verdict::Proven) return verdict(property == Property::Even);
                    if (ao == Verdict::Proven && bo == Verdict::Proven) return verdict(property == Property::Odd);
                } else {
                    if ((ae == Verdict::Proven && be == Verdict::Proven) ||
                        (ao == Verdict::Proven && bo == Verdict::Proven)) return verdict(property == Property::Even);
                    if ((ae == Verdict::Proven && bo == Verdict::Proven) ||
                        (ao == Verdict::Proven && be == Verdict::Proven)) return verdict(property == Property::Odd);
                }
            }
            return Verdict::Undetermined;
        }
        if (property == Property::PositiveDefinite || property == Property::PositiveSemidefinite ||
            property == Property::NegativeDefinite || property == Property::NegativeSemidefinite ||
            property == Property::Indefinite) {
            if (!value.shape()) return Verdict::Undetermined;
            if (value.shape()->kind != ShapeKind::Matrix)
                throw Failure{ErrorCode::InvalidArgument, "definiteness requires a matrix"};
            if (value.shape()->rows != value.shape()->cols) return Verdict::Disproven;
            if (value.kind() != Kind::Matrix) {
                const auto reduced = take(semantics::simplify(value, context()));
                if (reduced.expression().kind() != Kind::Matrix || !reduced.conditions().empty())
                    return Verdict::Undetermined;
                return intrinsic(reduced.expression(), property);
            }
            if (value.shape()->rows == 0) return Verdict::Undetermined;
            bool real = true, unresolved = false;
            for (std::size_t i = 0; i < value.child_count(); ++i) {
                const auto entry = take(value.child(i));
                const auto finite = query(entry, Property::Finite);
                if (finite == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "definiteness requires finite entries"};
                unresolved = unresolved || finite == Verdict::Undetermined;
                real = real && is(entry, Property::Real);
            }
            if (unresolved) return Verdict::Undetermined;
            const auto n = value.shape()->rows;
            for (std::size_t row = 0; row < n; ++row)
                for (std::size_t col = row; col < n; ++col) {
                    take(execution_.step());
                    const auto a = take(value.child(row * n + col));
                    auto b = take(value.child(col * n + row));
                    if (!real) b = take(apply(Function::Conjugate, b, context()));
                    const auto equality = take(relations::relation(RelationOp::Equal, a, b, context()));
                    const auto proof = take(relations::truth(equality, context()));
                    if (proof.verdict() == Verdict::Disproven) return Verdict::Disproven;
                    if (proof.verdict() == Verdict::Undetermined) unresolved = true;
                }
            if (unresolved) return Verdict::Undetermined;
            auto form = value;
            if (!real) {
                // Hermitian inertia equals that of [Re A, -Im A; Im A, Re A].
                // Rounded eigenvalues are not sign certificates.
                if (value.child_count() > execution_.limits().max_expansion_terms / 4)
                    throw Failure{ErrorCode::ResourceLimit, "Hermitian form exceeds the term budget"};
                const auto width = 2 * n;
                std::vector<Expression> entries(width * width, take(integer(0, context())));
                for (std::size_t row = 0; row < n; ++row)
                    for (std::size_t col = 0; col < n; ++col) {
                        take(execution_.step());
                        const auto entry = take(value.child(row * n + col));
                        const auto re = take(apply(Function::RealPart, entry, context()));
                        const auto im = take(apply(Function::ImagPart, entry, context()));
                        entries[row * width + col] = re;
                        entries[row * width + n + col] = take(negate(im, context()));
                        entries[(row + n) * width + col] = im;
                        entries[(row + n) * width + n + col] = re;
                    }
                form = take(matrix(width, width, std::move(entries), context()));
            }
            auto result = linear_algebra::classify_quadratic_form(form, context());
            if (!result) throw result.error();
            if (!result.value()) return Verdict::Undetermined;
            using Classification = linear_algebra::QuadraticClassification;
            switch (property) {
            case Property::PositiveDefinite: return verdict(*result.value() == Classification::PositiveDefinite);
            case Property::PositiveSemidefinite: return verdict(*result.value() == Classification::PositiveDefinite ||
                *result.value() == Classification::PositiveSemidefinite);
            case Property::NegativeDefinite: return verdict(*result.value() == Classification::NegativeDefinite);
            case Property::NegativeSemidefinite:
                if (*result.value() == Classification::NegativeDefinite ||
                    *result.value() == Classification::NegativeSemidefinite) return Verdict::Proven;
                if (*result.value() == Classification::PositiveSemidefinite) {
                    bool unresolved = false;
                    for (std::size_t i = 0; i < value.child_count(); ++i) {
                        const auto zero = query(take(value.child(i)), Property::Zero);
                        if (zero == Verdict::Disproven) return Verdict::Disproven;
                        unresolved = unresolved || zero == Verdict::Undetermined;
                    }
                    return unresolved ? Verdict::Undetermined : Verdict::Proven;
                }
                return Verdict::Disproven;
            case Property::Indefinite: return verdict(*result.value() == Classification::Indefinite);
            default: break;
            }
            return Verdict::Undetermined;
        }
        if (!value.shape()) return Verdict::Undetermined;
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "scalar property requires a scalar expression"};
        const auto domain = query(value, Property::Defined);
        if (domain == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "property of an undefined expression"};
        if (domain == Verdict::Undetermined) return Verdict::Undetermined;
        if (query(value, Property::Finite) == Verdict::Disproven) return Verdict::Disproven;
        if (property == Property::Transcendental) return opposite(infer(value, Property::Algebraic));
        if (property == Property::Rational) {
            const auto known = take(rational_value(value, context()));
            if (known.verdict() != Verdict::Undetermined) return known.verdict();
        } else {
            if (value.number_properties() || value.kind() == Kind::AlgebraicRoot || is(value, Property::Integer))
                return Verdict::Proven;
        }
        const auto algebraic = [&](const Expression &child) { return infer(child, Property::Algebraic); };
        const auto belongs = [&](const Expression &child) { return infer(child, property); };
        if (value.kind() == Kind::Negate) return belongs(take(value.child(0)));
        if (value.kind() == Kind::Complex) {
            const auto real = take(value.child(0)), imag = take(value.child(1));
            if (property == Property::Rational)
                return is(imag, Property::Zero) ? belongs(real) :
                    is(imag, Property::Nonzero) ? Verdict::Disproven : Verdict::Undetermined;
            const auto a = algebraic(real), b = algebraic(imag);
            if (a == Verdict::Proven && b == Verdict::Proven) return Verdict::Proven;
            if (a == Verdict::Disproven || b == Verdict::Disproven) return Verdict::Disproven;
        }
        if (value.kind() >= Kind::Add && value.kind() <= Kind::Divide) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            const auto a = belongs(left), b = belongs(right);
            if (a == Verdict::Proven && b == Verdict::Proven) return Verdict::Proven;
            if ((a == Verdict::Disproven && b == Verdict::Proven) ||
                (b == Verdict::Disproven && a == Verdict::Proven)) {
                if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) return Verdict::Disproven;
                const auto &known = a == Verdict::Proven ? left : right;
                if (is(known, Property::Nonzero)) return Verdict::Disproven;
            }
        }
        if (value.kind() == Kind::Power) {
            const auto base = take(value.child(0)), exponent = take(value.child(1));
            const auto a = belongs(base);
            if (a == Verdict::Proven && is(exponent, property == Property::Rational ? Property::Integer : Property::Rational))
                return Verdict::Proven;
            if (property == Property::Algebraic && a == Verdict::Disproven &&
                is(exponent, Property::Rational) && is(exponent, Property::Nonzero)) return Verdict::Disproven;
        }
        if (value.function() && value.child_count() == 1) {
            const auto argument = take(value.child(0));
            const auto function = *value.function();
            if (function == Function::Abs || function == Function::Conjugate ||
                function == Function::RealPart || function == Function::ImagPart) {
                if (belongs(argument) == Verdict::Proven) return Verdict::Proven;
            }
            if (property == Property::Algebraic) {
                if (function == Function::Sqrt && algebraic(argument) == Verdict::Proven) return Verdict::Proven;
                if ((function == Function::Exp || function == Function::Sin || function == Function::Cos) &&
                    algebraic(argument) == Verdict::Proven && is(argument, Property::Nonzero)) return Verdict::Disproven;
                if ((function == Function::Ln || function == Function::Asin || function == Function::Acos ||
                     function == Function::Atan) && algebraic(argument) == Verdict::Proven &&
                    is(value, Property::Nonzero)) return Verdict::Disproven;
                if ((function == Function::Acos && number_is(argument, -1)) ||
                    (function == Function::Exp && number_is(argument, 1))) return Verdict::Disproven;
            }
        }
        if (property == Property::Rational && infer(value, Property::Algebraic) == Verdict::Disproven)
            return Verdict::Disproven;
        return Verdict::Undetermined;
    }
    Execution execution_;
    struct Precondition {
        Expression value;
        Property property;
        Verdict result;
    };
    // Rational's algebraic fallback revisits these facts in the same immutable query.
    std::vector<Precondition> preconditions_;
};
} // namespace

bool extended_property(Property property) noexcept {
    return property == Property::Rational || property == Property::Algebraic ||
        property == Property::Transcendental || property == Property::PositiveDefinite ||
        property == Property::PositiveSemidefinite || property == Property::Truth || property == Property::Periodic ||
        (property >= Property::Even && property <= Property::Indefinite);
}

Outcome<Proof> query_extended(const Expression &value, Property property, Context &context) {
    return checked([&]() -> Outcome<Proof> {
        if (property == Property::Truth) return relations::truth(value, context);
        if (property == Property::Periodic) {
            auto declaration = take(period_declaration(value, context));
            lmcas::detail::Execution execution(context);
            auto result = Verdict::Undetermined;
            each_fact(execution, [&](const Condition &fact) {
                if (fact.property != Property::Periodic) return;
                if (take(lmcas::detail::structural_equal(value, fact.subject, execution))) {
                    result = merge(result, verdict(fact.truth));
                    return;
                }
                const auto source = take(period_declaration(fact.subject, context));
                if (!same_structure(*source.application.symbolic_function(), *declaration.application.symbolic_function())) return;
                if (!same_structure(source.coordinate, declaration.coordinate) &&
                    (take(lmcas::detail::occurs_free(source.application, declaration.coordinate, execution)) ||
                     take(lmcas::detail::occurs_free(source.shift, declaration.coordinate, execution)))) return;
                const auto renamed = take(substitute(source.application,
                    take(rule(source.coordinate, declaration.coordinate, context)), context));
                if (!take(lmcas::detail::structural_equal(renamed, declaration.application, execution))) return;
                auto same = take(equivalent(source.shift, declaration.shift, context));
                if (same.verdict() != Verdict::Proven || !same.conditions().empty())
                    same = take(equivalent(source.shift, take(negate(declaration.shift, context)), context));
                if (same.verdict() != Verdict::Proven || !same.conditions().empty()) return;
                result = merge(result, verdict(fact.truth));
                take(execution.terms(declaration.conditions.size() + source.conditions.size()));
                declaration.conditions.insert(declaration.conditions.end(), source.conditions.begin(), source.conditions.end());
            });
            return SemanticAccess::proof(result, std::move(declaration.conditions));
        }
        return SemanticAccess::proof(Properties(context).infer(value, property));
    });
}

bool functional_property(Property property) noexcept {
    return property >= Property::Continuous && property <= Property::Nonincreasing;
}

bool same_scope(const Condition &left, const Condition &right) noexcept {
    if (bool(left.scope) != bool(right.scope)) return false;
    return !left.scope || (same_structure(left.scope->variable, right.scope->variable) &&
        same_structure(left.scope->interval, right.scope->interval));
}

Outcome<bool> condition_occurs_free(const Condition &condition, const Expression &variable,
                                    Execution &execution) {
    return checked([&]() -> Outcome<bool> {
        take(execution.step());
        if (!variable || variable.kind() != Kind::Symbol)
            return Failure{ErrorCode::InvalidArgument, "free-variable query requires a symbol"};
        if (condition.scope) {
            if (take(lmcas::detail::occurs_free(condition.scope->interval, variable, execution))) return true;
            if (take(lmcas::detail::structural_equal(condition.scope->variable, variable, execution))) return false;
        } else if (condition.property == Property::Periodic) {
            const auto coordinate = take(period_coordinate(condition.subject, execution.context()));
            if (take(lmcas::detail::structural_equal(coordinate, variable, execution))) return false;
        }
        return take(lmcas::detail::occurs_free(condition.subject, variable, execution));
    });
}

Outcome<std::vector<Expression>> condition_free_variables(const Condition &condition, Execution &execution) {
    return checked([&]() -> Outcome<std::vector<Expression>> {
        auto result = take(lmcas::free_variables(condition.subject, execution.context()));
        std::optional<Expression> coordinate;
        if (condition.scope) coordinate = condition.scope->variable;
        else if (condition.property == Property::Periodic)
            coordinate = take(period_coordinate(condition.subject, execution.context()));
        if (coordinate)
            for (auto it = result.begin(); it != result.end(); ++it)
                if (take(lmcas::detail::structural_equal(*it, *coordinate, execution))) {
                    result.erase(it);
                    break;
                }
        if (condition.scope) {
            const auto endpoints = take(lmcas::free_variables(condition.scope->interval, execution.context()));
            for (const auto &variable : endpoints) {
                bool found = false;
                for (const auto &existing : result)
                    if (take(lmcas::detail::structural_equal(existing, variable, execution))) {
                        found = true;
                        break;
                    }
                if (!found) {
                    take(execution.terms(result.size() + 1));
                    result.push_back(variable);
                }
            }
        }
        return result;
    });
}

Outcome<void> measure_condition(const Condition &condition, Execution &execution, std::size_t &nodes) {
    return checked([&]() -> Outcome<void> {
        const auto measure = [&](const Expression &value) {
            take(lmcas::detail::measure(value, execution));
            const auto count = lmcas::detail::ExpressionAccess::get(value)->occurrences;
            if (count > execution.limits().max_output_nodes - nodes)
                throw Failure{ErrorCode::ResourceLimit, "semantic condition node budget exhausted"};
            take(execution.step(count));
            nodes += count;
        };
        measure(condition.subject);
        if (condition.scope) {
            measure(condition.scope->variable);
            measure(condition.scope->interval);
        }
        return {};
    });
}

Outcome<void> measure_condition(const Condition &condition, Execution &execution) {
    std::size_t nodes = 0;
    return measure_condition(condition, execution, nodes);
}

Outcome<bool> condition_equal(const Condition &left, const Condition &right,
    Execution &execution, bool compare_truth) {
    return checked([&]() -> Outcome<bool> {
        take(execution.step());
        if (left.property != right.property || (compare_truth && left.truth != right.truth) ||
            bool(left.scope) != bool(right.scope)) return false;
        if (!take(lmcas::detail::structural_equal(left.subject, right.subject, execution))) return false;
        if (!left.scope) return true;
        return take(lmcas::detail::structural_equal(left.scope->variable, right.scope->variable, execution)) &&
            take(lmcas::detail::structural_equal(left.scope->interval, right.scope->interval, execution));
    });
}

Outcome<void> validate_condition(const Condition &condition, Context &context) {
    return checked([&]() -> Outcome<void> {
        Execution execution(context);
        take(measure_condition(condition, execution));
        if (property_name(condition.property).empty())
            return Failure{ErrorCode::InvalidArgument, "invalid semantic property"};
        if (!condition.scope) {
            if (functional_property(condition.property))
                return Failure{ErrorCode::InvalidArgument, "functional property requires a coordinate and interval"};
            return {};
        }
        if (!functional_property(condition.property) &&
            condition.property != Property::Bounded && condition.property != Property::Unbounded)
            return Failure{ErrorCode::InvalidArgument, "pointwise property cannot have a functional scope"};
        const auto &scope = *condition.scope;
        if (scope.variable.kind() != Kind::Symbol || !(scope.variable.shape() == Shape{}) ||
            scope.interval.kind() != Kind::Interval ||
            !condition.subject.shape() || condition.subject.shape()->kind != ShapeKind::Scalar)
            return Failure{ErrorCode::InvalidArgument, "functional property requires a scalar body and real interval"};
        return {};
    });
}

namespace {
class FunctionalProperties {
public:
    FunctionalProperties(const FunctionalScope &scope, Context &context) : scope_(scope), execution_(context) {}
    Verdict run(const Expression &value, Property property) {
        const auto empty = take(sets::is_empty(scope_.interval, context()));
        if (empty.verdict() == Verdict::Proven && empty.conditions().empty()) return Verdict::Proven;
        if (!unrounded(value, execution_) &&
            take(lmcas::detail::occurs_free(value, scope_.variable, execution_))) return Verdict::Undetermined;
        return infer(value, property);
    }
private:
    Verdict infer(const Expression &value, Property property) {
        lmcas::detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (property == Property::Unbounded) return opposite(infer(value, Property::Bounded));
        const bool regular = property == Property::Continuous || property == Property::Differentiable;
        const bool bounded = property == Property::Bounded;
        const bool constant = !take(lmcas::detail::occurs_free(value, scope_.variable, execution_));
        if (constant) {
            const auto finite = take(semantics::query(value, Property::Finite, context()));
            if (finite.verdict() != Verdict::Proven || !finite.conditions().empty()) return Verdict::Undetermined;
            if (!regular && !bounded) {
                const auto real = take(semantics::query(value, Property::Real, context()));
                if (!real.conditions().empty()) return Verdict::Undetermined;
                if (real.verdict() != Verdict::Proven) return real.verdict();
            }
            if (regular || bounded || property == Property::Nondecreasing || property == Property::Nonincreasing)
                return Verdict::Proven;
            return degenerate_only();
        }
        if (same_structure(value, scope_.variable)) {
            if (regular) return Verdict::Proven;
            if (bounded) {
                const auto a = take(scope_.interval.child(0)), b = take(scope_.interval.child(1));
                const auto x = take(semantics::query(a, Property::Finite, context()));
                const auto y = take(semantics::query(b, Property::Finite, context()));
                if (!x.conditions().empty() || !y.conditions().empty()) return Verdict::Undetermined;
                if (x.verdict() == Verdict::Proven && y.verdict() == Verdict::Proven) return Verdict::Proven;
                if (nondegenerate() && (x.verdict() == Verdict::Disproven || y.verdict() == Verdict::Disproven))
                    return Verdict::Disproven;
                return Verdict::Undetermined;
            }
            if (property == Property::Increasing || property == Property::Nondecreasing) return Verdict::Proven;
            return degenerate_only();
        }
        if (value.kind() == Kind::Negate) return infer(take(value.child(0)), reverse(property));
        if (!regular && !bounded && value.kind() == Kind::Multiply) {
            const auto a = take(value.child(0)), b = take(value.child(1));
            const Expression *coefficient = &a, *body = &b;
            const bool a_depends = take(lmcas::detail::occurs_free(a, scope_.variable, execution_));
            if (a_depends) {
                coefficient = &b;
                body = &a;
            }
            if (!a_depends || !take(lmcas::detail::occurs_free(b, scope_.variable, execution_))) {
                const auto finite = take(semantics::query(*coefficient, Property::Finite, context()));
                if (finite.verdict() == Verdict::Proven && finite.conditions().empty()) {
                    const auto negative = take(semantics::query(*coefficient, Property::Negative, context()));
                    if (negative.verdict() == Verdict::Proven && negative.conditions().empty())
                        return infer(*body, reverse(property));
                    const auto positive = take(semantics::query(*coefficient, Property::Positive, context()));
                    if (positive.verdict() == Verdict::Proven && positive.conditions().empty()) return infer(*body, property);
                }
            }
        }
        if ((regular || bounded) && (value.kind() == Kind::Add || value.kind() == Kind::Subtract ||
            value.kind() == Kind::Multiply)) {
            if (infer(take(value.child(0)), property) == Verdict::Proven &&
                infer(take(value.child(1)), property) == Verdict::Proven) return Verdict::Proven;
        }
        if (regular && value.kind() == Kind::Divide) {
            const auto divisor = take(value.child(1)).number_properties();
            if (divisor && divisor->finite && !divisor->zero) return infer(take(value.child(0)), property);
        }
        if (regular && value.kind() == Kind::Power) {
            const auto exponent = take(value.child(1));
            if (!take(lmcas::detail::occurs_free(exponent, scope_.variable, execution_)) &&
                take(semantics::query(exponent, Property::PositiveInteger, context())).verdict() == Verdict::Proven &&
                infer(take(value.child(0)), property) == Verdict::Proven) return Verdict::Proven;
        }
        if (value.function() && value.child_count() == 1) {
            const auto argument = take(value.child(0));
            const auto function = *value.function();
            if (regular && (function == Function::Sqrt || function == Function::Asin || function == Function::Acos)) {
                // Rational inequalities retain poles. The real branch is continuous
                // at its endpoints, but differentiability needs the open domain.
                lmcas::detail::AssumptionScope variable(context(), scope_.variable, BindingDomain::Real);
                auto margin = argument;
                if (function != Function::Sqrt)
                    margin = take(subtract(take(integer(1, context())), take(multiply(argument, argument, context())), context()));
                const auto relation = property == Property::Continuous ?
                    solve::InequalityRelation::GreaterEqual : solve::InequalityRelation::Greater;
                const auto region = take(solve::rational_inequality(margin, scope_.variable, relation, context()));
                if (!region || !region->conditions.empty()) return Verdict::Undetermined;
                const auto covered = take(sets::subset(scope_.interval, region->intervals, context()));
                if (covered.conditions().empty() && covered.verdict() == Verdict::Proven) return Verdict::Proven;
            }
            if (regular && (function == Function::Exp || function == Function::Sin || function == Function::Cos ||
                (function == Function::Atan && same_structure(argument, scope_.variable))) &&
                infer(argument, property) == Verdict::Proven) return Verdict::Proven;
            if (same_structure(argument, scope_.variable)) {
                if (function == Function::Ln) {
                    const auto positive = take(sets::interval(take(integer(0, context())),
                        take(infinity(InfinitySign::Positive, context())), false, false, context()));
                    const auto positive_domain = take(sets::subset(scope_.interval, positive, context()));
                    if (positive_domain.verdict() != Verdict::Proven || !positive_domain.conditions().empty())
                        return Verdict::Undetermined;
                    if (regular) return Verdict::Proven;
                }
                if (!regular && !bounded &&
                    (function == Function::Exp || function == Function::Atan || function == Function::Ln)) {
                    if (property == Property::Increasing || property == Property::Nondecreasing) return Verdict::Proven;
                    return degenerate_only();
                }
                if (bounded && (function == Function::Sin || function == Function::Cos || function == Function::Atan))
                    return Verdict::Proven;
            }
        }
        return Verdict::Undetermined;
    }
private:
    Context &context() { return execution_.context(); }
    bool nondegenerate() {
        const auto relation = take(relations::relation(RelationOp::Less,
            take(scope_.interval.child(0)), take(scope_.interval.child(1)), context()));
        const auto proof = take(relations::truth(relation, context()));
        return proof.verdict() == Verdict::Proven && proof.conditions().empty();
    }
    Verdict degenerate_only() {
        if (nondegenerate()) return Verdict::Disproven;
        const auto equality = take(relations::relation(RelationOp::Equal,
            take(scope_.interval.child(0)), take(scope_.interval.child(1)), context()));
        const auto proof = take(relations::truth(equality, context()));
        return proof.verdict() == Verdict::Proven && proof.conditions().empty() ?
            Verdict::Proven : Verdict::Undetermined;
    }
    static Property reverse(Property property) {
        switch (property) {
        case Property::Increasing: return Property::Decreasing;
        case Property::Decreasing: return Property::Increasing;
        case Property::Nondecreasing: return Property::Nonincreasing;
        case Property::Nonincreasing: return Property::Nondecreasing;
        default: return property;
        }
    }
    const FunctionalScope &scope_;
    Execution execution_;
};
}

Outcome<Proof> query_condition(const Condition &condition, Context &context) {
    return checked([&]() -> Outcome<Proof> {
        if (condition.scope && condition.property == Property::Unbounded) {
            auto bounded = condition;
            bounded.property = Property::Bounded;
            bounded.truth = !condition.truth;
            return query_condition(bounded, context);
        }
        if (!condition.scope) {
            auto proof = take(semantics::query(condition.subject, condition.property, context));
            if (!condition.truth) return SemanticAccess::negated(std::move(proof));
            return proof;
        }
        take(validate_condition(condition, context));
        Execution execution(context);
        ScopedFacts frame(context);
        std::vector<Condition> conditions;
        const auto closure = *condition.scope->interval.interval_closure();
        for (std::size_t i = 0; i < 2; ++i) {
            auto endpoint = take(condition.scope->interval.child(i));
            const bool closed = i == 0 ? closure.lower_closed : closure.upper_closed;
            const auto required = closed ? Property::Real : Property::ExtendedReal;
            auto proof = take(semantics::query(endpoint, required, context));
            if (proof.verdict() == Verdict::Disproven)
                return Failure{ErrorCode::Domain, "functional interval endpoint is outside its real domain"};
            if (proof.verdict() == Verdict::Undetermined)
                conditions.push_back({std::move(endpoint), required});
            take(execution.terms(conditions.size() + proof.conditions().size()));
            for (const auto &premise : proof.conditions()) {
                bool duplicate = false;
                for (const auto &existing : conditions) {
                    take(execution.step());
                    if (semantics::same_structure(existing, premise)) { duplicate = true; break; }
                }
                if (!duplicate) conditions.push_back(premise);
            }
        }
        take(execution.terms(conditions.size()));
        auto result = FunctionalProperties(*condition.scope, context).run(condition.subject, condition.property);
        each_fact(execution, [&](const Condition &fact) {
            if (!fact.scope) return;
            auto body = fact.subject;
            if (!same_structure(fact.scope->variable, condition.scope->variable)) {
                if (take(lmcas::detail::occurs_free(body, condition.scope->variable, execution))) return;
                body = take(substitute(body, take(rule(fact.scope->variable, condition.scope->variable, context)), context));
            }
            if (!take(lmcas::detail::structural_equal(body, condition.subject, execution))) return;
            if (fact.property != condition.property) {
                const bool opposed = fact.truth &&
                    ((condition.property == Property::Increasing &&
                      (fact.property == Property::Decreasing || fact.property == Property::Nonincreasing)) ||
                     (condition.property == Property::Decreasing &&
                      (fact.property == Property::Increasing || fact.property == Property::Nondecreasing)) ||
                     (condition.property == Property::Nondecreasing && fact.property == Property::Decreasing) ||
                     (condition.property == Property::Nonincreasing && fact.property == Property::Increasing));
                if (!opposed) return;
                const auto overlap = take(sets::intersect(fact.scope->interval, condition.scope->interval, context));
                if (!overlap || overlap->kind() != Kind::IntervalUnion || overlap->child_count() != 1) return;
                const auto interval = take(overlap->child(0));
                const auto ordered = take(relations::relation(RelationOp::Less,
                    take(interval.child(0)), take(interval.child(1)), context));
                const auto proof = take(relations::truth(ordered, context));
                if (proof.verdict() == Verdict::Proven && proof.conditions().empty())
                    result = merge(result, Verdict::Disproven);
                return;
            }
            if (same_structure(fact.scope->interval, condition.scope->interval))
                result = merge(result, verdict(fact.truth));
            else {
                // Universal truths restrict; counterexamples extend, never restrict.
                auto subset = take(sets::subset(fact.truth ? condition.scope->interval : fact.scope->interval,
                    fact.truth ? fact.scope->interval : condition.scope->interval, context));
                if (subset.verdict() == Verdict::Proven && subset.conditions().empty())
                    result = merge(result, verdict(fact.truth));
            }
        });
        return SemanticAccess::proof(condition.truth ? result : opposite(result), std::move(conditions));
    });
}

namespace {
class Bounds {
public:
    explicit Bounds(Context &context) : execution_(context) {}
    std::optional<Expression> run(const Expression &value) {
        lmcas::detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!is(value, Property::Real)) return {};
        auto result = intrinsic(value);
        each_fact(execution_, [&](const Condition &fact) {
            if (fact.scope) return;
            if (fact.property == Property::Truth && fact.truth && fact.subject.kind() == Kind::Membership &&
                take(lmcas::detail::structural_equal(take(fact.subject.child(0)), value, execution_))) {
                auto set = take(fact.subject.child(1));
                if (set.kind() == Kind::Interval) narrow(result, std::move(set));
                return;
            }
            if (fact.property == Property::Truth && fact.subject.kind() == Kind::Relation) {
                auto left = take(fact.subject.child(0)), right = take(fact.subject.child(1));
                auto operation = *fact.subject.relation_op();
                if (!fact.truth) {
                    switch (operation) {
                    case RelationOp::Equal: operation = RelationOp::NotEqual; break;
                    case RelationOp::NotEqual: operation = RelationOp::Equal; break;
                    case RelationOp::Less: operation = RelationOp::GreaterEqual; break;
                    case RelationOp::LessEqual: operation = RelationOp::Greater; break;
                    case RelationOp::Greater: operation = RelationOp::LessEqual; break;
                    case RelationOp::GreaterEqual: operation = RelationOp::Less; break;
                    }
                }
                if (!take(lmcas::detail::structural_equal(left, value, execution_))) {
                    if (!take(lmcas::detail::structural_equal(right, value, execution_))) return;
                    std::swap(left, right);
                    switch (operation) {
                    case RelationOp::Less: operation = RelationOp::Greater; break;
                    case RelationOp::LessEqual: operation = RelationOp::GreaterEqual; break;
                    case RelationOp::Greater: operation = RelationOp::Less; break;
                    case RelationOp::GreaterEqual: operation = RelationOp::LessEqual; break;
                    case RelationOp::Equal: case RelationOp::NotEqual: break;
                    }
                }
                if (!is(right, Property::ExtendedReal) || same_structure(right, value)) return;
                constrain(result, operation, std::move(right));
                return;
            }
            if (!take(lmcas::detail::structural_equal(fact.subject, value, execution_))) return;
            switch (fact.property) {
            case Property::Positive: constrain(result, fact.truth ? RelationOp::Greater : RelationOp::LessEqual, integer(0)); break;
            case Property::Nonnegative: constrain(result, fact.truth ? RelationOp::GreaterEqual : RelationOp::Less, integer(0)); break;
            case Property::Negative: constrain(result, fact.truth ? RelationOp::Less : RelationOp::GreaterEqual, integer(0)); break;
            case Property::Nonpositive: constrain(result, fact.truth ? RelationOp::LessEqual : RelationOp::Greater, integer(0)); break;
            case Property::Zero: if (fact.truth) constrain(result, RelationOp::Equal, integer(0)); break;
            case Property::Nonzero: if (!fact.truth) constrain(result, RelationOp::Equal, integer(0)); break;
            case Property::Natural: if (fact.truth) constrain(result, RelationOp::GreaterEqual, integer(0)); break;
            case Property::PositiveInteger: if (fact.truth) constrain(result, RelationOp::GreaterEqual, integer(1)); break;
            default: break;
            }
        });
        return result;
    }
private:
    Context &context() { return execution_.context(); }
    Expression integer(std::int64_t value) { return take(lmcas::integer(value, context())); }
    bool is(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        return proof.verdict() == Verdict::Proven && proof.conditions().empty();
    }
    Verdict order(const Expression &a, const Expression &b, RelationOp operation = RelationOp::LessEqual) {
        const auto relation = take(relations::relation(operation, a, b, context()));
        const auto proof = take(relations::truth(relation, context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    }
    Expression interval(Expression a, Expression b, bool closed_a = true, bool closed_b = true) {
        return take(sets::interval(std::move(a), std::move(b), closed_a, closed_b, context()));
    }
    void narrow(std::optional<Expression> &result, Expression candidate) {
        if (!result) { result = std::move(candidate); return; }
        const auto intersection = take(sets::intersect(*result, std::move(candidate), context()));
        if (!intersection) return;
        if (intersection->child_count() == 0)
            throw Failure{ErrorCode::ConflictingRules, "incompatible real bounds"};
        result = take(intersection->child(0));
    }
    void constrain(std::optional<Expression> &result, RelationOp operation, Expression endpoint) {
        bool closed = operation == RelationOp::LessEqual || operation == RelationOp::GreaterEqual;
        if (closed && !is(endpoint, Property::Real)) {
            if (!is(endpoint, Property::Divergent)) return;
            closed = false;
        }
        switch (operation) {
        case RelationOp::Equal:
            if (is(endpoint, Property::Real)) narrow(result, interval(endpoint, endpoint));
            break;
        case RelationOp::Less: case RelationOp::LessEqual:
            narrow(result, interval(take(infinity(InfinitySign::Negative, context())), std::move(endpoint),
                false, closed)); break;
        case RelationOp::Greater: case RelationOp::GreaterEqual:
            narrow(result, interval(std::move(endpoint), take(infinity(InfinitySign::Positive, context())),
                closed, false)); break;
        case RelationOp::NotEqual: break;
        }
    }
    std::optional<Expression> endpoint(const Expression &value) {
        if (!is(value, Property::Finite)) return {};
        if (const auto number = lmcas::detail::number(value); number && number->is_approximate())
            return take(lmcas::detail::make_number(number->exact_value(execution_), execution_));
        if (!unrounded(value, execution_)) return {};
        return value;
    }
    std::optional<Expression> product(const Expression &left, const Expression &right, bool divide) {
        const auto a = endpoint(take(left.child(0))), b = endpoint(take(left.child(1)));
        const auto c = endpoint(take(right.child(0))), d = endpoint(take(right.child(1)));
        if (!a || !b || !c || !d) return {};
        if (divide && order(integer(0), *c, RelationOp::Less) != Verdict::Proven &&
            order(*d, integer(0), RelationOp::Less) != Verdict::Proven) return {};
        const auto operation = [&](const Expression &x, const Expression &y) {
            return divide ? take(lmcas::divide(x, y, context())) : take(multiply(x, y, context()));
        };
        std::array<Expression, 4> corners{
            operation(*a, *c), operation(*a, *d), operation(*b, *c), operation(*b, *d)};
        std::size_t lower = 0, upper = 0;
        for (std::size_t i = 1; i < corners.size(); ++i) {
            const auto low = order(corners[i], corners[lower]);
            const auto high = order(corners[upper], corners[i]);
            if (low == Verdict::Undetermined || high == Verdict::Undetermined) return {};
            if (low == Verdict::Proven) lower = i;
            if (high == Verdict::Proven) upper = i;
        }
        return interval(corners[lower], corners[upper]);
    }
    std::optional<Expression> intrinsic(const Expression &value) {
        if (value.number_properties()) return interval(value, value);
        if (!unrounded(value, execution_)) {
            const auto reduced = take(semantics::simplify(value, context()));
            if (reduced.expression().number_properties() && reduced.conditions().empty())
                return interval(reduced.expression(), reduced.expression());
            return {};
        }
        if (value.kind() == Kind::Negate) {
            auto child = run(take(value.child(0)));
            if (!child) return {};
            const auto closure = *child->interval_closure();
            return interval(take(negate(take(child->child(1)), context())),
                take(negate(take(child->child(0)), context())), closure.upper_closed, closure.lower_closed);
        }
        if (value.kind() >= Kind::Add && value.kind() <= Kind::Divide) {
            auto left = run(take(value.child(0))), right = run(take(value.child(1)));
            if (!left || !right) return {};
            if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide)
                return product(*left, *right, value.kind() == Kind::Divide);
            const bool subtracting = value.kind() == Kind::Subtract;
            const auto a = endpoint(take(left->child(0))), b = endpoint(take(left->child(1)));
            const auto c = endpoint(take(right->child(subtracting ? 1 : 0)));
            const auto d = endpoint(take(right->child(subtracting ? 0 : 1)));
            if (!a || !b || !c || !d) return {};
            return subtracting ? interval(take(subtract(*a, *c, context())), take(subtract(*b, *d, context()))) :
                interval(take(add(*a, *c, context())), take(add(*b, *d, context())));
        }
        if (value.kind() == Kind::Power) {
            const auto exponent = take(value.child(1));
            const auto number = lmcas::detail::number(exponent);
            if (!number || !number->is_integer() || !number->is_finite()) return {};
            auto base = run(take(value.child(0)));
            if (!base) return {};
            const auto a = endpoint(take(base->child(0))), b = endpoint(take(base->child(1)));
            if (!a || !b) return {};
            const bool away = order(integer(0), *a, RelationOp::Less) == Verdict::Proven ||
                order(*b, integer(0), RelationOp::Less) == Verdict::Proven;
            if (number->is_zero()) return away ? std::optional<Expression>{interval(integer(1), integer(1))} : std::nullopt;
            if (number->is_negative() && !away) return {};
            const auto positive_exponent = number->is_negative() ? take(negate(exponent, context())) : exponent;
            auto lower = take(power(*a, positive_exponent, context()));
            auto upper = take(power(*b, positive_exponent, context()));
            if (take(number->trailing_zeros(execution_)) != 0) {
                const auto lower_positive = order(integer(0), *a);
                const auto upper_negative = order(*b, integer(0));
                if (upper_negative == Verdict::Proven) std::swap(lower, upper);
                else if (lower_positive != Verdict::Proven) {
                    if (lower_positive == Verdict::Undetermined || upper_negative == Verdict::Undetermined) return {};
                    const auto comparison = order(lower, upper);
                    if (comparison == Verdict::Undetermined) return {};
                    if (comparison == Verdict::Disproven) upper = std::move(lower);
                    lower = integer(0);
                }
            }
            auto result = interval(std::move(lower), std::move(upper));
            if (number->is_negative()) return product(interval(integer(1), integer(1)), result, true);
            return result;
        }
        if (value.function() && value.child_count() == 1) {
            const auto argument = take(value.child(0));
            if (!is(argument, Property::Real)) return {};
            const auto function = *value.function();
            if (function == Function::Sin || function == Function::Cos) return interval(integer(-1), integer(1));
            if (function == Function::Atan) {
                const auto input = run(argument);
                const auto lower = input ? take(input->child(0)) : take(infinity(InfinitySign::Negative, context()));
                const auto upper = input ? take(input->child(1)) : take(infinity(InfinitySign::Positive, context()));
                return interval(take(apply(Function::Atan, lower, context())),
                    take(apply(Function::Atan, upper, context())));
            }
        }
        return {};
    }
    Execution execution_;
};
}

Outcome<std::optional<Expression>> query_bounds(const Expression &value, Context &context) {
    return checked([&]() -> Outcome<std::optional<Expression>> {
        Execution execution(context);
        take(lmcas::detail::measure(value, execution));
        ScopedFacts frame(context);
        return Bounds(context).run(value);
    });
}

} // namespace lmcas::semantics::detail

namespace lmcas::semantics {
bool same_structure(const Condition &left, const Condition &right) noexcept {
    return left.property == right.property && left.truth == right.truth &&
        lmcas::same_structure(left.subject, right.subject) && detail::same_scope(left, right);
}

std::uint64_t structural_hash(const Condition &condition) noexcept {
    std::uint64_t hash = UINT64_C(14695981039346656037);
    const auto mix = [&](std::uint64_t part) { hash = (hash ^ part) * UINT64_C(1099511628211); };
    mix(static_cast<std::uint64_t>(condition.property));
    mix(condition.truth);
    mix(lmcas::structural_hash(condition.subject));
    mix(condition.scope ? 1 : 0);
    if (condition.scope) {
        mix(lmcas::structural_hash(condition.scope->variable));
        mix(lmcas::structural_hash(condition.scope->interval));
    }
    return hash;
}

Outcome<Proof> query(const Condition &condition, Context &context) {
    return detail::query_condition(condition, context);
}
Outcome<std::optional<Expression>> bounds(const Expression &expression, Context &context) {
    return detail::query_bounds(expression, context);
}
}
