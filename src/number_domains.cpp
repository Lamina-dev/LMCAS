#include "number_domains.hpp"
#include "expression_internal.hpp"
#include "real_order.hpp"
#include "piecewise_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"

namespace lmcas::detail {
namespace {
using semantics::Property;
using semantics::Verdict;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
Verdict verdict(bool value) { return value ? Verdict::Proven : Verdict::Disproven; }

class Membership {
public:
    explicit Membership(Execution &execution) : execution_(execution) {}

    Verdict contains(NumberDomain domain, const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (domain == NumberDomain::Expressions) return Verdict::Proven;
        if (domain == NumberDomain::NumericExpressions) {
            if (value.quantity()) return Verdict::Disproven;
            if (const auto shape = value.shape())
                return verdict(shape->kind == ShapeKind::Scalar || shape->kind == ShapeKind::Proposition);
            if (value.kind() == Kind::Piecewise) {
                const auto &branches = compound(*ExpressionAccess::get(value))->children;
                const auto common = contains(domain, branches[0]);
                for (std::size_t i = 2; i < branches.size(); i += 2)
                    if (contains(domain, branches[i]) != common) return Verdict::Undetermined;
                return common;
            }
            return Verdict::Undetermined;
        }
        if (!value.shape()) return Verdict::Undetermined;
        if (value.shape()->kind != ShapeKind::Scalar) return Verdict::Disproven;
        if (const auto *n = number(value))
            return verdict(n->is_finite() && (domain != NumberDomain::Integers || n->is_integer()));
        if (const auto *root = algebraic(value)) {
            if (domain == NumberDomain::Complexes) return Verdict::Proven;
            if (!root->properties().real) return Verdict::Disproven;
            if (domain == NumberDomain::Reals) return Verdict::Proven;
            if (domain == NumberDomain::Integers) return verdict(root->properties().integer);
            return verdict(take(root->is_rational(execution_)));
        }
        const auto defined = query(value, Property::Defined);
        if (defined == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "number domain membership of an undefined expression"};
        if (defined == Verdict::Undetermined) return Verdict::Undetermined;
        if (const auto *numeric = take(numeric_real(value, execution_)))
            return contains(domain, *numeric);

        const auto property = domain == NumberDomain::Complexes ? Property::Finite :
            domain == NumberDomain::Reals ? Property::Real : Property::Integer;
        const auto known = query(value, property);
        if (known == Verdict::Proven) return known;
        if (domain != NumberDomain::Rationals && known == Verdict::Disproven) return known;
        const auto real = property == Property::Real ? known : query(value, Property::Real);
        if (domain != NumberDomain::Complexes && real == Verdict::Disproven) return real;

        if (value.child_count()) {
            auto simplified = take(semantics::simplify(value, execution_.context()));
            if (simplified.conditions().empty() && simplified.kind() != semantics::ResultKind::Conditional &&
                !take(structural_equal(value, simplified.expression(), execution_)))
                return contains(domain, simplified.expression());
        }
        if ((domain == NumberDomain::Integers || domain == NumberDomain::Rationals) && real == Verdict::Proven) {
            if (value.kind() == Kind::Complex &&
                query(take(value.child(1)), Property::Nonzero) == Verdict::Disproven)
                return contains(domain, take(value.child(0)));
            auto certificate = take(certify_real_value(value, execution_));
            if (certificate) return contains(domain, *certificate);
        }
        return Verdict::Undetermined;
    }

    Verdict elements(NumberDomain domain, const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.quantity())
            throw Failure{ErrorCode::InvalidArgument, "element domain query requires an unannotated aggregate"};
        const auto shape = value.shape();
        if (!shape) return Verdict::Undetermined;
        if (shape->kind != ShapeKind::Vector && shape->kind != ShapeKind::Matrix &&
            shape->kind != ShapeKind::Tensor)
            throw Failure{ErrorCode::InvalidArgument, "element domain query requires a vector, matrix or tensor"};
        if (value.kind() != Kind::Piecewise) {
            if ((shape->kind == ShapeKind::Vector && !shape->rows) ||
                (shape->kind == ShapeKind::Matrix && (!shape->rows || !shape->cols)))
                return Verdict::Proven;
            if (domain == NumberDomain::Expressions) return Verdict::Proven;
        }
        const auto kind = value.kind();
        const auto &children = compound(*ExpressionAccess::get(value))->children;
        if (kind == Kind::Vector || kind == Kind::Matrix || kind == Kind::Tensor) {
            auto result = Verdict::Proven;
            for (const auto &child : children) {
                const auto member = known(take(number_domain_contains(domain, child, execution_)));
                if (member == Verdict::Disproven) return member;
                if (member == Verdict::Undetermined) result = member;
            }
            return result;
        }
        if (kind == Kind::Piecewise) {
            std::optional<Verdict> common;
            bool covered = false;
            std::vector<semantics::Condition> path;
            for (std::size_t i = 0; i < children.size(); i += 2) {
                AssumptionScope prefix(execution_.context(), path);
                const bool fallback = i + 1 == children.size();
                const auto selected = fallback ? Verdict::Proven :
                    take(piecewise_condition(children[i + 1], execution_));
                if (selected != Verdict::Disproven) {
                    if (!fallback) path.push_back({children[i + 1], Property::Truth});
                    AssumptionScope selected_scope(execution_.context(), path);
                    const auto branch = elements(domain, children[i]);
                    if (!fallback) path.pop_back();
                    common = common && *common != branch ? Verdict::Undetermined : branch;
                }
                if (selected == Verdict::Proven) {
                    covered = true;
                    break;
                }
                path.push_back({children[i + 1], Property::Truth, false});
            }
            return covered && common ? *common : Verdict::Undetermined;
        } else {
            bool closed = false;
            switch (kind) {
            case Kind::Add: case Kind::Subtract: case Kind::Multiply:
            case Kind::NaryAdd: case Kind::NaryMultiply: case Kind::Negate:
            case Kind::Approximate: case Kind::RoundResult:
                closed = true;
                break;
            case Kind::Divide:
                closed = domain == NumberDomain::NumericExpressions ||
                    (domain != NumberDomain::Integers &&
                     known(take(semantics::query(children[1], Property::Nonzero,
                                                 execution_.context()))) == Verdict::Proven);
                break;
            default: break;
            }
            if (closed) {
                for (const auto &child : children) {
                    const auto child_shape = child.shape();
                    const bool aggregate = child_shape && (child_shape->kind == ShapeKind::Vector ||
                        child_shape->kind == ShapeKind::Matrix || child_shape->kind == ShapeKind::Tensor);
                    const auto member = aggregate && !child.quantity() ? elements(domain, child) :
                        known(take(number_domain_contains(domain, child, execution_)));
                    if (member != Verdict::Proven) {
                        closed = false;
                        break;
                    }
                }
                if (closed) return Verdict::Proven;
            }
        }
        auto simplified = take(semantics::simplify(value, execution_.context()));
        if (premises(simplified.conditions()) &&
            !take(structural_equal(value, simplified.expression(), execution_)))
            return elements(domain, simplified.expression());
        return Verdict::Undetermined;
    }

private:
    bool premises(const std::vector<semantics::Condition> &conditions) {
        for (const auto &condition : conditions)
            if (known(take(semantics::query(condition, execution_.context()))) != Verdict::Proven)
                return false;
        return true;
    }

    Verdict known(const semantics::Proof &proof) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        return premises(proof.conditions()) ? proof.verdict() : Verdict::Undetermined;
    }

    Verdict query(const Expression &value, Property property) {
        return take(semantics::query(value, property, execution_.context())).verdict();
    }
    Execution &execution_;
};
} // namespace

Outcome<semantics::Proof> number_domain_contains(NumberDomain domain,
    const Expression &value, Execution &execution) {
    return guarded([&]() -> Outcome<semantics::Proof> {
        try {
            take(execution.step());
            take(measure(value, execution));
            if (domain != NumberDomain::Expressions && value.quantity())
                return semantics::detail::SemanticAccess::proof(Verdict::Disproven);
            if (domain == NumberDomain::Rationals) {
                const auto shape = value.shape();
                if (!shape)
                    return semantics::detail::SemanticAccess::proof(Verdict::Undetermined);
                if (shape->kind != ShapeKind::Scalar)
                    return semantics::detail::SemanticAccess::proof(Verdict::Disproven);
                return semantics::query(value, Property::Rational, execution.context());
            }
            switch (domain) {
            case NumberDomain::Integers: case NumberDomain::Rationals:
            case NumberDomain::Reals: case NumberDomain::Complexes: case NumberDomain::Expressions:
            case NumberDomain::NumericExpressions:
                return semantics::detail::SemanticAccess::proof(Membership(execution).contains(domain, value));
            default: return Failure{ErrorCode::InvalidArgument, "unknown number domain"};
            }
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::detail

namespace lmcas::semantics::detail {
Outcome<Proof> rational_value(const Expression &value, Context &context) {
    return lmcas::detail::guarded([&]() -> Outcome<Proof> {
        try {
            lmcas::detail::Execution execution(context);
            return SemanticAccess::proof(lmcas::detail::Membership(execution).contains(NumberDomain::Rationals, value));
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::semantics::detail

namespace lmcas::semantics {
Outcome<Proof> elements_in_domain(Expression value, NumberDomain domain, Context &context) {
    return lmcas::detail::guarded([&]() -> Outcome<Proof> {
        try {
            lmcas::detail::Execution execution(context);
            lmcas::detail::take(execution.step());
            lmcas::detail::take(lmcas::detail::measure(value, execution));
            switch (domain) {
            case NumberDomain::Integers: case NumberDomain::Rationals:
            case NumberDomain::Reals: case NumberDomain::Complexes:
            case NumberDomain::Expressions: case NumberDomain::NumericExpressions:
                return detail::SemanticAccess::proof(lmcas::detail::Membership(execution).elements(domain, value));
            default: return Failure{ErrorCode::InvalidArgument, "unknown number domain"};
            }
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::semantics
