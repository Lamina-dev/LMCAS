#include "primitive.hpp"
#include "exponential.hpp"

namespace lmcas::calculus::primitive_detail {
namespace {
using Kind = ExpressionKind;

// If D²u = c u and Dv = a v, two integrations by parts give
// (a²-c) integral(u v) = v (a u - Du). A singular system needs another strategy.
std::optional<Expression> cyclic_product(RealPrimitiveWork &work, const Expression &u,
    const Expression &v, const Expression &variable) {
    if (v.function() != Function::Exp) return {};
    const auto kind = u.function();
    if (kind != Function::Sin && kind != Function::Cos && kind != Function::Sinh && kind != Function::Cosh)
        return {};
    const auto a = work.differentiate(take(v.child(0)), variable);
    const auto b = work.differentiate(take(u.child(0)), variable);
    if (work.depends(a, variable) || work.depends(b, variable)) return {};
    const auto mul = [&](const Expression &x, const Expression &y) { return work.arithmetic(Kind::Multiply, x, y); };
    const auto determinant = work.arithmetic(kind == Function::Sin || kind == Function::Cos ? Kind::Add :
        Kind::Subtract, mul(a, a), mul(b, b));
    const auto proof = take(semantics::query(determinant, semantics::Property::Nonzero, work.context()));
    if (proof.verdict() != semantics::Verdict::Proven || !proof.conditions().empty()) return {};
    const auto numerator = work.arithmetic(Kind::Subtract, mul(a, u), work.differentiate(u, variable));
    return work.arithmetic(Kind::Divide, mul(v, numerator), determinant);
}

} // namespace

std::optional<PrimitiveParts> RealPrimitiveWork::whole_primitive(const Expression &value,
    const Expression &variable) {
    if (value.precision() || value.quantity() || !detail::ExpressionAccess::get(value)->has_symbol) return {};
    switch (value.kind()) {
    case Kind::Divide: case Kind::Multiply: case Kind::NaryMultiply: case Kind::Add:
    case Kind::Subtract: case Kind::NaryAdd: case Kind::Call: case Kind::Power: break;
    default: return {};
    }
    RealPrimitiveWork trial(context(), this);
    try {
        std::optional<PrimitiveParts> parts;
        if (auto result = differential_integral(trial, value, variable, IntegralGoal::Primitive)) {
            parts = std::get<PrimitiveParts>(std::move(*result));
        } else {
            if (value.kind() != Kind::Multiply) return {};
            const auto left = take(value.child(0)), right = take(value.child(1));
            auto primitive = left.function() == Function::Exp ?
                cyclic_product(trial, right, left, variable) : cyclic_product(trial, left, right, variable);
            if (!primitive) return {};
            parts = PrimitiveParts{std::move(*primitive), zero_};
        }
        domain(value);
        if (!parts->certified) {
            detail::AssumptionScope scope(context(), conditions_);
            RealPrimitiveWork witness(context(), this);
            if (!witness.primitive_certificate(*parts, value, variable, true)) return {};
            for (const auto &condition : witness.conditions()) append(condition);
        }
        for (const auto &condition : trial.conditions()) append(condition);
        return parts;
    } catch (const Unsupported &) {
        return {};
    }
}

} // namespace lmcas::calculus::primitive_detail
