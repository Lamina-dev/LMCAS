#include <lmcas/calculus.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include "semantics/scope.hpp"

#include <cstdio>
#include <cstdlib>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
template<class T> T value(Outcome<T> result) {
    if (!result) { std::fprintf(stderr, "%s\n", result.error().message); std::exit(1); }
    return std::move(result).value();
}
Expression expression(const char *text, Context &context) { return value(parse(text, context)); }
bool equals(const calculus::LimitResult &result, const Expression &expected, Context &context) {
    const auto *answer = std::get_if<semantics::Result>(&result);
    return answer && answer->kind() == semantics::ResultKind::Value && answer->conditions().empty() &&
        value(semantics::equivalent(answer->expression(), expected, context)).verdict() == semantics::Verdict::Proven;
}

bool roundtrip() {
    for (const auto domain : {BindingDomain::Real, BindingDomain::Complex}) {
        for (const auto direction : {LimitDirection::Both, LimitDirection::FromBelow, LimitDirection::FromAbove}) {
            Context context;
            const auto node = value(lmcas::limit(expression("sin(x)/x", context),
                {expression("x", context), expression("0", context), domain, direction}, context));
            const auto decoded = value(decode(value(encode(node, context)), context));
            const auto reparsed = value(parse(value(display(node, context)), context));
            CHECK(same_structure(node, decoded) && same_structure(node, reparsed));
            CHECK(structural_hash(node) == structural_hash(decoded));
            CHECK(decoded.binding_scope()->domain == domain && decoded.limit_direction() == direction);
            if (direction == LimitDirection::Both)
                CHECK(equals(value(calculus::limit(decoded, context)), expression("1", context), context));
        }
    }
    Context context;
    const auto below = expression("limit(\"real\",\"below\",x,0,1/x)", context);
    const auto above = expression("limit(\"real\",\"above\",x,0,1/x)", context);
    CHECK(!same_structure(below, above));
    CHECK(equals(value(calculus::limit(below, context)), value(infinity(InfinitySign::Negative, context)), context));
    CHECK(equals(value(calculus::limit(above, context)), value(infinity(InfinitySign::Positive, context)), context));
    CHECK(!parse("limit(\"real\",\"sideways\",x,0,x)", context));
    CHECK(!lmcas::limit(expression("x", context),
        {expression("x", context), expression("0", context), BindingDomain::Real, static_cast<LimitDirection>(-1)}, context));
    return true;
}

bool lexical_scope() {
    Context context;
    const auto node = expression("limit(\"real\",\"both\",x,x,x+y)", context);
    const auto x = expression("x", context), y = expression("y", context), two = expression("2", context);
    const auto free = value(free_variables(node, context));
    bool has_x = false, has_y = false;
    for (const auto &variable : free) {
        CHECK(same_structure(variable, x) || same_structure(variable, y));
        has_x = has_x || same_structure(variable, x);
        has_y = has_y || same_structure(variable, y);
    }
    CHECK(has_x && has_y);
    auto captured = value(substitute(node, value(rule(y, x, context)), context));
    CHECK(captured.binding_scope()->variable != "x");
    auto specialized = value(substitute(captured, value(rule(x, two, context)), context));
    CHECK(equals(value(calculus::limit(specialized, context)), expression("4", context), context));
    const auto restored = value(decode(value(encode(captured, context)), context));
    CHECK(equals(value(calculus::limit(value(substitute(restored, value(rule(x, two, context)), context)), context)),
                 expression("4", context), context));
    return true;
}

bool assumptions_and_projection() {
    Context construction;
    const auto x = expression("x", construction), collision = expression("__limit_0", construction);
    auto facts = value(Assumptions::create({{x, semantics::Property::Nonzero, false},
        {collision, semantics::Property::Nonzero, false}}, construction));
    Context context({}, {}, facts);
    auto node = expression("limit(\"real\",\"both\",x,2,x/x)", context);
    CHECK(equals(value(calculus::limit(node, context)), expression("1", context), context));
    CHECK(value(semantics::query(x, semantics::Property::Nonzero, context)).verdict() == semantics::Verdict::Disproven);
    CHECK(value(semantics::query(collision, semantics::Property::Nonzero, context)).verdict() == semantics::Verdict::Disproven);
    CHECK(value(semantics::query(node, semantics::Property::Integer, context)).verdict() == semantics::Verdict::Proven);
    const auto rounded = value(approximate(node, 100, context));
    CHECK(rounded.precision() == 100 && value(numeric_equal(rounded, expression("1", context), context)));
    auto simplified = value(semantics::simplify(node, context));
    CHECK(simplified.kind() == semantics::ResultKind::Value);
    CHECK(value(numeric_equal(simplified.expression(), expression("1", context), context)));
    const auto nonexistent = expression("limit(\"real\",\"both\",x,0,1/x)", context);
    CHECK(value(semantics::query(nonexistent, semantics::Property::Defined, context)).verdict() == semantics::Verdict::Disproven);
    const auto invalid_value = approximate(nonexistent, 15, context);
    CHECK(!invalid_value && invalid_value.error().code == ErrorCode::Domain);
    return true;
}

bool fresh_scopes() {
    Context setup;
    const auto collision = expression("__limit_local", setup);
    const auto request = expression("limit(\"real\",\"both\",x,2,x/x)", setup);
    const std::vector<semantics::Condition> facts{{collision, semantics::Property::Zero},
        {expression("__limit_local_", setup), semantics::Property::Zero}};
    Context assumed({}, {}, value(Assumptions::create(facts, setup)));
    CHECK(equals(value(calculus::limit(request, assumed)), expression("1", setup), assumed));
    Context local;
    {
        detail::AssumptionScope scope(local, facts);
        CHECK(equals(value(calculus::limit(request, local)), expression("1", setup), local));
    }
    Context parameter({}, {}, value(Assumptions::create({{collision, semantics::Property::Positive}}, setup)));
    for (const auto *source : {"limit(\"real\",\"both\",x,0,x+__limit_local)",
                              "limit(\"real\",\"both\",x,__limit_local,x)"}) {
        const auto answer = value(calculus::limit(expression(source, setup), parameter));
        CHECK(equals(answer, collision, parameter));
    }
    return true;
}

bool punctured_equalities() {
    Context context;
    const auto x = expression("x", context), zero = expression("0", context);
    const auto one = expression("1", context), two = expression("2", context);
    for (const auto *source : {"abs(x)", "1+sign(x)*abs(x)^(1/3)", "complex(0,x)",
                             "complex(0,1)*x-complex(0,1)*x+x"}) {
        const auto guard = value(relations::relation(RelationOp::NotEqual, expression(source, context), zero, context));
        const auto branches = value(piecewise({{one, guard}}, two, context));
        for (const auto direction : {LimitDirection::Both, LimitDirection::FromBelow, LimitDirection::FromAbove}) {
            const auto request = value(lmcas::limit(branches, {x, zero, BindingDomain::Real, direction}, context));
            CHECK(equals(value(calculus::limit(request, context)), one, context));
        }
    }
    return true;
}
} // namespace
int main() { return roundtrip() && lexical_scope() && assumptions_and_projection() &&
    fresh_scopes() && punctured_equalities() ? 0 : 1; }
