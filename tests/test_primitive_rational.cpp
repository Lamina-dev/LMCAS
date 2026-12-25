#include <lmcas/algebra.hpp>
#include <lmcas/algebraization.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/equivalence.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/multivariate.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <string_view>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result, const char *source = nullptr) {
    if (!result) {
        if (source) std::fprintf(stderr, "primitive input: %s\n", source);
        throw result.error();
    }
    return std::move(result).value();
}
static Expression expr(const char *text, Context &context) { return take(parse(text, context)); }
static Expression at(const Expression &value, const Expression &x, const Expression &point, Context &context) {
    return take(substitute(value, take(rule(x, point, context)), context));
}
static bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto proof = take(semantics::equivalent(left, right, context));
    if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return true;
    std::fprintf(stderr, "unproved identity: %s == %s\n",
        take(display(left, context)).c_str(), take(display(right, context)).c_str());
    return false;
}
static void obligations(const Expression &value, std::vector<Expression> &result) {
    if (value.kind() == ExpressionKind::Primitive) {
        result.push_back(value);
        return;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i) obligations(take(value.child(i)), result);
}
static bool identity(const Expression &source, const Expression &x,
    const semantics::Result &answer, Context &context) {
    const auto facts = take(Assumptions::create(answer.conditions(), context));
    Context regular({}, {}, facts);
    auto derivative = take(calculus::differentiate(answer.expression(), x, regular));
    if (derivative.kind() == ResultKind::Unevaluated)
        derivative = take(calculus::evaluate_real(take(lmcas::derivative(
            answer.expression(), {x, x, BindingDomain::Real}, regular)), regular));
    if (derivative.kind() == ResultKind::Unevaluated) return false;
    Context proof({}, {}, take(Assumptions::create(derivative.conditions(), regular)));
    const auto core = take(semantics::equivalent(derivative.expression(), source, proof));
    if (core.verdict() == Verdict::Proven && core.conditions().empty()) return true;
    // The trigonometric rewrite consumes defined operands on this regular domain.
    Context defined({}, {}, take(Assumptions::create(
        {{derivative.expression(), Property::Defined}, {source, Property::Defined}}, proof)));
    semantics::EquivalenceOptions options;
    options.profile = semantics::EquivalenceProfile::TrigBasic;
    const auto trigonometric = take(semantics::equivalent(derivative.expression(), source, options, defined));
    if (trigonometric.verdict() == Verdict::Proven && trigonometric.conditions().empty()) return true;
    std::fprintf(stderr, "unproved primitive derivative: %s\n", take(display(source, proof)).c_str());
    return false;
}
static bool conditions_at(const semantics::Result &answer, const Expression &x,
    const Expression &point, Context &context, const Rule *parameter = nullptr) {
    if (answer.conditions().empty()) return true;
    const auto replacement = take(rule(x, point, context));
    for (const auto &condition : answer.conditions()) {
        auto specialized = take(semantics::substitute(condition, replacement, context));
        if (parameter) specialized = take(semantics::substitute(specialized, *parameter, context));
        const auto exact = take(semantics::query(specialized, context));
        if (exact.conditions().empty()) {
            if (exact.verdict() == Verdict::Disproven) return false;
            if (exact.verdict() == Verdict::Proven) continue;
        }
        if (!specialized.scope) {
            const auto normalized = semantics::simplify(specialized.subject, context);
            if (!normalized) {
                if (normalized.error().code != ErrorCode::Domain) throw normalized.error();
                if (specialized.property == Property::Defined && !specialized.truth) continue;
                return false;
            }
            if (normalized.value().conditions().empty()) {
                specialized.subject = normalized.value().expression();
                const auto proof = take(semantics::query(specialized, context));
                if (proof.conditions().empty()) {
                    if (proof.verdict() == Verdict::Disproven) return false;
                    if (proof.verdict() == Verdict::Proven) continue;
                }
            }
        }
        const auto &subject = specialized.subject;
        const auto evaluated = condition.property == Property::Truth ? subject :
            take(approximate(subject, 30, context));
        const auto proof = take(semantics::query(evaluated, condition.property, context));
        if (proof.verdict() == Verdict::Undetermined ||
            (proof.verdict() == Verdict::Proven) != condition.truth) return false;
    }
    return true;
}
static double value_at(const Expression &value, const Expression &x,
    const Expression &point, Context &context) {
    return take(export_binary64(take(approximate(at(value, x, point, context), 30, context)), context));
}

static bool derivative_at(const Expression &primitive, const Expression &x, const Expression &point,
    const Expression &expected, Context &context) {
    const auto request = take(lmcas::derivative(primitive, {x, point, BindingDomain::Real}, context));
    const auto answer = take(calculus::evaluate_real(request, context));
    if (answer.kind() == ResultKind::Unevaluated) return false;
    if (!conditions_at(answer, x, point, context)) return false;
    return equal(answer.expression(), expected, context);
}

static double one_sided_slope(const Expression &primitive, const Expression &x,
    const Expression &point, const Expression &step, Context &context) {
    const auto nearby = take(add(point, step, context));
    const double width = take(export_binary64(take(approximate(step, 30, context)), context));
    return (value_at(primitive, x, nearby, context) - value_at(primitive, x, point, context)) / width;
}

static int check_slopes(const Expression &source, const Expression &x, const semantics::Result &answer,
    const Expression &primitive, const char *const (&points)[3], const Rule *parameter = nullptr) {
    for (const auto *text : points) {
        Context context;
        const auto point = expr(text, context), h = expr("1/100000", context);
        CHECK(conditions_at(answer, x, point, context, parameter));
        const auto plus = take(add(point, h, context)), minus = take(subtract(point, h, context));
        const double slope = (value_at(primitive, x, plus, context) -
            value_at(primitive, x, minus, context)) / 0.00002;
        const double expected = value_at(source, x, point, context);
        CHECK(std::isfinite(slope));
        CHECK(std::abs(slope - expected) < 1e-7 * (1 + std::abs(expected)));
    }
    return 0;
}

static int rational_families() {
    struct Sample { const char *source; const char *points[3]; };
    const Sample samples[] = {
        {"1/(x^2-2)", {"-3", "0", "3"}},
        {"1/(x^2-1)", {"-3", "0", "3"}},
        {"1/(x^2+2)", {"-3", "0", "3"}},
        {"(3*x+4)/(2*x^2+3*x+4)", {"-3", "0", "3"}},
        {"1/(2-x^2)", {"-3", "0", "3"}},
        {"1/(x-1)^4", {"-2", "0", "3"}},
        {"1/(x^2+2*x+1)", {"-3", "0", "3"}},
        {"1/(x^2-1)^2", {"-3", "0", "3"}},
        {"1/(x^2+1)^2", {"-2", "0", "3"}},
        {"(2*x+3)/(x^2+1)^3", {"-2", "0", "3"}},
        {"(2*x+3)/(x^2-2)^3", {"-3", "0", "3"}},
        {"(x^3+1)/(x^2+1)", {"-2", "0", "3"}},
        {"(x^2+1)/((x-1)^2*(x^2+2))", {"-2", "0", "3"}},
        {"1/(x^4+5*x^2+4)", {"-2", "0", "3"}},
        {"(x^2+1)/(x^4-x^2+1)", {"-3", "0", "3"}}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto x = expr("x", context), source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        if (!remaining.empty()) std::fprintf(stderr, "unresolved rational primitive: %s\n", sample.source);
        CHECK(remaining.empty());
        CHECK(answer.kind() != ResultKind::Unevaluated);
        CHECK(identity(source, x, answer, context));
        CHECK(check_slopes(source, x, answer, answer.expression(), sample.points) == 0);
    }
    return 0;
}

static int radical_branches() {
    struct Sample { const char *source; const char *points[2]; };
    const Sample samples[] = {
        {"1/sqrt(4-x^2)", {"-1", "1"}},
        {"1/sqrt(x^2+4)", {"-3", "3"}},
        {"1/sqrt(x^2-4)", {"-3", "3"}},
        {"sqrt(4-x^2)", {"-1", "1"}},
        {"sqrt(x^2+4)", {"-3", "3"}},
        {"sqrt(x^2-4)", {"-3", "3"}},
        {"-3/sqrt(9*x^2-4)", {"-2", "2"}},
        {"1/sqrt(1-4*x^2)", {"-1/4", "1/4"}},
        {"1/sqrt(4*x^2+4*x+5)", {"-2", "2"}},
        {"1/sqrt(9*x^2)", {"-2", "2"}},
        {"sqrt(9*x^2)", {"-2", "2"}},
        {"sqrt(4*x^2+4*x+5)", {"-2", "2"}},
        {"1/sqrt(5-4*x^2-4*x)", {"-1", "0"}},
    };
    for (const auto &sample : samples) {
        Context context;
        const auto x = expr("x", context), source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        if (!remaining.empty()) std::fprintf(stderr, "unresolved radical primitive: %s\n", sample.source);
        CHECK(remaining.empty());
        CHECK(identity(source, x, answer, context));
        for (const char *point_text : sample.points) {
            Context numeric;
            const auto point = expr(point_text, numeric), h = expr("1/100000", numeric);
            CHECK(conditions_at(answer, x, point, numeric));
            const auto plus = take(add(point, h, numeric)), minus = take(subtract(point, h, numeric));
            const double slope = (value_at(answer.expression(), x, plus, numeric) -
                value_at(answer.expression(), x, minus, numeric)) / 0.00002;
            CHECK(std::isfinite(slope));
            CHECK(std::abs(slope - value_at(source, x, point, numeric)) < 1e-7);
        }
    }
    return 0;
}

static int symbolic_parameters() {
    struct Sample { const char *source; const char *point; };
    const Sample samples[] = {
        {"1/(x^2+a^2)", "3"}, {"1/(x^2-a^2)", "3"},
        {"1/sqrt(a^2-x^2)", "1"}, {"1/sqrt(x^2+a^2)", "3"},
        {"1/sqrt(x^2-a^2)", "3"}, {"1/sqrt(a^2*x^2+4)", "3"}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto x = expr("x", context), a = expr("a", context), source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        if (!remaining.empty()) std::fprintf(stderr, "unresolved symbolic primitive: %s\n", sample.source);
        CHECK(remaining.empty());
        CHECK(identity(source, x, answer, context));
        for (const char *radius_text : {"-2", "2"}) {
            for (int sign : {-1, 1}) {
                Context numeric;
                const auto radius = expr(radius_text, numeric);
                const auto point = take(multiply(take(integer(sign, numeric)), expr(sample.point, numeric), numeric));
                for (const auto &condition : answer.conditions()) {
                    const auto subject = at(at(condition.subject, a, radius, numeric), x, point, numeric);
                    const auto evaluated = condition.property == Property::Truth ? subject :
                        take(approximate(subject, 30, numeric));
                    const auto proof = take(semantics::query(evaluated, condition.property, numeric));
                    CHECK(proof.verdict() != Verdict::Undetermined);
                    CHECK((proof.verdict() == Verdict::Proven) == condition.truth);
                }
                const auto h = expr("1/100000", numeric);
                const auto plus = take(add(point, h, numeric)), minus = take(subtract(point, h, numeric));
                const auto primitive = at(answer.expression(), a, radius, numeric);
                const double slope = (value_at(primitive, x, plus, numeric) -
                    value_at(primitive, x, minus, numeric)) / 0.00002;
                CHECK(std::abs(slope - value_at(at(source, a, radius, numeric), x, point, numeric)) < 1e-7);
            }
        }
        if (std::string_view(sample.source) == "1/(x^2+a^2)" ||
            std::string_view(sample.source) == "1/(x^2-a^2)") {
            const auto degenerate = at(source, a, expr("0", context), context);
            const auto integral = take(calculus::antiderivative(degenerate, x, context));
            remaining.clear();
            obligations(integral.expression(), remaining);
            CHECK(remaining.empty());
            CHECK(identity(degenerate, x, integral, context));
        }
    }
    return 0;
}

static int symbolic_repeated_factors() {
    Context base;
    const auto x = expr("x", base), c = expr("c", base);
    const auto source = expr(
        "(-2*x^5-6*x^4-4*x^3+4*x^2+6*x+2)/"
        "(x^7+7*x^6+(21+16*c)*x^5+(35+48*c)*x^4+(35+48*c)*x^3+(21+16*c)*x^2+7*x+1)", base);
    Context real({}, {}, take(Assumptions::create({{x, Property::Real}, {c, Property::Positive}}, base)));
    const auto answer = take(calculus::antiderivative(source, x, real));
    std::vector<Expression> remaining;
    obligations(answer.expression(), remaining);
    CHECK(remaining.empty());
    CHECK(identity(source, x, answer, real));
    for (const auto &condition : answer.conditions()) {
        if (condition.scope) continue;
        bool depends = false;
        for (const auto &name : take(free_variables(condition.subject, base)))
            if (same_structure(name, x)) { depends = true; break; }
        if (depends) continue;
        const auto proof = take(semantics::query(condition, real));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    CHECK(conditions_at(answer, x, expr("0", base), real));
    CHECK(conditions_at(answer, x, expr("1", base), real));
    CHECK(!conditions_at(answer, x, expr("-1", base), real));
    return 0;
}

static int monomial_substitution() {
    for (const char *source : {"x^2/(a^6-x^6)", "x^2*(1/(a^6-x^6))", "(1/(a^6-x^6))*x^2"}) {
        Context base;
        const auto x = expr("x", base), a = expr("a", base), input = expr(source, base);
        for (bool positive : {false, true}) {
            Budget budget;
            budget.max_steps = 10'000'000;
            std::vector<semantics::Condition> facts;
            facts.reserve(positive ? 2 : 1);
            facts.push_back({x, Property::Real});
            if (positive) facts.push_back({a, Property::Positive});
            Context context(budget, {}, take(Assumptions::create(facts, base)));
            const auto answer = take(calculus::antiderivative(input, x, context), source);
            CHECK(answer.kind() != ResultKind::Unevaluated);
            facts.insert(facts.end(), answer.conditions().begin(), answer.conditions().end());
            Context proof({}, {}, take(Assumptions::create(facts, base)));
            const auto derivative = take(calculus::differentiate(answer.expression(), x, proof));
            CHECK(derivative.kind() != ResultKind::Unevaluated);
            CHECK(equal(derivative.expression(), input, proof));
            if (positive) {
                facts.push_back({expr("x^3+a^3", base), Property::Nonzero});
                facts.push_back({expr("x^3-a^3", base), Property::Nonzero});
                Context expected_context({}, {}, take(Assumptions::create(facts, base)));
                const auto expected = expr("(ln(abs(x^3+a^3))-ln(abs(x^3-a^3)))/(6*a^3)", expected_context);
                CHECK(equal(take(calculus::differentiate(expected, x, expected_context)).expression(),
                    input, expected_context));
            }
            for (const char *point_text : {"-3", "-1", "0", "1", "3"}) {
                Context numeric;
                const auto two = expr("2", numeric), point = expr(point_text, numeric);
                for (const auto &condition : answer.conditions()) {
                    const auto subject = at(at(condition.subject, a, two, numeric), x, point, numeric);
                    const auto evaluated = condition.property == Property::Truth ? subject :
                        take(approximate(subject, 30, numeric));
                    const auto known = take(semantics::query(evaluated, condition.property, numeric));
                    if (known.verdict() != (condition.truth ? Verdict::Proven : Verdict::Disproven))
                        std::fprintf(stderr, "primitive %s at %s: property %d of %s\n", source, point_text,
                            static_cast<int>(condition.property), take(display(condition.subject, numeric)).c_str());
                    CHECK(known.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
                }
                CHECK(std::abs(value_at(at(derivative.expression(), a, two, numeric), x, point, numeric) -
                    value_at(at(input, a, two, numeric), x, point, numeric)) < 1e-12);
            }
        }
    }
    Context context;
    const auto x = expr("x", context);
    const auto degenerate = expr("x^2/(0^6-x^6)", context);
    const auto answer = take(calculus::antiderivative(degenerate, x, context));
    CHECK(answer.kind() != ResultKind::Unevaluated);
    CHECK(identity(degenerate, x, answer, context));
    Context proof({}, {}, take(Assumptions::create(answer.conditions(), context)));
    CHECK(equal(answer.expression(), expr("1/(3*x^3)", proof), proof));
    const auto capture = expr("x^2/(_primitive_t^6-x^6)", context);
    const auto captured = take(calculus::antiderivative(capture, x, context));
    CHECK(captured.kind() != ResultKind::Unevaluated);
    CHECK(identity(capture, x, captured, context));
    return 0;
}

static int stationary_monomial_charts() {
    const char *sources[] = {
        "z/(1+z^4)^2", "z^3/(1+z^8)^2", "z^5/(1+z^12)^2",
        "z^5/(z^4+3*z^2+2)", "z^11/(z^8+3*z^4+2)"
    };
    for (const char *text : sources) {
        Context context;
        const auto z = expr("z", context), zero = expr("0", context), source = expr(text, context);
        const auto answer = take(calculus::antiderivative(source, z, context), text);
        CHECK(answer.kind() != ResultKind::Unevaluated);
        CHECK(conditions_at(answer, z, zero, context));
        CHECK(identity(source, z, answer, context));
        Context regular({}, {}, take(Assumptions::create(answer.conditions(), context)));
        const auto request = take(derivative(answer.expression(), {z, zero, BindingDomain::Real}, regular));
        const auto derivative = take(calculus::differentiate(request, regular));
        CHECK(derivative.kind() != ResultKind::Unevaluated);
        CHECK(take(numeric_equal(derivative.expression(), zero, regular)));
    }
    return 0;
}

static int trigonometric_families() {
    const char *sources[] = {
        "1/(1+cos(x))", "1/(1-cos(x))", "1/(2+sin(x))",
        "1/(3+2*cos(x))", "1/(2+sin(-3*x+1))",
        "(2+sin(x))/(3+cos(x))", "1/(2+tan(x))",
        "1/(3+cot(x))", "1/(2+sec(x))", "1/(3+csc(x))",
        "sqrt(1+cos(x))/sin(x)", "2*sqrt(1+cos(3*x-1))/sin(3*x-1)",
        "sqrt(1+cos(x))*csc(x)", "sqrt(2+cos(x))/sin(x)",
        "sqrt(1+sin(2*x+1))/cos(2*x+1)", "sqrt(1+sin(x))*sec(x)",
        "sqrt(1+sin(x))*tan(x)/sin(x)", "sqrt(1+cos(x))*cot(x)/cos(x)",
        "3*sqrt(1+cos(3*x-1))*cot(3*x-1)/cos(3*x-1)",
        "sin(x)^2/cos(x)^3", "cos(x)^13"
    };
    for (const char *source_text : sources) {
        Context context;
        const auto x = expr("x", context), source = expr(source_text, context);
        const auto answer = take(calculus::antiderivative(source, x, context), source_text);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        if (!remaining.empty())
            std::fprintf(stderr, "unresolved trigonometric primitive: %s\n", source_text);
        CHECK(remaining.empty());
        CHECK(identity(source, x, answer, context));
        for (const char *point_text : {"-1/2", "1/2"}) {
            Context numeric;
            const auto point = expr(point_text, numeric), h = expr("1/100000", numeric);
            CHECK(conditions_at(answer, x, point, numeric));
            const auto plus = take(add(point, h, numeric)), minus = take(subtract(point, h, numeric));
            const double slope = (value_at(answer.expression(), x, plus, numeric) -
                value_at(answer.expression(), x, minus, numeric)) / 0.00002;
            CHECK(std::isfinite(slope));
            CHECK(std::abs(slope - value_at(source, x, point, numeric)) < 1e-7);
        }
        const char *regular_point = (std::string_view(source_text) == "1/(2+tan(x))" ||
            std::string_view(source_text) == "sin(x)^2/cos(x)^3" ||
            std::string_view(source_text) == "cos(x)^13") ? "acos(-1)" :
            std::string_view(source_text) == "1/(3+cot(x))" ? "acos(-1)/2" : nullptr;
        if (regular_point) {
            Context numeric;
            const auto point = expr(regular_point, numeric);
            CHECK(conditions_at(answer, x, point, numeric));
            CHECK(std::isfinite(value_at(answer.expression(), x, point, numeric)));
        }
        if (std::string_view(source_text) == "sqrt(1+cos(x))/sin(x)") {
            for (const auto *point : {"0", "acos(-1)"}) {
                Context numeric;
                const auto request = take(primitive(source, {x, expr(point, numeric), BindingDomain::Real}, numeric));
                const auto invalid = calculus::evaluate_real(request, numeric);
                CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
            }
        }
    }
    Context context;
    const auto x = expr("_primitive_t", context), source = expr("1/(2+sin(_primitive_t))", context);
    const auto answer = take(calculus::antiderivative(source, x, context), "1/(2+sin(_primitive_t))");
    std::vector<Expression> remaining;
    obligations(answer.expression(), remaining);
    CHECK(remaining.empty());
    CHECK(identity(source, x, answer, context));
    const auto variables = take(free_variables(answer.expression(), context));
    CHECK(variables.size() == 1 && same_structure(variables.front(), x));
    return 0;
}

static Expression approximate_roots(const Expression &value, Context &context) {
    std::vector<Rule> roots;
    const auto visit = [&](const auto &self, const Expression &node) -> void {
        if (node.kind() == ExpressionKind::AlgebraicRoot) {
            for (const auto &old : roots)
                if (same_structure(old.left(), node)) return;
            roots.push_back(take(rule(node, take(approximate(node, 24, context)), context)));
            return;
        }
        for (std::size_t i = 0; i < node.child_count(); ++i) self(self, take(node.child(i)));
    };
    visit(visit, value);
    return roots.empty() ? value : take(substitute(value, roots, context));
}

static int exponential_pullback() {
    Context context;
    const auto x = expr("x", context);
    const auto input = expr("(exp(6*x)+exp(3*x)+exp(x))/(exp(4*x)+exp(x)+1)+_primitive_t", context);
    const auto answer = take(calculus::antiderivative(input, x, context));
    CHECK(answer.kind() != ResultKind::Unevaluated);
    std::vector<Expression> leaves;
    obligations(answer.expression(), leaves);
    CHECK(leaves.empty());
    const auto parameter = take(rule(expr("_primitive_t", context), expr("3", context), context));
    const auto body = take(substitute(input, parameter, context));
    const auto primitive = take(substitute(approximate_roots(answer.expression(), context), parameter, context));
    const char *points[] = {"-1", "0", "1"};
    CHECK(check_slopes(body, x, answer, primitive, points, &parameter) == 0);
    const auto names = [&](const auto &self, const Expression &value) -> bool {
        if (value.kind() == ExpressionKind::Symbol)
            return value.symbol_name() == "x" || value.symbol_name() == "_primitive_t";
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (!self(self, take(value.child(i)))) return false;
        return true;
    };
    CHECK(names(names, answer.expression()));
    for (const auto &condition : answer.conditions()) CHECK(names(names, condition.subject));
    return 0;
}

static int partial_fractions() {
    struct Sample { const char *source; const char *points[3]; const char *excluded = nullptr; };
    const Sample samples[] = {
        {"(x^5+x^2+1)/(x^4+x+1)", {"-2", "0", "2"}},
        {"1/((x-1)*(x^4+x+1))", {"-2", "0", "2"}, "1"},
        {"1/(x^4+x+1)", {"-2", "0", "2"}},
        {"(x^11+x^5+x)/(x^8+x^2+1)", {"-2", "0", "2"}},
        {"1/(x^3+x+1)", {"-2", "0", "2"}},
        {"1/(x^5-x+1)", {"-2", "0", "2"}},
        {"1/(x^5+2*x^3+x^2+x+1)", {"-2", "0", "2"}},
        {"1/(x^3+x+1)^3", {"-2", "0", "2"}},
        {"(x-1)/((x-1)*(x^3+x+1))", {"-2", "0", "2"}, "1"},
        // Two double residues, one logarithm per distinct real residue.
        {"(2*x+1)/(x^4+2*x^3+x^2-2)", {"-2", "0", "2"}},
        // The principal argument of (x-1)^2-1+i*(x-1) jumps at 1.
        {"(2*x^2-4*x+4)/(x^4-4*x^3+5*x^2-2*x+1)", {"-2", "1", "2"}},
        // Both nonreal pairs have the same real coordinate.
        {"1/(x^4-4*x^3+11*x^2-14*x+7)", {"-2", "1", "2"}}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto x = expr("x", context), source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(answer.kind() != ResultKind::Unevaluated);
        if (sample.excluded) CHECK(!conditions_at(answer, x, expr(sample.excluded, context), context));
        const auto primitive = approximate_roots(answer.expression(), context);
        CHECK(check_slopes(source, x, answer, primitive, sample.points) == 0);
    }
    // Residues 2 at the three roots of x^3+x+1 and -3 at the two roots of x^2+1.
    Context context;
    const auto x = expr("x", context);
    const auto source = expr("(2*x^2-6*x+2)/(x^5+2*x^3+x^2+x+1)", context);
    const auto answer = take(calculus::antiderivative(source, x, context));
    CHECK(answer.kind() != ResultKind::Unevaluated);
    CHECK(identity(source, x, answer, context));
    return 0;
}

static int root_coordinates() {
    struct Sample { const char *source; const char *points[2]; };
    const Sample samples[] = {
        {"1/(1+x^(1/3))", {"1", "8"}},
        {"1/(1+(2*x+3)^(1/5))", {"0", "14"}},
        {"sin(sqrt(3*x+2))", {"0", "2"}},
        {"sqrt(x)*sin(sqrt(x))", {"1", "4"}},
        {"atan(sqrt(x))", {"1", "4"}},
        {"x^(1/3)/(x*(sqrt(x)+x^(1/3)))", {"1", "64"}},
        {"x*sqrt(1-x^2)/sqrt(1-x*x)", {"-1/2", "1/2"}},
        {"sqrt((2+x)/(2-x))", {"-1", "1"}},
        {"sqrt((3*x+2)/(x+4))", {"-1/2", "2"}},
        {"sqrt((5*x+1)/(x+3))", {"-4", "0"}},
        {"sqrt((2*x+4)/(x+2))", {"-3", "1"}},
        {"1/(x^2*sqrt(x^2-4))", {"-3", "3"}},
        {"1/((x-2)^2*sqrt((x-2)^2-9))", {"-2", "6"}},
        {"1/(4-x^2)^(5/2)", {"-1", "1"}},
        {"1/(x^4*sqrt(1+x^2))", {"-2", "2"}},
        {"1/((x+2)*sqrt(-x^2+4*x-3))", {"3/2", "5/2"}},
        {"sqrt(-x^2+4*x-3)/(x+2)", {"3/2", "5/2"}},
        {"1/((x+2)*sqrt(9-x^2))", {"0", "-1"}},
        {"1/((x+5)*sqrt(9-(x-3)^2/16))", {"3", "0"}},
        {"1/(1+sqrt((x-2)^2))", {"0", "4"}},
        {"1/sqrt(1+exp(-2*x))", {"-1", "1"}},
        {"1/(1+sqrt(1+exp(-3*x/2)))", {"-1", "1"}},
        {"exp(-3*x/2)/(1+exp(-x/2))", {"-1", "1"}},
        {"sin(sqrt(0*x+4))", {"-2", "2"}}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto x = expr("x", context), source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        if (!remaining.empty()) std::fprintf(stderr, "unresolved root coordinate: %s\n", sample.source);
        CHECK(remaining.empty());
        CHECK(answer.kind() != ResultKind::Unevaluated);
        for (const char *point_text : sample.points) {
            Context numeric;
            const auto point = expr(point_text, numeric), h = expr("1/100000", numeric);
            CHECK(conditions_at(answer, x, point, numeric));
            const auto plus = take(add(point, h, numeric)), minus = take(subtract(point, h, numeric));
            const double slope = (value_at(answer.expression(), x, plus, numeric) -
                value_at(answer.expression(), x, minus, numeric)) / 0.00002;
            const double expected = value_at(source, x, point, numeric);
            CHECK(std::isfinite(slope));
            CHECK(std::abs(slope - expected) < 1e-7 * (1 + std::abs(expected)));
        }
    }
    Context context;
    const auto x = expr("x", context), center = expr("2", context);
    const auto answer = take(calculus::antiderivative(
        expr("1/((x+2)*sqrt(-x^2+4*x-3))", context), x, context));
    CHECK(conditions_at(answer, x, center, context));
    const auto change = take(calculus::evaluate_real(take(derivative(answer.expression(),
        {x, center, BindingDomain::Real}, context)), context));
    CHECK(change.kind() == ResultKind::Value && change.conditions().empty());
    CHECK(equal(change.expression(), expr("1/4", context), context));
    const auto absolute = take(calculus::antiderivative(expr("1/(1+abs(x-2))", context), x, context));
    std::vector<Expression> remaining;
    obligations(absolute.expression(), remaining);
    CHECK(remaining.empty());
    CHECK(conditions_at(absolute, x, center, context));
    const auto joined_change = take(calculus::evaluate_real(take(derivative(absolute.expression(),
        {x, center, BindingDomain::Real}, context)), context));
    CHECK(joined_change.kind() == ResultKind::Value && joined_change.conditions().empty());
    CHECK(equal(joined_change.expression(), expr("1", context), context));
    return 0;
}

static int root_coordinate_endpoints() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context);
    for (const char *text : {"sin(sqrt(x))", "sqrt(x)*sin(sqrt(x))", "atan(sqrt(x))",
                            "x^(1/3)", "x^2*sqrt(x^3)", "1/(1+x^(1/3))",
                            "1/(1+sign(x)*abs(x)^(1/3))", "1/(4-x^2)^(5/2)"}) {
        const auto source = expr(text, context);
        const auto answer = take(calculus::antiderivative(source, x, context), text);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(conditions_at(answer, x, zero, context));
        CHECK(std::isfinite(value_at(answer.expression(), x, zero, context)));
    }
    struct Mobius { const char *source; const char *endpoint; const char *pole; };
    for (const auto &sample : {
            Mobius{"sqrt((3*x+2)/(x+4))", "-2/3", "-4"},
            Mobius{"sqrt((5*x+1)/(x+3))", "-1/5", "-3"}}) {
        const auto source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        const auto endpoint = expr(sample.endpoint, context);
        CHECK(conditions_at(answer, x, endpoint, context));
        CHECK(std::isfinite(value_at(answer.expression(), x, endpoint, context)));
        CHECK(!conditions_at(answer, x, expr(sample.pole, context), context));
    }
    const auto constant_quotient = take(calculus::antiderivative(
        expr("sqrt((2*x+4)/(x+2))", context), x, context));
    CHECK(!conditions_at(constant_quotient, x, expr("-2", context), context));
    const auto ordinary = expr("x^(1/3)", context);
    const auto negative = expr("-8", context);
    const auto nonreal = take(primitive(ordinary, {x, negative, BindingDomain::Real}, context));
    const auto invalid = calculus::evaluate_real(nonreal, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    const auto signed_root = expr("1/(1+sign(x)*abs(x)^(1/3))", context);
    for (int sign : {-1, 1}) {
        const auto coordinate = sign > 0 ? x : take(negate(x, context));
        Context chart({}, {}, take(Assumptions::create({{coordinate, Property::Positive}}, context)));
        const auto answer = take(calculus::antiderivative(signed_root, x, chart));
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        const auto point = expr(sign > 0 ? "8" : "-8", context), h = expr("1/100000", context);
        CHECK(conditions_at(answer, x, point, context));
        const double slope = (value_at(answer.expression(), x, take(add(point, h, context)), context) -
            value_at(answer.expression(), x, take(subtract(point, h, context)), context)) / 0.00002;
        CHECK(std::abs(slope - value_at(signed_root, x, point, context)) < 1e-7);
    }
    const auto zero_square = expr("1/(1+sqrt((x-2)^2))", context);
    const auto square_answer = take(calculus::antiderivative(zero_square, x, context));
    const auto center = expr("2", context), h = expr("1/100000", context);
    CHECK(conditions_at(square_answer, x, center, context));
    const double center_value = value_at(square_answer.expression(), x, center, context);
    CHECK(std::abs(value_at(square_answer.expression(), x, take(add(center, h, context)), context) -
        center_value) < 0.00002);
    CHECK(std::abs(value_at(square_answer.expression(), x, take(subtract(center, h, context)), context) -
        center_value) < 0.00002);
    const auto joined = take(calculus::antiderivative(expr("1/(2+sqrt((x-2)^2))", context), x, context));
    const double joined_center = value_at(joined.expression(), x, center, context);
    CHECK(conditions_at(joined, x, center, context));
    CHECK(std::abs(value_at(joined.expression(), x, take(add(center, h, context)), context) -
        joined_center) < 0.00002);
    CHECK(std::abs(value_at(joined.expression(), x, take(subtract(center, h, context)), context) -
        joined_center) < 0.00002);
    const auto bounded_root = expr("sqrt(-x^2+4*x-3)/(x+2)", context);
    const auto bounded_answer = take(calculus::antiderivative(bounded_root, x, context));
    for (const char *text : {"1", "3"}) {
        const auto endpoint = expr(text, context);
        CHECK(conditions_at(bounded_answer, x, endpoint, context));
        CHECK(std::isfinite(value_at(bounded_answer.expression(), x, endpoint, context)));
    }
    return 0;
}

static int source_chart_endpoints() {
    Context base;
    const auto x = expr("x", base), a = expr("a", base);
    for (const auto sign : {Property::Positive, Property::Negative}) {
        Context context({}, {}, take(Assumptions::create(
            {{x, Property::Real}, {a, Property::Finite}, {a, sign}}, base)));
        const auto source = expr("sqrt((a+x)/(a-x))", context);
        const auto answer = take(calculus::antiderivative(source, x, context));
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(identity(source, x, answer, context));
        const auto endpoint = expr("-a", context);
        CHECK(conditions_at(answer, x, endpoint, context));
        const auto value = take(semantics::simplify(at(answer.expression(), x, endpoint, context), context));
        CHECK(value.conditions().empty());
        CHECK(take(semantics::query(value.expression(), Property::Finite, context)).verdict() == Verdict::Proven);
        for (const char *magnitude : {"2", "5"}) {
            auto parameter = expr(magnitude, base);
            if (sign == Property::Negative) parameter = take(negate(parameter, base));
            const auto primitive = at(answer.expression(), a, parameter, base);
            const auto center = take(negate(parameter, base));
            const auto step = take(divide(parameter, expr("100000000", base), base));
            CHECK(std::abs(one_sided_slope(primitive, x, center, step, base)) < 1e-3);
        }
        CHECK(!conditions_at(answer, x, a, context));
    }
    Context real({}, {}, take(Assumptions::create({{x, Property::Real}}, base)));
    for (const char *text : {"sqrt(1-x^2)*asin(x)", "sqrt(1-x^2)*acos(x)"}) {
        const auto source = expr(text, real);
        const auto answer = take(calculus::antiderivative(source, x, real), text);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(identity(source, x, answer, real));
        for (const char *point : {"-1", "1"}) {
            const auto endpoint = expr(point, real);
            CHECK(conditions_at(answer, x, endpoint, real));
            CHECK(std::isfinite(value_at(answer.expression(), x, endpoint, real)));
            const auto step = expr(point[0] == '-' ? "1/100000000" : "-1/100000000", real);
            CHECK(std::abs(one_sided_slope(answer.expression(), x, endpoint, step, real)) < 1e-3);
        }
    }
    const auto holed = take(calculus::antiderivative(expr("asin(x)/sqrt(1-x^2)", real), x, real));
    CHECK(!conditions_at(holed, x, expr("-1", real), real));
    CHECK(!conditions_at(holed, x, expr("1", real), real));
    struct Pole { const char *source; const char *point; };
    for (const Pole sample : {Pole{"1/((x+2)*sqrt(9-x^2))", "-2"},
                             Pole{"1/((x+5)*sqrt(9-(x-3)^2/16))", "-5"}}) {
        const auto source = expr(sample.source, real), pole = expr(sample.point, real);
        const auto request = take(primitive(source, {x, pole, BindingDomain::Real}, real));
        const auto invalid = calculus::evaluate_real(request, real);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    return 0;
}

static int trigonometric_chart_endpoints() {
    struct Sample {
        const char *source;
        const char *rate;
        const char *phase;
        const char *poles[2];
        const char *period_increment = nullptr;
        const char *chart_derivative = "0";
    };
    const Sample samples[] = {
        {"sin(x)/(1+sin(x))", "1", "0", {"-acos(-1)/2", "3*acos(-1)/2"}},
        {"sin(x)*cos(x)/(sin(x)+cos(x))", "1", "0", {"-acos(-1)/4", "3*acos(-1)/4"}},
        {"sin(-3*x+2)/(1+sin(-3*x+2))", "-3", "2", {"-acos(-1)/2", "3*acos(-1)/2"}},
        {"sin(2*x+1)*cos(2*x+1)/(sin(2*x+1)+cos(2*x+1))", "2", "1", {"-acos(-1)/4", "3*acos(-1)/4"}},
        {"2*sin(3*x)*cos(3*x)/(2*sin(3*x)+3*cos(3*x))", "3", "0",
            {"atan(-3/2)", "atan(-3/2)+acos(-1)"}},
        {"1/(2+cos(3*x+acos(-1)/2))", "3", "acos(-1)/2", {}, "2*acos(-1)/(3*sqrt(3))", "1"}
    };
    for (const auto &sample : samples) {
        Context base;
        const auto x = expr("x", base);
        Context context({}, {}, take(Assumptions::create({{x, Property::Real}}, base)));
        const auto source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(identity(source, x, answer, context));
        const auto rate = expr(sample.rate, context), phase = expr(sample.phase, context);
        const auto coordinate = [&](const char *angle) {
            return take(divide(take(subtract(expr(angle, context), phase, context)), rate, context));
        };
        for (const char *angle : {"-acos(-1)", "acos(-1)", "3*acos(-1)"}) {
            const auto point = coordinate(angle);
            CHECK(conditions_at(answer, x, point, context));
            CHECK(std::isfinite(value_at(answer.expression(), x, point, context)));
            const auto expected = expr(sample.chart_derivative, context);
            CHECK(derivative_at(answer.expression(), x, point, expected, context));
        }
        for (const char *angle : sample.poles) {
            if (!angle) continue;
            const auto point = coordinate(angle);
            const auto denominator = at(take(source.child(1)), x, point, context);
            Context pole({}, {}, take(Assumptions::create({{denominator, Property::Nonzero, false}}, context)));
            CHECK(!conditions_at(answer, x, point, pole));
        }
        if (sample.period_increment) {
            const auto first = coordinate("0"), second = coordinate("2*acos(-1)");
            CHECK(conditions_at(answer, x, first, context));
            CHECK(conditions_at(answer, x, second, context));
            const auto increment = take(subtract(at(answer.expression(), x, second, context),
                at(answer.expression(), x, first, context), context));
            CHECK(equal(increment, expr(sample.period_increment, context), context));
        }
    }
    return 0;
}

static int harmonic_winding() {
    Context base;
    const auto x = expr("x", base);
    Context real({}, {}, take(Assumptions::create({{x, Property::Real}}, base)));
    struct Sample { const char *body; const char *phase; const char *rate; const char *increment; };
    const Sample samples[] = {
        {"1/(1+cos(x)^2)", "0", "1", "acos(-1)/sqrt(2)"},
        {"1/(-2-cos(x)^2)", "0", "1", "-acos(-1)/sqrt(6)"},
        {"3/(2+sin(1-3*x)^2)", "1", "-3", "-acos(-1)/sqrt(6)"},
        {"1/(3+2*sin(2*x)*cos(2*x))", "0", "2", "acos(-1)/(2*sqrt(8))"}
    };
    for (const auto &sample : samples) {
        const auto body = expr(sample.body, real);
        const auto request = take(primitive(body, {x, x, BindingDomain::Real}, real));
        const auto answer = take(calculus::evaluate_real(request, real), sample.body);
        CHECK(answer.kind() == ResultKind::Value && answer.conditions().empty());
        const auto rate = expr(sample.rate, real), phase = expr(sample.phase, real);
        const auto coordinate = [&](const char *angle) {
            return take(divide(take(subtract(expr(angle, real), phase, real)), rate, real));
        };
        const auto first = coordinate("0"), second = coordinate("acos(-1)");
        const auto expected = value_at(expr(sample.increment, real), x, first, real);
        const auto increment = value_at(answer.expression(), x, second, real) -
            value_at(answer.expression(), x, first, real);
        CHECK(std::abs(increment - expected) < 1e-12);
        for (const auto *cut : {"-acos(-1)", "acos(-1)/2", "acos(-1)", "3*acos(-1)"}) {
            const auto point = coordinate(cut);
            const auto slope = value_at(body, x, point, real);
            for (const auto *step : {"-1/1000000", "1/1000000"})
                CHECK(std::abs(one_sided_slope(answer.expression(), x, point, expr(step, real), real) - slope) < 1e-6);
        }
    }
    return 0;
}

static int coordinate_degenerations() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context);
    for (const char *text : {"sin(sqrt(a*x+4))", "exp(a*x)/(1+exp(3*a*x/2))",
                            "1/((x+3)*sqrt(a*x^2+x+4))"}) {
        const auto source = expr(text, context);
        const auto answer = take(calculus::antiderivative(source, x, context), text);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        for (const char *parameter : {"-2", "0", "2", "1/16", "-1/9"}) {
            Context numeric;
            const auto radius = expr(parameter, numeric), point = expr("1/2", numeric), h = expr("1/100000", numeric);
            const auto body = at(source, a, radius, numeric), primitive = at(answer.expression(), a, radius, numeric);
            for (const auto &condition : answer.conditions()) {
                const auto subject = at(at(condition.subject, a, radius, numeric), x, point, numeric);
                const auto evaluated = condition.property == Property::Truth ? subject :
                    take(approximate(subject, 30, numeric));
                const auto proof = take(semantics::query(evaluated, condition.property, numeric));
                CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
            }
            const double slope = (value_at(primitive, x, take(add(point, h, numeric)), numeric) -
                value_at(primitive, x, take(subtract(point, h, numeric)), numeric)) / 0.00002;
            CHECK(std::abs(slope - value_at(body, x, point, numeric)) < 1e-7);
            if (source.function() == Function::Sin && !take(numeric_equal(radius, expr("0", numeric), numeric))) {
                const auto endpoint = take(divide(expr("-4", numeric), radius, numeric));
                for (const auto &condition : answer.conditions()) {
                    const auto subject = at(at(condition.subject, a, radius, numeric), x, endpoint, numeric);
                    const auto evaluated = condition.property == Property::Truth ? subject :
                        take(approximate(subject, 30, numeric));
                    CHECK(take(semantics::query(evaluated, condition.property, numeric)).verdict() ==
                        (condition.truth ? Verdict::Proven : Verdict::Disproven));
                }
                const bool increasing = value_at(radius, x, point, numeric) > 0;
                const auto delta = expr(increasing ? "1/100000000" : "-1/100000000", numeric);
                const double boundary = value_at(primitive, x, endpoint, numeric);
                CHECK(std::isfinite(boundary));
                const double one_sided = (value_at(primitive, x, take(add(endpoint, delta, numeric)), numeric) -
                    boundary) / (increasing ? 1e-8 : -1e-8);
                CHECK(std::abs(one_sided - value_at(body, x, endpoint, numeric)) < 1e-3);
            }
        }
    }
    const auto source = expr("sqrt((2*x+4)/(x+2))", context);
    const auto request = take(primitive(source, {x, expr("-2", context), BindingDomain::Real}, context));
    const auto invalid = calculus::evaluate_real(request, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    return 0;
}

static int nary_rational_cancellation() {
    Context context;
    const auto z = expr("z", context), a = expr("a", context);
    const auto first = take(add({z, expr("1", context), expr("2", context)}, context));
    const auto second = take(add({z, expr("-1", context), expr("-2", context)}, context));
    const auto product = take(multiply({a, first, second}, context));
    const auto difference = take(add({product, expr("-a*z^2", context), expr("9*a", context)}, context));
    const auto ring = take(algebra::algebraize({difference}, {z, a},
        algebra::AlgebraizationPolicy::PolynomialAtoms, context));
    CHECK(ring.has_value());
    const auto polynomial = take(algebra::multivariate_polynomial(ring->expressions.front(),
        ring->variables, algebra::MonomialOrder::Lex, context));
    CHECK(polynomial.has_value());
    CHECK(equal(*polynomial, expr("0", context), context));
    const auto quotient = take(divide(at(product, a, expr("1", context), context),
        expr("z^2-9", context), context));
    const auto cancelled = take(algebra::cancel(quotient, context));
    CHECK(equal(cancelled.expression(), expr("1", context), context));
    CHECK(conditions_at(cancelled, z, expr("0", context), context));
    CHECK(!conditions_at(cancelled, z, expr("3", context), context));
    CHECK(!conditions_at(cancelled, z, expr("-3", context), context));
    for (const auto &source : {
            take(add({expr("sin(z)", context), expr("exp(z)", context), expr("ln(z)", context)}, context)),
            take(multiply({z, z, expr("ln(z)", context)}, context))}) {
        const auto answer = take(calculus::antiderivative(source, z, context));
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(identity(source, z, answer, context));
    }
    return 0;
}

static int sparse_rational_families() {
    const char *sources[] = {
        "(13*z^12+5*z^4+1)/(z^13+z^5+z+7)",
        "1/(z*(z^3+4))", "1/(z*(z^10+3))", "1/(z*(z^17+2))",
        "1/(z*(z^5+2)^3)", "1/(z*(z^12+3)^2)",
        "1/((z^2-1)*(z-1)^2)",
        "(2*z+1)/((z^2+z+3)^4*(z^2+2))",
        "(z^2-2)/(z^4+3*z^2+4)", "(z^2+2)/(z^4+3*z^2+4)",
        "(z^2-2)/(z^4+4*z^2+4)", "(z^2+2)/(z^4-4*z^2+4)",
        "(z^2-2)/(z^4-5*z^2+4)", "(z^2+2)/(z^4-5*z^2+4)",
        "1/(z^4+3*z^2+4)"
    };
    for (const char *text : sources) {
        Context context;
        const auto z = expr("z", context), source = expr(text, context);
        const auto answer = take(calculus::antiderivative(source, z, context), text);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        if (!remaining.empty()) std::fprintf(stderr, "unresolved sparse rational: %s\n", text);
        CHECK(remaining.empty());
        CHECK(identity(source, z, answer, context));
        for (const char *coordinate : {"-3", "1/4", "3"}) {
            const auto point = expr(coordinate, context), h = expr("1/100000", context);
            CHECK(conditions_at(answer, z, point, context));
            const double slope = (value_at(answer.expression(), z, take(add(point, h, context)), context) -
                value_at(answer.expression(), z, take(subtract(point, h, context)), context)) / 0.00002;
            const double expected = value_at(source, z, point, context);
            CHECK(std::isfinite(slope));
            CHECK(std::abs(slope - expected) < 1e-7 * (1 + std::abs(expected)));
        }
        if (std::string_view(text).find("z^4") != std::string_view::npos) {
            const auto zero = expr("0", context);
            CHECK(conditions_at(answer, z, zero, context));
            CHECK(std::isfinite(value_at(answer.expression(), z, zero, context)));
            const auto change = take(calculus::evaluate_real(take(derivative(answer.expression(),
                {z, zero, BindingDomain::Real}, context)), context));
            CHECK(change.kind() != ResultKind::Unevaluated);
            CHECK(equal(change.expression(), at(source, z, zero, context), context));
        }
    }
    return 0;
}

static int rational_parameter_strata() {
    struct Pole { const char *parameter; const char *point; };
    struct Sample {
        const char *source;
        std::initializer_list<const char *> parameters;
        std::initializer_list<Pole> poles{};
    };
    const Sample samples[] = {
        {"1/(z*(z^7+a))", {"-2", "0", "2", "3", "5"}},
        {"1/(z*(z^9+a)^3)", {"-2", "0", "2", "3", "5"}},
        {"(2*z+1)/(z^2+a)", {"-2", "0", "2", "3", "5"}},
        {"(z^3+a*z+2*z+1)/(z^2+a)", {"-2", "0", "2", "3", "5"}},
        {"1/(a*z^2+2*z+3)", {"-1", "0", "1/3", "1", "2"}, {{"-1", "3"}}},
        {"a/(z^2+2*z+3)", {"-2", "0", "2"}},
        {"a/(z^2+2*z+1)", {"-2", "0", "2"}, {{"0", "-1"}, {"2", "-1"}}},
        {"(2*z+3)/(z^2+2*z+a)^3", {"-2", "0", "3/4", "1", "2", "3"}},
        {"(z^2-1)/(z^4+4*z^3+(6+a)*z^2+4*z+1)", {"-16", "-1", "0", "1", "4"}},
        {"(3*z^2-3)/(2*z^4+8*z^3+(12+2*a)*z^2+8*z+2)", {"-16", "-1", "0", "1", "4"}, {{"0", "-1"}}},
        {"(z^2-a)/(z^4+3*z^2+a^2)", {"-2", "0", "2", "3/2", "3"}, {{"0", "0"}}}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto z = expr("z", context), a = expr("a", context), source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, z, context), sample.source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        if (!remaining.empty()) std::fprintf(stderr, "unresolved rational strata: %s\n", sample.source);
        CHECK(remaining.empty());
        for (const char *parameter : sample.parameters) {
            Context numeric;
            const auto scalar = expr(parameter, numeric), point = expr("4", numeric), h = expr("1/100000", numeric);
            const auto primitive = at(answer.expression(), a, scalar, numeric);
            const auto body = at(source, a, scalar, numeric);
            for (const auto &condition : answer.conditions()) {
                const auto subject = at(at(condition.subject, a, scalar, numeric), z, point, numeric);
                const auto exact = take(semantics::query(subject, condition.property, numeric));
                if (exact.verdict() != Verdict::Undetermined && exact.conditions().empty()) {
                    CHECK(exact.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
                    continue;
                }
                const auto evaluated = condition.property == Property::Truth ? subject :
                    take(approximate(subject, 30, numeric));
                const auto proof = take(semantics::query(evaluated, condition.property, numeric));
                CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
            }
            const double slope = (value_at(primitive, z, take(add(point, h, numeric)), numeric) -
                value_at(primitive, z, take(subtract(point, h, numeric)), numeric)) / 0.00002;
            const double expected = value_at(body, z, point, numeric);
            CHECK(std::isfinite(slope));
            CHECK(std::abs(slope - expected) < 1e-7 * (1 + std::abs(expected)));
        }
        for (const auto &pole : sample.poles) {
            const std::vector<Rule> values{take(rule(a, expr(pole.parameter, context), context)),
                take(rule(z, expr(pole.point, context), context))};
            bool excluded = false;
            try {
                for (const auto &condition : answer.conditions()) {
                    const auto specialized = take(semantics::substitute(condition, values, context));
                    const auto proof = take(semantics::query(specialized, context));
                    if (proof.verdict() == Verdict::Disproven && proof.conditions().empty()) {
                        excluded = true;
                        break;
                    }
                }
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                excluded = true;
            }
            CHECK(excluded);
        }
    }
    return 0;
}

static int repeated_quadratic_rays() {
    struct Sample { const char *source; const char *points[2]; const char *poles[2]; };
    const Sample samples[] = {
        {"1/((z+3)*sqrt(z^2/16+z+4))", {"-9", "0"}, {"-8", "-3"}},
        {"1/((z+2)*sqrt(z^2/9+2*z+9))", {"-12", "0"}, {"-9", "-2"}}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto z = expr("z", context), source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, z, context));
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        for (const char *coordinate : sample.points) {
            const auto point = expr(coordinate, context);
            CHECK(conditions_at(answer, z, point, context));
            const auto request = take(derivative(answer.expression(), {z, point, BindingDomain::Real}, context));
            const auto change = take(calculus::evaluate_real(request, context));
            CHECK(change.kind() != ResultKind::Unevaluated);
            CHECK(equal(change.expression(), at(source, z, point, context), context));
        }
        for (const char *coordinate : sample.poles)
            CHECK(!conditions_at(answer, z, expr(coordinate, context), context));
    }
    return 0;
}

static int quadratic_parameter_charts() {
    Context context;
    const auto z = expr("z", context), a = expr("a", context);
    const auto source = expr("1/((z+2)*sqrt(a*z^2+2*z+9))", context);
    const auto answer = take(calculus::antiderivative(source, z, context));
    std::vector<Expression> remaining;
    obligations(answer.expression(), remaining);
    CHECK(remaining.empty());
    Context real({}, {}, take(Assumptions::create({{a, Property::Real}, {z, Property::Real}}, context)));
    for (const auto *text : {"1/((z+2)*sqrt(a*z^2+2*z+9))", "1/((z+3)*sqrt(a*z^2+z+4))"}) {
        const auto body = expr(text, real);
        const auto result = take(calculus::evaluate_real(
            take(primitive(body, {z, z, BindingDomain::Real}, real)), real));
        CHECK(result.kind() == ResultKind::Conditional);
        const auto denominator = take(body.child(1));
        const auto linear = take(denominator.child(0)), q = take(take(denominator.child(1)).child(0));
        Context domain({}, {}, take(Assumptions::create({{linear, Property::Nonzero}, {q, Property::Positive}}, real)));
        for (const auto &condition : result.conditions()) {
            const auto proof = take(semantics::query(condition, domain));
            CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        }
    }
    struct Sample { const char *parameter; const char *point; };
    for (const Sample sample : {Sample{"-2", "0"}, {"0", "0"}, {"2", "0"},
                               {"1/9", "0"}, {"1/9", "-12"}, {"-5/4", "0"},
                               {"2", "-1"}, {"-2", "1"}, {"0", "-3"}, {"2", "-3"}}) {
        Context numeric;
        const auto scalar = expr(sample.parameter, numeric), point = expr(sample.point, numeric);
        const auto h = expr("1/100000", numeric);
        const auto primitive = at(answer.expression(), a, scalar, numeric);
        const auto body = at(source, a, scalar, numeric);
        for (const auto &condition : answer.conditions()) {
            const auto subject = at(at(condition.subject, a, scalar, numeric), z, point, numeric);
            const auto evaluated = condition.property == Property::Truth ? subject :
                take(approximate(subject, 30, numeric));
            const auto proof = take(semantics::query(evaluated, condition.property, numeric));
            CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
        }
        const double slope = (value_at(primitive, z, take(add(point, h, numeric)), numeric) -
            value_at(primitive, z, take(subtract(point, h, numeric)), numeric)) / 0.00002;
        CHECK(std::isfinite(slope));
        CHECK(std::abs(slope - value_at(body, z, point, numeric)) < 1e-7);
    }
    for (const char *point : {"-2", "-9"}) {
        const auto coordinate = expr(point, context), coefficient = expr("1/9", context);
        const std::vector<Rule> rules{take(rule(a, coefficient, context)), take(rule(z, coordinate, context))};
        bool excluded = false;
        for (const auto &condition : answer.conditions()) {
            const auto specialized = semantics::substitute(condition, rules, context);
            if (!specialized) {
                CHECK(specialized.error().code == ErrorCode::Domain);
                excluded = true;
                break;
            }
            const auto proof = semantics::query(specialized.value(), context);
            if (!proof) {
                CHECK(proof.error().code == ErrorCode::Domain);
                excluded = true;
                break;
            }
            if (proof.value().verdict() == Verdict::Disproven) { excluded = true; break; }
        }
        CHECK(excluded);
        const auto specialized = at(source, a, coefficient, context);
        const auto request = take(primitive(specialized, {z, coordinate, BindingDomain::Real}, context));
        const auto invalid = calculus::evaluate_real(request, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    const auto repeated = expr("1/(sqrt(z^2+2*z+1)*(2*z+2))", context);
    const auto rays = take(calculus::antiderivative(repeated, z, context));
    CHECK(rays.kind() != ResultKind::Unevaluated);
    CHECK(!conditions_at(rays, z, expr("-1", context), context));
    for (const char *point : {"-2", "0"}) {
        const auto coordinate = expr(point, context);
        CHECK(conditions_at(rays, z, coordinate, context));
        CHECK(derivative_at(rays.expression(), z, coordinate, at(repeated, z, coordinate, context), context));
    }
    return 0;
}

static int quadratic_half_powers() {
    struct Sample { const char *source; const char *parameter; const char *points[2]; };
    const Sample samples[] = {
        {"1/(a^2-x^2)^(5/2)", "2", {"0", "1"}},
        {"1/(a^2-x^2)^(5/2)", "-2", {"0", "-1"}},
        {"3/(a^2-4*(x-3)^2)^(7/2)", "-3", {"3", "4"}},
        {"1/(x^2-a^2)^(5/2)", "-2", {"-3", "3"}},
        {"1/(2*x^2+4*x+a^2)^(3/2)", "2", {"-1", "1"}},
        {"1/(x^2+a)^(7/2)", "-1", {"-2", "2"}},
        {"1/(x^2+a)^(7/2)", "0", {"-2", "2"}},
        {"1/(x^2+a)^(7/2)", "1", {"0", "2"}},
        {"1/(x^2+2*x+1)^(5/2)", "0", {"-2", "0"}}
    };
    for (const auto &sample : samples) {
        Context setup;
        const auto x = expr("x", setup), a = expr("a", setup);
        Context context({}, {}, take(Assumptions::create(
            {{x, Property::Real}, {a, Property::Real}}, setup)));
        const auto source = expr(sample.source, context);
        const auto request = take(primitive(source, {x, x, BindingDomain::Real}, context));
        const auto answer = take(calculus::evaluate_real(request, context), sample.source);
        if (answer.kind() == ResultKind::Unevaluated)
            std::fprintf(stderr, "unresolved primitive: %s\n", sample.source);
        CHECK(answer.kind() != ResultKind::Unevaluated);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        Context numeric;
        const auto parameter = expr(sample.parameter, numeric), h = expr("1/100000", numeric);
        const auto body = at(source, a, parameter, numeric);
        const auto result = at(answer.expression(), a, parameter, numeric);
        for (const char *text : sample.points) {
            const auto point = expr(text, numeric);
            for (const auto &condition : answer.conditions()) {
                const auto subject = at(at(condition.subject, a, parameter, numeric), x, point, numeric);
                const auto evaluated = condition.property == Property::Truth ? subject :
                    take(approximate(subject, 30, numeric));
                CHECK(take(semantics::query(evaluated, condition.property, numeric)).verdict() ==
                    (condition.truth ? Verdict::Proven : Verdict::Disproven));
            }
            const double slope = (value_at(result, x, take(add(point, h, numeric)), numeric) -
                value_at(result, x, take(subtract(point, h, numeric)), numeric)) / 0.00002;
            const double expected = value_at(body, x, point, numeric);
            CHECK(std::isfinite(slope));
            CHECK(std::abs(slope - expected) < 1e-7 * (1 + std::abs(expected)));
            const auto derivative = take(calculus::evaluate_real(take(lmcas::derivative(
                result, {x, point, BindingDomain::Real}, numeric)), numeric));
            CHECK(derivative.kind() != ResultKind::Unevaluated);
            CHECK(equal(derivative.expression(), at(body, x, point, numeric), numeric));
        }
    }
    Context context;
    const auto x = expr("x", context), a = expr("a", context);
    const auto source = expr("1/(a^2-x^2)^(5/2)", context);
    for (const char *text : {"-2", "2", "3"}) {
        const auto body = at(source, a, expr("2", context), context);
        const auto request = take(primitive(body, {x, expr(text, context), BindingDomain::Real}, context));
        const auto invalid = calculus::evaluate_real(request, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    const auto empty = at(source, a, expr("0", context), context);
    const auto request = take(primitive(empty, {x, expr("0", context), BindingDomain::Real}, context));
    const auto invalid = calculus::evaluate_real(request, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    return 0;
}

static int polynomial_radicals() {
    const char *sources[] = {
        "x/sqrt(1-x^2)",
        "x^3/sqrt(1-x^2)",
        "(x^5+2*x^3-3*x)/sqrt(1-x^2)",
        "x^3*(1-x^2)^(-1/2)",
        "x^3*sqrt(1-x^2)/(1-x^2)",
        "(sqrt(1-x^2)/(1-x^2))*(x^5+2*x^3-3*x)",
        "x^9/sqrt(1-x^2)",
        "((x-2)^7+3*(x-2)^3)/sqrt(9-4*(x-2)^2)",
        "(x^4+2*x+1)/sqrt(4-x^2)"
    };
    for (const auto *source : sources) {
        Context setup;
        const auto x = expr("x", setup);
        Context context({}, {}, take(Assumptions::create({{x, Property::Real}}, setup)));
        const auto input = expr(source, context);
        const auto answer = take(calculus::antiderivative(input, x, context), source);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(answer.kind() != ResultKind::Unevaluated);
        CHECK(identity(input, x, answer, context));
        const bool shifted = std::string_view(source).find("x-2") != std::string_view::npos;
        for (const auto *point_text : {"-1/2", "0", "1/2"}) {
            Context numeric;
            auto point = expr(point_text, numeric);
            if (shifted) point = take(add(point, expr("2", numeric), numeric));
            CHECK(conditions_at(answer, x, point, numeric));
            const auto derivative = take(calculus::evaluate_real(take(lmcas::derivative(
                answer.expression(), {x, point, BindingDomain::Real}, numeric)), numeric));
            CHECK(derivative.kind() != ResultKind::Unevaluated);
            CHECK(equal(derivative.expression(), at(input, x, point, numeric), numeric));
        }
    }
    return 0;
}

static int algebraic_extensions() {
    struct Sample { const char *source; const char *points[3]; const char *excluded; };
    const Sample samples[] = {
        {"(5*x^3+2)/(2*sqrt(x^3+1))", {"0", "1", "2"}, "-1"},
        {"(x^3-3*x^2-2)/(2*(x-1)^2*sqrt(x^3+1))", {"0", "1/2", "2"}, "1"},
        {"-3*x^2/(2*(x^3+1)^(3/2))", {"0", "1", "2"}, "-2"},
        {"3*x^3/(2*sqrt(x^2*(x^3+1)))", {"-1/2", "1", "2"}, "0"},
        {"(2*x^3-3*x^2-1)/(2*(x-1)^2*sqrt((x^3+1)/(x-1)))", {"-2", "2", "3"}, "0"},
        {"(7*x^4+3)/(3*(x^4+1)^(2/3))", {"-1", "0", "1"}, nullptr},
        {"4*x^3/(3*(x^4+1)^(2/3)*(1+(x^4+1)^(1/3)))", {"-1", "0", "1"}, nullptr},
        {"(1+4*x^3/(3*(x^4+1)^(2/3)))/(x+(x^4+1)^(1/3))", {"-1", "0", "1"}, nullptr},
        {"2*x/sqrt(x^4+1)", {"-1", "0", "1"}, nullptr},
        {"2*x/sqrt(1-x^4)", {"-1/2", "0", "1/2"}, "1"},
        {"(3*x^2+1)/(2*sqrt(x^3+x+1)*(1+sqrt(x^3+x+1)))", {"-1/2", "0", "1"}, "-1"}
    };
    Context context;
    const auto x = expr("x", context);
    for (const auto &sample : samples) {
        const auto source = expr(sample.source, context);
        const auto decision = take(calculus::elementary_integral(source, x, context), sample.source);
        if (!decision || !std::holds_alternative<semantics::Result>(*decision))
            std::fprintf(stderr, "missing algebraic primitive: %s\n", sample.source);
        CHECK(decision && std::holds_alternative<semantics::Result>(*decision));
        const auto &result = std::get<semantics::Result>(*decision);
        CHECK(result.kind() != ResultKind::Unevaluated);
        CHECK(check_slopes(source, x, result, result.expression(), sample.points) == 0);
        if (sample.excluded) CHECK(!conditions_at(result, x, expr(sample.excluded, context), context));
    }
    const auto exact = expr(samples[0].source, context);
    const auto ordinary = take(calculus::antiderivative(exact, x, context));
    CHECK(ordinary.kind() != ResultKind::Unevaluated);
    CHECK(derivative_at(ordinary.expression(), x, expr("2", context), expr("7", context), context));

    struct Obstruction { const char *source; const char *radicand; bool first_kind; };
    for (const auto &sample : {
        Obstruction{"1/sqrt(x^3-x)", "x^3-x", true},
        Obstruction{"1/sqrt(1-x^4)", "1-x^4", true},
        Obstruction{"x/sqrt(x^3-x)", "x^3-x", false},
        Obstruction{"x^2/sqrt(x^4+1)", "x^4+1", false}
    }) {
        const auto source = expr(sample.source, context);
        const auto decision = take(calculus::elementary_integral(source, x, context), sample.source);
        CHECK(decision && std::holds_alternative<calculus::AlgebraicObstruction>(*decision));
        const auto &proof = std::get<calculus::AlgebraicObstruction>(*decision);
        CHECK(proof.index == 2 && proof.character == 1 && proof.first_kind == sample.first_kind);
        Context local({}, {}, take(Assumptions::create(proof.conditions, context)));
        const auto p = expr(sample.radicand, local);
        CHECK(equal(proof.radicand, p, local));
        CHECK(take(semantics::query(p, Property::Positive, local)).verdict() == Verdict::Proven);
        CHECK(equal(proof.candidate, expr("0", local), local));
        CHECK(equal(take(multiply(proof.residual, proof.basis, local)),
            take(multiply(source, proof.basis, local)), local));
    }
    struct Sheet { const char *root; const char *slope; };
    for (const auto &sheet : {Sheet{"root_of(0,x^2-x^3-1,2*x)", "-2"},
                              Sheet{"root_of(1,x^2-x^3-1,2*x)", "2"}}) {
        const auto y = expr(sheet.root, context);
        const auto shifted = take(add(y, x, context));
        const auto differential = take(divide(expr("3*x^2", context), take(multiply(
            expr("2", context), shifted, context)), context));
        const auto decision = take(calculus::elementary_integral(differential, x, context));
        CHECK(decision && std::holds_alternative<semantics::Result>(*decision));
        CHECK(derivative_at(std::get<semantics::Result>(*decision).expression(), x,
            expr("2", context), expr(sheet.slope, context), context));
    }
    const auto cubic = take(calculus::elementary_integral(expr("1/(x^4+1)^(2/3)", context), x, context));
    CHECK(cubic && std::holds_alternative<calculus::AlgebraicObstruction>(*cubic));
    const auto &branch = std::get<calculus::AlgebraicObstruction>(*cubic);
    CHECK(branch.first_kind && branch.index == 3 && branch.character == 1);
    CHECK(equal(at(branch.residual, x, expr("0", context), context), expr("1", context), context));

    const auto mixed = expr("(5*x^3+4)/(2*sqrt(x^3+1))", context);
    const auto result = take(calculus::elementary_integral(mixed, x, context));
    CHECK(result && std::holds_alternative<calculus::AlgebraicObstruction>(*result));
    const auto &proof = std::get<calculus::AlgebraicObstruction>(*result);
    CHECK(proof.first_kind);
    CHECK(derivative_at(proof.candidate, x, expr("2", context), expr("7", context), context));
    CHECK(equal(at(proof.residual, x, expr("2", context), context), expr("1/3", context), context));

    const auto repeated = expr("(x^3-x^2-4*x)/(2*(x-1)^2*sqrt(x^3+1))", context);
    const auto reduced = take(calculus::elementary_integral(repeated, x, context));
    CHECK(reduced && std::holds_alternative<calculus::AlgebraicObstruction>(*reduced));
    const auto &remainder = std::get<calculus::AlgebraicObstruction>(*reduced);
    CHECK(remainder.first_kind);
    CHECK(equal(at(remainder.residual, x, expr("2", context), context), expr("1/3", context), context));

    for (const char *source : {"1/((x+2)*sqrt(x^3+1))", "1/sqrt((x^3+1)^2)",
                              "1/sqrt(x^3+a)", "1/(sqrt(x^3+1)+sqrt(x^3+2))"})
        CHECK(!take(calculus::elementary_integral(expr(source, context), x, context), source));
    return 0;
}

static int elliptic_primitives() {
    struct Sample { const char *source; const char *points[3]; const char *excluded; };
    const Sample samples[] = {
        {"1/sqrt(x^3+2*x+1)", {"0", "1", "3"}, "-1"},
        {"(x+2)/sqrt(3-3*x^3)", {"-3", "-1", "0"}, "1"},
        {"x/sqrt(x^3-x)", {"-1/2", "3/2", "3"}, "1/2"},
        {"1/((x+2)*sqrt(x^3+1))", {"-1/2", "1", "4"}, "-1"},
        {"1/((x-2)*sqrt(x^3-x))", {"-1/2", "3/2", "3"}, "2"},
        {"(x^3-x^2-4*x)/(2*(x-1)^2*sqrt(x^3+1))", {"0", "1/2", "2"}, "1"},
        {"x/sqrt(x^2*(x^3+1))", {"-1/2", "1/2", "2"}, "0"},
        {"1/sqrt(1-x^4)", {"-1/2", "0", "3/4"}, "1"},
        {"x^2/sqrt(x^4+1)", {"-2", "0", "2"}, nullptr},
        {"sqrt((x-1)^4+3*(x-1)^2+4)", {"-2", "1", "4"}, nullptr},
        {"(x^2+1)/sqrt(((x-1)^2+1)*((x+1)^2+4))", {"-3", "0", "2"}, nullptr},
        {"1/(sqrt(1-x^2)*sqrt(4-x^2))", {"-1/2", "0", "1/2"}, "3"},
        {"(1+x^2)/sqrt((1-x^2)*(4-x^2))", {"-3", "1/2", "4"}, "3/2"},
        {"1/((1+2*x^2)*sqrt(1-x^4))", {"-1/2", "0", "1/2"}, "2"},
        {"1/sqrt(x*(x-1)*(x-2)*(x-4))", {"-1", "3/2", "5"}, "3"}
    };
    Context context;
    const auto x = expr("x", context);
    for (const auto &sample : samples) {
        const auto source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context), sample.source);
        if (answer.kind() == ResultKind::Unevaluated)
            std::fprintf(stderr, "unresolved elliptic primitive: %s\n", sample.source);
        CHECK(answer.kind() != ResultKind::Unevaluated);
        std::vector<Expression> remaining;
        obligations(answer.expression(), remaining);
        CHECK(remaining.empty());
        CHECK(check_slopes(source, x, answer, answer.expression(), sample.points) == 0);
        if (sample.excluded) CHECK(!conditions_at(answer, x, expr(sample.excluded, context), context));
    }
    const auto higher = expr("(7*x^5+4)/(2*sqrt(x^5+1))", context);
    const auto partial = take(calculus::antiderivative(higher, x, context));
    CHECK(partial.kind() == ResultKind::Unevaluated);
    std::vector<Expression> held;
    obligations(partial.expression(), held);
    CHECK(held.size() == 1);
    const auto residual = take(held.front().child(0));
    CHECK(equal(at(residual, x, expr("0", context), context), expr("1", context), context));
    return 0;
}

static int source_domain_and_failures() {
    Context context;
    const auto x = expr("x", context);
    const auto source = expr("(x^2-1)/(x-1)", context);
    const auto answer = take(calculus::antiderivative(source, x, context));
    CHECK(identity(source, x, answer, context));
    CHECK(conditions_at(answer, x, expr("-1", context), context));
    bool excludes_hole = false;
    for (const auto &condition : answer.conditions()) {
        const auto subject = substitute(condition.subject, take(rule(x, expr("1", context), context)), context);
        if (!subject) {
            CHECK(subject.error().code == ErrorCode::Domain);
            excludes_hole = true;
            continue;
        }
        const auto proof = semantics::query(subject.value(), condition.property, context);
        excludes_hole |= !proof || (proof.value().verdict() != Verdict::Undetermined &&
            (proof.value().verdict() == Verdict::Proven) != condition.truth);
    }
    CHECK(excludes_hole);
    for (const char *text : {"1/(x*(x^6+4))", "x^(1/3)/(x*(sqrt(x)+x^(1/3)))"}) {
        const auto body = expr(text, context);
        const auto request = take(primitive(body, {x, expr("0", context), BindingDomain::Real}, context));
        const auto invalid = calculus::evaluate_real(request, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    const auto hard = expr("1/((x-1)^8*(x^2+1)^5)", context);
    Budget budget;
    budget.max_steps = 10;
    Context limited(budget);
    const auto exhausted = calculus::antiderivative(hard, x, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = calculus::antiderivative(hard, x, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return 0;
}

static int coupled_parameter_strata() {
    Context base;
    const auto x = expr("x", base), a = expr("a", base), b = expr("b", base);
    Context context({}, {}, take(Assumptions::create(
        {{x, Property::Real}, {a, Property::Real}, {b, Property::Real},
         {expr("a-b", base), Property::Zero}, {expr("b-2", base), Property::Zero}}, base)));
    const auto source = expr("1/(x^2+a)", context);
    const auto answer = take(calculus::antiderivative(source, x, context));
    std::vector<Expression> remaining;
    obligations(answer.expression(), remaining);
    CHECK(remaining.empty());
    const std::vector<Rule> parameters{take(rule(a, expr("2", base), base)),
        take(rule(b, expr("2", base), base))};
    const auto specialized = take(substitute(answer.expression(), parameters, base));
    std::vector<semantics::Condition> facts{{x, Property::Real}};
    for (const auto &condition : answer.conditions())
        facts.push_back(take(semantics::substitute(condition, parameters, base)));
    Context local({}, {}, take(Assumptions::create(std::move(facts), base)));
    auto derivative = take(calculus::differentiate(specialized, x, local));
    if (derivative.kind() == ResultKind::Unevaluated)
        derivative = take(calculus::evaluate_real(take(lmcas::derivative(
            specialized, {x, x, BindingDomain::Real}, local)), local));
    CHECK(derivative.kind() != ResultKind::Unevaluated);
    Context proof({}, {}, take(Assumptions::create(derivative.conditions(), local)));
    CHECK(equal(derivative.expression(), expr("1/(x^2+2)", base), proof));
    return 0;
}

int main(int argc, char **argv) {
    const struct { const char *name; int (*run)(); } cases[] = {
        {"rational_families", rational_families},
        {"radical_branches", radical_branches},
        {"symbolic_parameters", symbolic_parameters},
        {"symbolic_repeated_factors", symbolic_repeated_factors},
        {"monomial_substitution", monomial_substitution},
        {"stationary_monomial_charts", stationary_monomial_charts},
        {"trigonometric_families", trigonometric_families},
        {"trigonometric_chart_endpoints", trigonometric_chart_endpoints},
        {"harmonic_winding", harmonic_winding},
        {"partial_fractions", partial_fractions},
        {"exponential_pullback", exponential_pullback},
        {"root_coordinates", root_coordinates},
        {"root_coordinate_endpoints", root_coordinate_endpoints},
        {"source_chart_endpoints", source_chart_endpoints},
        {"coordinate_degenerations", coordinate_degenerations},
        {"nary_rational_cancellation", nary_rational_cancellation},
        {"sparse_rational_families", sparse_rational_families},
        {"rational_parameter_strata", rational_parameter_strata},
        {"repeated_quadratic_rays", repeated_quadratic_rays},
        {"quadratic_parameter_charts", quadratic_parameter_charts},
        {"quadratic_half_powers", quadratic_half_powers},
        {"polynomial_radicals", polynomial_radicals},
        {"algebraic_extensions", algebraic_extensions},
        {"elliptic_primitives", elliptic_primitives},
        {"coupled_parameter_strata", coupled_parameter_strata},
        {"source_domain_and_failures", source_domain_and_failures}
    };
    bool selected = argc == 1;
    try {
        for (const auto &test : cases) {
            if (argc != 1 && test.name != std::string_view(argv[1])) continue;
            selected = true;
            CHECK(test.run() == 0);
        }
        if (!selected) return 2;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
