#include <lmcas/algebra.hpp>
#include <lmcas/geometric_calculus.hpp>
#include <lmcas/inequalities.hpp>
#include <lmcas/parametric_system.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/text.hpp>

#include <charconv>
#include <cstdio>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using namespace lmcas;
using semantics::Condition;
using semantics::Property;
using semantics::ResultKind;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

void append_condition(std::string &output, const Condition &condition, Context &context) {
    if (!condition.truth) output += '!';
    output += semantics::property_name(condition.property);
    output += ':';
    output += take(display(condition.subject, context));
    if (condition.scope) {
        output += ':';
        output += take(display(condition.scope->variable, context));
        output += ':';
        output += take(display(condition.scope->interval, context));
    }
}

std::string render(const std::vector<Expression> &values, Context &context) {
    std::string output = "vector(";
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) output += ',';
        output += take(display(values[i], context));
    }
    output += ')';
    return output;
}

std::string result(std::string answer, Context &context, const std::vector<Condition> &conditions,
                   ResultKind kind = ResultKind::Value, const std::vector<Condition> &additional = {}) {
    if (kind == ResultKind::Unevaluated) answer.insert(0, "UNEVALUATED\t");
    else if (kind == ResultKind::Conditional || !conditions.empty() || !additional.empty())
        answer.insert(0, "CONDITIONAL\t");
    else answer.insert(0, "VALUE\t");
    for (const auto *group : {&conditions, &additional}) {
        for (const auto &condition : *group) {
            answer += '\t';
            append_condition(answer, condition, context);
        }
    }
    return answer;
}

std::string system_request(char **args, Context &context) {
    std::vector<Expression> equations, unknowns, parameters;
    unknowns.push_back(take(symbol("x", context)));
    while (*args && **args != '?' && **args != ':')
        equations.push_back(take(parse(*args++, context)));
    if (equations.empty()) throw Failure{ErrorCode::InvalidArgument, "missing equation"};
    for (; *args; ++args) {
        const std::string_view arg = *args;
        if (arg.size() < 2 || (arg.front() != '?' && arg.front() != ':'))
            throw Failure{ErrorCode::InvalidArgument, "expected ?unknown or :parameter"};
        auto &names = arg.front() == '?' ? unknowns : parameters;
        names.push_back(take(symbol(arg.substr(1), context)));
    }
    const auto solutions = take(solve::parametric_system(equations, unknowns, parameters, context));
    if (!solutions) return "UNEVALUATED\t" + render(equations, context);
    std::string output = "cases(";
    bool conditional = false;
    for (std::size_t i = 0; i < solutions->cases.size(); ++i) {
        const auto &branch = solutions->cases[i];
        if (i) output += ',';
        output += "case(conditions(";
        for (std::size_t j = 0; j < branch.conditions.size(); ++j) {
            conditional = true;
            if (j) output += ',';
            const auto &condition = branch.conditions[j];
            if (condition.property == Property::Nonzero && !condition.scope) {
                output += condition.truth ? "nonzero(" : "zero(";
                output += take(display(condition.subject, context)) + ")";
            } else append_condition(output, condition, context);
        }
        output += "),values(";
        for (std::size_t j = 0; j < branch.values.size(); ++j) {
            if (j) output += ',';
            output += render(branch.values[j], context);
        }
        output += "))";
    }
    output += ')';
    return result(std::move(output), context, {}, conditional ? ResultKind::Conditional : ResultKind::Value);
}

void factors(Expression input, std::vector<Expression> &operands) {
    if (input.kind() == ExpressionKind::Multiply || input.kind() == ExpressionKind::NaryMultiply) {
        for (std::size_t i = 0; i < input.child_count(); ++i) factors(take(input.child(i)), operands);
    } else operands.push_back(std::move(input));
}

std::string algebra_request(std::string_view tool, char **args, Context &context) {
    const std::string_view mode = *args++;
    if (mode == "sys") return system_request(args, context);
    if (!args[0] || args[1]) throw Failure{ErrorCode::InvalidArgument, "expected one expression"};
    auto input = take(parse(args[0], context));
    const auto x = take(symbol("x", context));
    if (tool == "param" && mode == "coeff") {
        const auto value = take(algebra::coefficients(input, x, algebra::CoefficientDomain::Rational, context));
        if (!value) return "UNEVALUATED\t" + take(display(input, context));
        return result(render(value->coefficients, context), context, value->conditions);
    }
    if (tool != "control" || (mode != "binary" && mode != "nary"))
        throw Failure{ErrorCode::InvalidArgument, "unknown algebra request"};
    if (mode == "nary") {
        std::vector<Expression> operands;
        factors(std::move(input), operands);
        input = take(multiply(std::move(operands), context));
    }
    const auto expanded = take(algebra::expand(input, context));
    const auto intervals = take(solve::rational_inequality(input, x, solve::InequalityRelation::GreaterEqual, context));
    std::string output = "input=" + take(display(input, context));
    output += " expand=" + take(display(expanded.expression(), context));
    output += " inequality=";
    if (!intervals) return result(output + "unevaluated", context, expanded.conditions(), ResultKind::Unevaluated);
    output += take(display(intervals->intervals, context));
    return result(std::move(output), context, expanded.conditions(), expanded.kind(), intervals->conditions);
}

std::string inflections(Expression input, bool candidates, bool integrate, Context &context) {
    const auto x = take(symbol("x", context));
    const auto solve = candidates ? calculus::inflection_candidates : calculus::inflection_points;
    const auto points = take(solve(input, x, context));
    if (!points) return "UNEVALUATED\t" + take(display(input, context));
    auto output = render(points->values, context);
    if (!integrate) return result(std::move(output), context, points->conditions);
    if (points->values.size() != 2)
        return result(std::move(output), context, points->conditions, ResultKind::Unevaluated);
    const auto area = take(calculus::evaluate_real(take(integral(std::move(input),
        {x, points->values[0], points->values[1]}, context)), context));
    output += " integral=" + take(display(area.expression(), context));
    const auto rounded = take(round_result(area.expression(), 2, context));
    output += " rounded=" + take(display(rounded, context));
    const auto kind = rounded.kind() == ExpressionKind::RoundResult ? ResultKind::Unevaluated : area.kind();
    return result(std::move(output), context, points->conditions, kind, area.conditions());
}

std::shared_ptr<const Assumptions> assumptions(char **args, Context &setup) {
    if (!*args) return {};
    std::vector<Condition> facts;
    for (; *args; ++args) {
        const std::string_view arg = *args;
        if (arg.size() < 2) throw Failure{ErrorCode::InvalidArgument, "missing assumption symbol"};
        Property property;
        switch (arg.front()) {
        case '=': property = Property::Real; break;
        case '+': property = Property::Positive; break;
        case '~': property = Property::Nonnegative; break;
        default: throw Failure{ErrorCode::InvalidArgument, "unknown assumption"};
        }
        facts.push_back({take(symbol(arg.substr(1), setup)), property});
    }
    return take(Assumptions::create(std::move(facts), setup));
}

std::string request(std::string_view tool, char **args, Context &setup, std::optional<Context> &active) {
    if (tool == "param" || tool == "control") return algebra_request(tool, args, setup);
    if (tool == "equivalent" && args[1]) {
        const auto left = take(parse(args[0], setup)), right = take(parse(args[1], setup));
        const auto verdict = take(semantics::resolve(take(semantics::equivalent(left, right, setup)), setup));
        if (verdict == semantics::Verdict::Proven) return "PROVEN";
        if (verdict == semantics::Verdict::Disproven) return "MISMATCH";
        return "UNVERIFIED";
    }
    if (tool != "probe" && tool != "formal" && tool != "inflect" && tool != "inflection_points")
        throw Failure{ErrorCode::InvalidArgument, "unknown tool"};
    std::int64_t precision = 0;
    if (tool == "probe" && std::string_view(*args) == "--round") {
        if (!args[1] || !args[2]) throw Failure{ErrorCode::InvalidArgument, "expected precision and expression"};
        const std::string_view digits = args[1];
        const auto end = digits.data() + digits.size();
        const auto parsed = std::from_chars(digits.data(), end, precision);
        if (parsed.ec != std::errc{} || parsed.ptr != end || precision <= 0)
            throw Failure{ErrorCode::InvalidArgument, "invalid precision"};
        args += 2;
    }
    const bool integrate = tool == "inflection_points" && std::string_view(*args) == "--integrate";
    if (integrate && !*++args) throw Failure{ErrorCode::InvalidArgument, "missing integrand"};
    auto &context = active.emplace(Budget{}, NumericalPolicy{}, assumptions(args + 1, setup));
    auto input = take(parse(*args, context));
    if (tool == "inflect" || tool == "inflection_points")
        return inflections(std::move(input), tool == "inflect", integrate, context);
    const auto value = tool == "formal" ? take(semantics::formal_simplify(input, context)) :
        take(calculus::evaluate_real(std::move(input), context));
    if (precision) {
        const auto rounded = take(round_result(value.expression(), precision, context));
        const auto kind = rounded.kind() == ExpressionKind::RoundResult ? ResultKind::Unevaluated : value.kind();
        return result(take(display(rounded, context)), context, value.conditions(), kind);
    }
    return result(take(display(value.expression(), context)), context, value.conditions(), value.kind());
}
} // namespace

int main(int argc, char **argv) {
    lmcas::Context setup;
    std::optional<lmcas::Context> active;
    int code = 0;
    try {
        if (argc < 3) throw lmcas::Failure{lmcas::ErrorCode::InvalidArgument, "expected TOOL ARG..."};
        std::puts(request(argv[1], argv + 2, setup, active).c_str());
    } catch (const lmcas::Failure &failure) {
        std::printf("ERROR\t%d:%s\n", static_cast<int>(failure.code), failure.message);
        code = 1;
    }
    std::fprintf(stderr, "steps=%zu\n", setup.steps_used() + (active ? active->steps_used() : 0));
    return code;
}
