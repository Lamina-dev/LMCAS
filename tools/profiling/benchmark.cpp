#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/fft.hpp>
#include <lmcas/interpolation.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/numeric_root.hpp>
#include <lmcas/text.hpp>

#include "profile.hpp"

#include <array>
#include <chrono>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

using namespace lmcas;

namespace {
struct Fixture { const char *id; const char *operation; const char *input; const char *variable; };
constexpr Fixture fixtures[] = {
    {"exact_integral", "integrate", "integral(z,-2,-2+acos(-1)/8,(4*z+8+sin(4*z+8))/(1+cos(4*z+8)))", "z"},
    {"radical_a", "primitive", "1/((z+2)*sqrt(a*z^2+2*z+9))", "z"},
    {"radical_b", "primitive", "1/((x+3)*sqrt(a*x^2+x+4))", "x"},
    {"parameter_rational", "primitive", "1/(x*(x^6+a))", "x"},
    {"trig_rational", "primitive", "1/(2+cos(x)^2)", "x"},
    {"reasoning", "query", "sqrt((x+1)^2)+a^2+1", "x"},
    {"root_search", "roots", "sin(x)", "x"},
    {"number", "number", "rational(123456789012345678901234567890123456789,98765432109876543210987654321)", "x"},
    {"number_gcd", "gcd", "vector(1234567890,987654321)", "x"},
    {"expand", "expand", "(x+a+1)^8*(x-a)^3", "x"},
    {"factor", "factor", "x^8-1", "x"},
    {"differentiate", "differentiate", "exp(sin(x))*ln(x^2+1)", "x"},
    {"fft", "fft", "vector(1,3,2,5,8,13,21,34,55,89,144,233,377,610,987,1597)", "x"},
    {"interpolation", "interpolation", "vector(0,1,2,3,4,5,6,7)", "x"},
    {"numeric_sin", "approximate", "sin(1)", "x"},
    {"numeric_ln", "approximate", "ln(2)", "x"},
    {"numeric_exp", "approximate", "exp(1)", "x"},
    {"numeric_pi", "approximate", "acos(-1)", "x"}
};

template<class T> T take(Outcome<T> value) {
    if (!value) throw value.error();
    return std::move(value).value();
}

void quoted(std::ostream &out, std::string_view text) {
    out << '"';
    for (unsigned char c : text) {
        if (c == '"' || c == '\\') out << '\\' << c;
        else if (c < 32) {
            const auto flags = out.flags();
            out << "\\u" << std::hex << std::setw(4) << std::setfill('0') << unsigned(c);
            out.flags(flags);
        } else out << c;
    }
    out << '"';
}

std::size_t nodes(Expression root) {
    std::vector<Expression> pending{std::move(root)};
    std::size_t count = 0;
    while (!pending.empty()) {
        auto value = std::move(pending.back());
        pending.pop_back();
        ++count;
        for (std::size_t i = 0; i < value.child_count(); ++i) pending.push_back(take(value.child(i)));
    }
    return count;
}

using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

double cpu_time() {
#ifdef _WIN32
    FILETIME created, exited, kernel, user;
    if (!GetProcessTimes(GetCurrentProcess(), &created, &exited, &kernel, &user))
        throw std::runtime_error("GetProcessTimes failed");
    const auto ticks = [](FILETIME value) {
        return (std::uint64_t(value.dwHighDateTime) << 32) | value.dwLowDateTime;
    };
    return double(ticks(kernel) + ticks(user)) / 10'000'000;
#else
    return double(std::clock()) / CLOCKS_PER_SEC;
#endif
}

std::size_t positive(const char *text, bool zero = false) {
    std::string value(text);
    if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
        throw std::invalid_argument("expected unsigned decimal");
    const auto result = std::stoull(value);
    if ((!zero && result == 0) || result > std::numeric_limits<std::size_t>::max())
        throw std::invalid_argument("value out of range");
    return static_cast<std::size_t>(result);
}

template<std::size_t N>
void event_values(const char *name, const std::array<std::uint64_t, N> &values) {
    std::cout << ",\"" << name << "\":{";
    if (detail::profile::enabled) {
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (i) std::cout << ',';
            quoted(std::cout, detail::profile::event_names[i]);
            std::cout << ':' << values[i];
        }
    }
    std::cout << '}';
}

int run(const Fixture &fixture, std::size_t repetition, Budget budget, NumericalPolicy policy, bool core_check) {
    detail::profile::reset();
    const auto construct_start = Clock::now();
    const auto construct_cpu = cpu_time();
    Context construction(budget, policy);
    auto input = take(parse(fixture.input, construction));
    auto variable = take(symbol(fixture.variable, construction));
    auto parameter = take(symbol("a", construction));
    const bool positive_parameter = std::string_view(fixture.id) == "parameter_rational";
    std::vector<semantics::Condition> facts{
        {variable, semantics::Property::Real},
        {parameter, positive_parameter ? semantics::Property::Positive : semantics::Property::Real}
    };
    auto assumptions = take(Assumptions::create(std::move(facts), construction));
    const std::string_view operation(fixture.operation);
    std::vector<Expression> auxiliary;
    if (operation == "roots") {
        for (auto text : {"0", "0.0000000000000001", "-4", "4", "0.125"})
            auxiliary.push_back(take(parse(text, construction)));
    } else if (operation == "number") {
        auxiliary.push_back(take(integer(2, construction)));
    } else if (operation == "gcd") {
        auxiliary.push_back(take(input.child(0)));
        auxiliary.push_back(take(input.child(1)));
    } else if (operation == "interpolation") {
        auxiliary.push_back(take(parse("vector(0,1,4,9,16,25,36,49)", construction)));
        auxiliary.push_back(take(parse("vector(0.5,1.5,2.5,3.5,4.5,5.5,6.5)", construction)));
    }
    const double construct_wall = seconds(construct_start);
    const double construct_cpu_seconds = cpu_time() - construct_cpu;
    const auto construction_counters = detail::profile::snapshot();

    Context context(budget, policy, assumptions);
    detail::profile::reset();
    const auto start = Clock::now();
    const auto cpu = cpu_time();
    Expression actual = input;
    std::vector<semantics::Condition> conditions;
    const char *status = "VALUE";
    int verdict = -1;
    auto result = [&](Outcome<semantics::Result> outcome) {
        auto value = take(std::move(outcome));
        actual = value.expression();
        conditions = value.conditions();
        status = value.kind() == semantics::ResultKind::Value ? "VALUE" :
            value.kind() == semantics::ResultKind::Conditional ? "CONDITIONAL" : "UNEVALUATED";
    };
    try {
        if (operation == "integrate") result(calculus::integrate(input, context));
        else if (operation == "primitive") result(calculus::antiderivative(input, variable, context));
        else if (operation == "differentiate") result(calculus::differentiate(input, variable, context));
        else if (operation == "expand") result(algebra::expand(input, context));
        else if (operation == "factor") result(algebra::factor(input, context));
        else if (operation == "approximate") actual = take(approximate(input, policy.precision, context));
        else if (operation == "query") {
            for (std::size_t i = 0; i < 64; ++i) {
                auto proof = take(semantics::query(input, semantics::Property::Positive, context));
                verdict = static_cast<int>(proof.verdict());
                conditions = proof.conditions();
            }
            status = "PROOF";
        } else if (operation == "number") {
            for (std::size_t i = 0; i < 256; ++i) {
                auto sum = take(add(input, auxiliary[0], context));
                auto product = take(multiply(sum, input, context));
                actual = take(divide(product, sum, context));
            }
        } else if (operation == "gcd") {
            for (std::size_t i = 0; i < 256; ++i)
                actual = take(numbers::gcd(auxiliary[0], auxiliary[1], context));
        } else if (operation == "roots") {
            numeric::IsolationControls isolation{auxiliary[4], 12, 128};
            numeric::RootControls refinement{auxiliary[1], auxiliary[1], auxiliary[1], auxiliary[0], std::nullopt, 80};
            auto roots = take(numeric::search_roots(input, variable, auxiliary[2], auxiliary[3], isolation,
                refinement, 16, policy.precision, context));
            std::vector<Expression> values;
            for (auto &root : roots.roots) values.push_back(root.value);
            actual = take(vector(std::move(values), context));
            status = roots.complete ? "COMPLETE" : "INCOMPLETE";
        } else if (operation == "fft") {
            actual = take(fft::transform(input, fft::Direction::Forward, policy.precision, context));
        } else if (operation == "interpolation") {
            interpolation::Controls controls{interpolation::Boundary::Natural, std::nullopt, std::nullopt,
                std::nullopt, std::nullopt};
            interpolation::Problem problem{interpolation::Method::PCHIP, controls, input, auxiliary[0], auxiliary[1]};
            actual = take(interpolation::evaluate(problem, policy.precision, context));
        }
    } catch (const Failure &failure) {
        const auto counters = detail::profile::snapshot();
        const double wall = seconds(start);
        const double cpu_seconds = cpu_time() - cpu;
        std::cout << "{\"case\":";
        quoted(std::cout, fixture.id);
        std::cout << ",\"repetition\":" << repetition << ",\"phase\":\"production\",\"status\":\"ERROR\",\"error_code\":";
        if (failure.code == ErrorCode::ResourceLimit) quoted(std::cout, "ResourceLimit");
        else std::cout << static_cast<int>(failure.code);
        std::cout << ",\"error\":";
        quoted(std::cout, failure.message);
        std::cout << ",\"steps\":" << context.steps_used() << ",\"wall_seconds\":" << wall
            << ",\"cpu_seconds\":" << cpu_seconds << ",\"precision\":" << policy.precision
            << ",\"max_steps\":" << (budget.max_steps == Budget::unlimited ? 0 : budget.max_steps)
            << ",\"construct_wall_seconds\":" << construct_wall << ",\"construct_cpu_seconds\":" << construct_cpu_seconds
            << ",\"construct_steps\":" << construction.steps_used()
            << ",\"construction_max_call_depth\":" << construction_counters.max_depth
            << ",\"max_call_depth\":" << counters.max_depth;
        event_values("counters", counters.counts);
        event_values("construction_counters", construction_counters.counts);
        event_values("max_active", counters.max_active);
        event_values("reentries", counters.reentries);
        std::cout << "}\n";
        return 1;
    }
    const double wall = seconds(start);
    const double cpu_seconds = cpu_time() - cpu;
    const auto counters = detail::profile::snapshot();
    const auto steps = context.steps_used();
    std::optional<bool> core_valid;
    double core_wall = 0, core_cpu = 0;
    std::size_t core_steps = 0;
    detail::profile::Snapshot core_counters;
    if (core_check && operation == "number") {
        Context verification(budget, policy, assumptions);
        detail::profile::reset();
        const auto check_start = Clock::now();
        const auto check_cpu = cpu_time();
        core_valid = take(numeric_equal(actual, input, verification));
        core_wall = seconds(check_start);
        core_cpu = cpu_time() - check_cpu;
        core_steps = verification.steps_used();
        core_counters = detail::profile::snapshot();
    }
    Context report(budget, policy, assumptions);
    std::cout << "{\"case\":";
    quoted(std::cout, fixture.id);
    std::cout << ",\"repetition\":" << repetition << ",\"phase\":\"production\",\"operation\":";
    quoted(std::cout, fixture.operation);
    std::cout << ",\"input\":";
    quoted(std::cout, fixture.input);
    std::cout << ",\"variable\":";
    quoted(std::cout, fixture.variable);
    std::cout << ",\"domain\":\"real coordinate; finite real a\",\"positive_parameter\":" << (positive_parameter ? "true" : "false")
        << ",\"seed\":null,\"precision\":" << policy.precision << ",\"max_steps\":" << (budget.max_steps == Budget::unlimited ? 0 : budget.max_steps)
        << ",\"construct_wall_seconds\":" << construct_wall << ",\"construct_cpu_seconds\":" << construct_cpu_seconds
        << ",\"construct_steps\":" << construction.steps_used() << ",\"wall_seconds\":" << wall
        << ",\"cpu_seconds\":" << cpu_seconds << ",\"steps\":" << steps << ",\"input_nodes\":" << nodes(input)
        << ",\"output_nodes\":" << nodes(actual) << ",\"status\":";
    quoted(std::cout, status);
    std::cout << ",\"actual\":";
    quoted(std::cout, take(display(actual, report)));
    std::cout << ",\"graph\":";
    quoted(std::cout, take(encode(actual, report)));
    std::cout << ",\"workload\":{";
    if (operation == "roots")
        std::cout << "\"lower\":-4,\"upper\":4,\"minimum_width\":\"0.125\",\"maximum_depth\":12,"
            "\"maximum_intervals\":128,\"maximum_roots\":16,\"maximum_iterations\":80,\"tolerance\":\"0.0000000000000001\"";
    else if (operation == "number")
        std::cout << "\"iterations\":256,\"addend\":2";
    else if (operation == "gcd")
        std::cout << "\"iterations\":256";
    else if (operation == "query")
        std::cout << "\"iterations\":64,\"property\":\"Positive\"";
    else if (operation == "interpolation")
        std::cout << "\"method\":\"PCHIP\",\"y\":[0,1,4,9,16,25,36,49],\"queries\":[0.5,1.5,2.5,3.5,4.5,5.5,6.5]";
    std::cout << '}';
    std::cout << ",\"verdict\":" << verdict << ",\"conditions\":[";
    for (std::size_t i = 0; i < conditions.size(); ++i) {
        if (i) std::cout << ',';
        const auto &condition = conditions[i];
        std::cout << "{\"subject\":";
        quoted(std::cout, take(display(condition.subject, report)));
        std::cout << ",\"property\":";
        quoted(std::cout, semantics::property_name(condition.property));
        std::cout << ",\"truth\":" << (condition.truth ? "true" : "false");
        if (condition.scope) {
            std::cout << ",\"variable\":";
            quoted(std::cout, take(display(condition.scope->variable, report)));
            std::cout << ",\"interval\":";
            quoted(std::cout, take(display(condition.scope->interval, report)));
        }
        std::cout << '}';
    }
    std::cout << "],\"instrumented\":" << (detail::profile::enabled ? "true" : "false")
        << ",\"max_call_depth\":" << counters.max_depth;
    event_values("counters", counters.counts);
    event_values("max_active", counters.max_active);
    event_values("reentries", counters.reentries);
    std::cout << ",\"construction_max_call_depth\":" << construction_counters.max_depth;
    event_values("construction_counters", construction_counters.counts);
    event_values("construction_max_active", construction_counters.max_active);
    if (core_valid) {
        std::cout << ",\"core_check\":{\"status\":\"" << (*core_valid ? "EQUAL" : "MISMATCH")
            << "\",\"wall_seconds\":" << core_wall << ",\"cpu_seconds\":" << core_cpu << ",\"steps\":" << core_steps;
        event_values("counters", core_counters.counts);
        std::cout << '}';
    }
    std::cout << "}\n";
    return core_valid && !*core_valid ? 1 : 0;
}
} // namespace

int main(int argc, char **argv) {
    std::cout << std::setprecision(17);
    try {
        const Fixture *fixture = nullptr;
        Budget budget;
        NumericalPolicy policy;
        policy.precision = 34;
        std::size_t repeat = 1;
        bool core_check = false;
        for (int i = 1; i < argc; ++i) {
            const std::string argument(argv[i]);
            if (argument == "--core-check") {
                core_check = true;
                continue;
            }
            if (argument == "--help") {
                std::cout << "lmcas_benchmark --case ID [--precision 34] [--steps 0] [--repeat 1] [--core-check]\n"
                    "Use --list for fixed literal inputs. Steps 0 means unlimited; other Budget limits are unlimited.\n"
                    "Construction and production are measured separately; display/encoding are outside both.\n";
                return 0;
            }
            if (argument == "--list") {
                for (const auto &entry : fixtures) std::cout << entry.id << '\n';
                return 0;
            }
            if (i + 1 == argc) throw std::invalid_argument("missing option value");
            const char *value = argv[++i];
            if (argument == "--case") {
                for (const auto &entry : fixtures) if (value == std::string_view(entry.id)) fixture = &entry;
                if (!fixture) throw std::invalid_argument("unknown case");
            } else if (argument == "--steps") {
                const auto steps = positive(value, true);
                budget.max_steps = steps == 0 ? Budget::unlimited : steps;
            } else if (argument == "--repeat") repeat = positive(value);
            else if (argument == "--precision") {
                const auto precision = positive(value);
                if (precision > std::size_t(std::numeric_limits<std::int64_t>::max())) throw std::invalid_argument("precision out of range");
                policy.precision = static_cast<std::int64_t>(precision);
            } else throw std::invalid_argument("unknown option");
        }
        if (!fixture) throw std::invalid_argument("--case is required; use --list");
        int result = 0;
        for (std::size_t i = 0; i < repeat; ++i) result |= run(*fixture, i, budget, policy, core_check);
        return result;
    } catch (const Failure &failure) {
        std::cerr << "construction/report failure: " << failure.message << '\n';
        return 1;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
