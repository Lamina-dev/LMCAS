#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/fft.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/ideals.hpp>
#include <lmcas/interpolation.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/numeric_root.hpp>
#include <lmcas/polynomial_system.hpp>
#include <lmcas/series.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/sparse.hpp>
#include <lmcas/text.hpp>

#include "core/profile.hpp"

#include <array>
#include <chrono>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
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
    {"i02_whole", "evaluate_real", "(log(x)-1)/log(x)^2", "x"},
    {"i02_split", "evaluate_real", "1/log(x)-1/log(x)^2", "x"},
    {"i03_whole", "evaluate_real", "exp(x)*(log(x)+1/x)", "x"},
    {"i03_split", "evaluate_real", "exp(x)*log(x)+exp(x)/x", "x"},
    {"i05_1", "evaluate_real", "(2*x^3+2*x^2-1)*exp(x^2)/(x+1)^2", "x"},
    {"i05_2", "evaluate_real", "(x^2+1)*exp(x)/(x+1)^2", "x"},
    {"i05_3", "evaluate_real", "(x*exp(x)-exp(x))/(x+exp(x))^2", "x"},
    {"i05_control", "evaluate_real", "(2*x^2+2*x-1)*exp(x^2)/(x+1)^2", "x"},
    {"reasoning", "query", "sqrt((x+1)^2)+a^2+1", "x"},
    {"dag_normalize", "normalize", "x+x", "x"},
    {"dag_overlap", "normalize", "x+x", "x"},
    {"dag_sum", "normalize", "x", "x"},
    {"dag_product", "normalize", "x", "x"},
    {"dag_simplify", "simplify", "x+0", "x"},
    {"dag_binding", "set_builder", "x+x", "x"},
    {"dag_compare", "finite_set", "x+x", "x"},
    {"dag_equal", "same_structure", "x+x", "x"},
    {"dag_braid", "same_structure", "x", "x"},
    {"dag_coefficients", "coefficients", "x", "x"},
    {"shape_deep", "normalize", "x", "x"},
    {"shape_left", "normalize", "x", "x"},
    {"shape_right", "normalize", "x", "x"},
    {"shape_wide", "normalize", "x", "x"},
    {"shape_polynomial", "coefficients", "1", "x"},
    {"shape_sparse", "matvec", "1", "x"},
    {"shape_series", "multiply_series", "1", "x"},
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

enum class Family { Cyclic, Katsura, Eco, Noon, Random, Positive };
struct IdealFixture { const char *id; Family family; int n; std::uint32_t seed = 0; };
constexpr IdealFixture ideals[] = {
    {"g09_cyclic4", Family::Cyclic, 4}, {"g09_cyclic5", Family::Cyclic, 5}, {"g09_cyclic6", Family::Cyclic, 6},
    {"g09_katsura3", Family::Katsura, 3}, {"g09_katsura4", Family::Katsura, 4}, {"g09_katsura5", Family::Katsura, 5},
    {"g09_eco3", Family::Eco, 3}, {"g09_eco4", Family::Eco, 4}, {"g09_eco5", Family::Eco, 5},
    {"g09_noon3", Family::Noon, 3}, {"g09_noon4", Family::Noon, 4}, {"g09_noon5", Family::Noon, 5},
    {"g09_random2", Family::Random, 2, 1701}, {"g09_random3", Family::Random, 3, 1702},
    {"g09_random4", Family::Random, 4, 1703}, {"g09_positive", Family::Positive, 3}
};

std::string x(int i) { return "x" + std::to_string(i); }

std::vector<std::string> equations(const IdealFixture &fixture) {
    const int n = fixture.n;
    std::vector<std::string> rows;
    switch (fixture.family) {
    case Family::Cyclic:
        for (int degree = 1; degree <= n; ++degree) {
            std::string row;
            for (int i = 0; i < (degree == n ? 1 : n); ++i) {
                if (i) row += '+';
                for (int j = 0; j < degree; ++j) {
                    if (j) row += '*';
                    row += x((i + j) % n + 1);
                }
            }
            if (degree == n) row += "-1";
            rows.push_back(std::move(row));
        }
        break;
    case Family::Katsura:
        rows.emplace_back("x1-1");
        for (int i = 1; i <= n; ++i) rows.front() += "+2*" + x(i + 1);
        for (int m = 0; m < n; ++m) {
            std::string row = "-" + x(m + 1);
            for (int j = m - n; j <= n; ++j)
                row += "+" + x(std::abs(j) + 1) + "*" + x(std::abs(m - j) + 1);
            rows.push_back(std::move(row));
        }
        break;
    case Family::Eco:
        for (int k = 1; k < n; ++k) {
            std::string row = "(" + x(k);
            for (int j = 1; j < n - k; ++j) row += "+" + x(j) + "*" + x(j + k);
            rows.push_back(row + ")*" + x(n) + "-" + std::to_string(k));
        }
        rows.emplace_back("1");
        for (int i = 1; i < n; ++i) rows.back() += "+" + x(i);
        break;
    case Family::Noon:
        for (int i = 1; i <= n; ++i) {
            std::string row = x(i) + "*(-rational(11,10)";
            for (int j = 1; j <= n; ++j) if (j != i) row += "+" + x(j) + "^2";
            rows.push_back(row + ")+1");
        }
        break;
    case Family::Random: {
        // The pure square leading terms guarantee a finite quotient.
        std::mt19937 random(fixture.seed);
        for (int i = 1; i <= n; ++i) {
            std::string row = x(i) + "^2";
            for (int j = 0; j <= n; ++j) {
                const int coefficient = static_cast<int>(random() % 11) - 5;
                if (!coefficient) continue;
                if (coefficient > 0) row += '+';
                row += std::to_string(coefficient);
                if (j) row += "*" + x(j);
            }
            rows.push_back(std::move(row));
        }
        break;
    }
    case Family::Positive:
        return {"x1*x2", "x1*x3"};
    }
    return rows;
}

template<class T> T take(Outcome<T> value) {
    if (!value) throw value.error();
    return std::move(value).value();
}

Expression dag_input(Expression value, std::size_t levels, std::string_view id, Context &context) {
    const bool overlap = id == "dag_overlap";
    if (id == "dag_braid") {
        auto other = take(symbol("y", context));
        for (std::size_t i = 0; i < levels; ++i) {
            auto sum = take(add(value, other, context));
            other = take(subtract(value, other, context));
            value = std::move(sum);
        }
        return value;
    }
    auto previous = value;
    for (std::size_t i = 0; i < levels; ++i) {
        if (id == "dag_sum" || id == "dag_coefficients" || id == "dag_product") {
            value = take(id == "dag_product" ? multiply(value, value, context) : add(value, value, context));
            continue;
        }
        auto left = take(apply(Function::Sin, value, context));
        auto right = take(apply(Function::Cos, overlap ? previous : value, context));
        if (overlap) previous = std::move(value);
        value = take(add(std::move(left), std::move(right), context));
    }
    return value;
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

std::size_t nodes(Expression root, std::size_t *obligations = nullptr) {
    std::vector<Expression> pending{std::move(root)};
    std::size_t count = 0;
    while (!pending.empty()) {
        auto value = std::move(pending.back());
        pending.pop_back();
        ++count;
        if (obligations && (value.kind() == ExpressionKind::Primitive || value.kind() == ExpressionKind::Integral))
            ++*obligations;
        for (std::size_t i = 0; i < value.child_count(); ++i) pending.push_back(take(value.child(i)));
    }
    return count;
}

std::size_t dag_nodes(const Expression &root) {
    const auto hash = [](const Expression &value) { return structural_hash(value); };
    const auto equal = [](const Expression &a, const Expression &b) { return same_structure(a, b); };
    std::unordered_map<Expression, std::size_t, decltype(hash), decltype(equal)> sizes(0, hash, equal);
    const auto visit = [&](auto &&self, const Expression &value) -> std::size_t {
        const auto entry = sizes.try_emplace(value, 1);
        auto &count = entry.first->second;
        if (entry.second)
            for (std::size_t i = 0; i < value.child_count(); ++i) count += self(self, take(value.child(i)));
        return count;
    };
    return visit(visit, root);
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

void error_fields(const Failure &failure) {
    std::cout << ",\"status\":\"ERROR\",\"error_code\":";
    if (failure.code == ErrorCode::ResourceLimit) quoted(std::cout, "ResourceLimit");
    else if (failure.code == ErrorCode::Cancelled) quoted(std::cout, "Cancelled");
    else std::cout << static_cast<int>(failure.code);
    std::cout << ",\"error\":";
    quoted(std::cout, failure.message);
}

int run_ideal(const IdealFixture &fixture, std::size_t repetition, Budget budget, NumericalPolicy policy,
              bool solve_only, bool basis_only, std::string_view method) {
    using Algorithm = algebra::GroebnerAlgorithm;
    auto algorithm = Algorithm::Buchberger;
    if (method == "f5") algorithm = Algorithm::F5;
    else if (method == "f4") algorithm = Algorithm::F4;
    else if (method == "modular") algorithm = Algorithm::Modular;
    else if (method != "buchberger") throw std::invalid_argument("invalid basis algorithm");
    using Order = algebra::MonomialOrder;
    using detail::profile::Event;
    std::vector<Expression> generators, variables;
    std::vector<std::string> rows;
    std::string_view axis;
    const auto stage = [&](std::string_view name, auto action, auto report) {
        Context context(budget, policy);
        detail::profile::reset();
        const auto start = Clock::now();
        const auto cpu = cpu_time();
        std::optional<Failure> failure;
        try {
            action(context);
        } catch (const Failure &error) {
            failure = error;
        }
        const double wall = seconds(start);
        const double cpu_seconds = cpu_time() - cpu;
        const auto counters = detail::profile::snapshot();
        std::cout << "{\"case\":";
        quoted(std::cout, fixture.id);
        std::cout << ",\"repetition\":" << repetition << ",\"phase\":\""
            << (name == "solve" || failure ? "production" : "stage") << "\",\"stage\":";
        quoted(std::cout, name);
        if (name == "basis") std::cout << ",\"algorithm\":\"" << method << "\"";
        if (!axis.empty()) {
            std::cout << ",\"axis\":";
            quoted(std::cout, axis);
        }
        std::cout << ",\"operation\":\"polynomial_system\",\"domain\":\"Complex\",\"coefficient_domain\":\"Q\""
            << ",\"precision\":" << policy.precision << ",\"max_steps\":"
            << (budget.max_steps == Budget::unlimited ? 0 : budget.max_steps)
            << ",\"steps\":" << context.steps_used() << ",\"wall_seconds\":" << wall
            << ",\"cpu_seconds\":" << cpu_seconds << ",\"instrumented\":" << (detail::profile::enabled ? "true" : "false")
            << ",\"max_call_depth\":" << counters.max_depth;
        event_values("counters", counters.counts);
        const auto reductions = counters.counts[static_cast<std::size_t>(Event::SPairReduction)];
        std::cout << ",\"zero_remainder_ratio\":";
        if (reductions) std::cout << double(counters.counts[static_cast<std::size_t>(Event::SPairZero)]) / reductions;
        else std::cout << "null";
        if (failure) error_fields(*failure);
        else report();
        std::cout << "}\n" << std::flush;
        return !failure;
    };
    if (!stage("construction", [&](Context &context) {
        rows = equations(fixture);
        const int count = fixture.n + (fixture.family == Family::Katsura);
        for (int i = 1; i <= count; ++i) variables.push_back(take(symbol(x(i), context)));
        for (const auto &row : rows) generators.push_back(take(parse(row, context)));
    }, [&] {
        std::cout << ",\"status\":\"VALUE\",\"input\":[";
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (i) std::cout << ',';
            quoted(std::cout, rows[i]);
        }
        std::cout << "],\"variables\":[";
        for (std::size_t i = 0; i < variables.size(); ++i) {
            if (i) std::cout << ',';
            quoted(std::cout, variables[i].symbol_name());
        }
        std::cout << "],\"source_order\":\"GradedReverseLex\",\"target_order\":\"Lex\",\"seed\":";
        if (fixture.seed) std::cout << fixture.seed;
        else std::cout << "null";
    })) return 1;

    if (!solve_only) {
        std::optional<algebra::GroebnerBasis> basis, lex;
        const auto basis_size = [&] {
            std::cout << ",\"status\":\"VALUE\",\"polynomials\":" << basis->polynomials().size();
        };
        if (!stage("basis", [&](Context &context) {
            basis = take(algebra::groebner_basis(generators, variables, Order::GradedReverseLex, context, algorithm));
            if (!basis) throw std::runtime_error("unrecognized rational system");
        }, basis_size)) return 1;
        if (basis_only) return 0;
        std::optional<algebra::QuotientDimension> dimension;
        if (!stage("quotient", [&](Context &context) {
            dimension = take(algebra::quotient_dimension(*basis, context));
        }, [&] {
            std::cout << ",\"status\":\"VALUE\",\"quotient_dimension\":";
            if (auto finite = std::get_if<algebra::FiniteQuotientDimension>(&*dimension)) {
                Context report;
                quoted(std::cout, take(display(finite->value, report)));
            } else std::cout << "\"infinite\"";
        })) return 1;
        const auto source = *basis;
        if (std::holds_alternative<algebra::FiniteQuotientDimension>(*dimension)) {
            if (!stage("fglm", [&](Context &context) {
                basis = take(algebra::fglm_convert(source, Order::Lex, context));
            }, basis_size)) return 1;
            lex = *basis;
        } else {
            std::cout << "{\"case\":";
            quoted(std::cout, fixture.id);
            std::cout << ",\"repetition\":" << repetition << ",\"phase\":\"stage\",\"stage\":\"fglm\","
                "\"status\":\"NOT_APPLICABLE\",\"reason\":\"infinite quotient\"}\n" << std::flush;
        }
        for (const auto &coordinate : variables) {
            axis = coordinate.symbol_name();
            const auto &ordered = lex && &coordinate == &variables.back() ? *lex : source;
            if (!stage("eliminate", [&](Context &context) {
                basis = take(algebra::eliminate(ordered, {coordinate}, context));
            }, basis_size)) return 1;
        }
        axis = {};
    }
    std::optional<solve::PolynomialSystemSolutions> solutions;
    return stage("solve", [&](Context &context) {
        solutions = take(solve::polynomial_system(generators, variables, solve::RootDomain::Complex, context));
    }, [&] {
        if (!solutions) std::cout << ",\"status\":\"INCOMPLETE\"";
        else std::cout << ",\"status\":\"COMPLETE\",\"points\":" << solutions->values.size()
            << ",\"components\":" << solutions->components.size() << ",\"condition_count\":" << solutions->conditions.size();
    }) ? 0 : 1;
}

int run(const Fixture &fixture, std::size_t repetition, Budget budget, NumericalPolicy policy, bool core_check,
        std::size_t levels) {
    detail::profile::reset();
    const auto construct_start = Clock::now();
    const auto construct_cpu = cpu_time();
    Context construction(budget, policy);
    auto input = take(parse(fixture.input, construction));
    auto variable = take(symbol(fixture.variable, construction));
    auto parameter = take(symbol("a", construction));
    const bool positive_parameter = std::string_view(fixture.id) == "parameter_rational";
    const std::string_view operation(fixture.operation);
    const bool real_primitive = operation == "evaluate_real";
    std::vector<semantics::Condition> facts{{variable, semantics::Property::Real}};
    if (real_primitive) input = take(primitive(std::move(input), {variable, variable, BindingDomain::Real}, construction));
    else facts.push_back({parameter, positive_parameter ? semantics::Property::Positive : semantics::Property::Real});
    auto assumptions = take(Assumptions::create(std::move(facts), construction));
    std::vector<Expression> auxiliary;
    const std::string_view id(fixture.id);
    const bool dag = id.substr(0, 4) == "dag_";
    const bool shape = id.substr(0, 6) == "shape_";
    std::optional<sparse::Matrix> matrix;
    if (dag) {
        input = dag_input(std::move(input), levels, id, construction);
        if (operation == "finite_set" || operation == "same_structure")
            auxiliary.push_back(dag_input(take(parse(fixture.input, construction)), levels, id, construction));
        if (operation == "set_builder")
            auxiliary.push_back(take(sets::number_domain(NumberDomain::Reals, construction)));
    } else if (id == "shape_deep") {
        for (std::size_t i = 0; i < levels; ++i)
            input = take(apply(Function::Sin, std::move(input), construction));
    } else if (id == "shape_left" || id == "shape_right") {
        for (std::size_t i = 0; i < levels; ++i)
            input = take(id == "shape_left" ? add(std::move(input), parameter, construction) :
                add(parameter, std::move(input), construction));
    } else if (id == "shape_wide") {
        auxiliary.reserve(levels);
        for (std::size_t i = 0; i < levels; ++i)
            auxiliary.push_back(take(symbol("x" + std::to_string(i), construction)));
        input = take(add(std::move(auxiliary), construction));
    } else if (id == "shape_polynomial") {
        input = take(algebra::polynomial(std::vector<Expression>(levels, input), variable,
            algebra::CoefficientDomain::Integer, construction)).expression;
    } else if (id == "shape_sparse") {
        auto diagonal = take(integer(2, construction)), side = take(integer(-1, construction));
        std::vector<sparse::Triplet> entries;
        if (levels > entries.max_size() / 3) throw std::length_error("matrix too large");
        entries.reserve(3 * levels - 2);
        for (std::size_t i = 0; i < levels; ++i) {
            if (i) entries.push_back({i, i - 1, side});
            entries.push_back({i, i, diagonal});
            if (i + 1 < levels) entries.push_back({i, i + 1, side});
        }
        matrix = take(sparse::from_triplets(levels, levels, std::move(entries), construction));
        if (!matrix) throw std::runtime_error("unresolved sparse matrix");
        input = take(vector(std::vector<Expression>(levels, input), construction));
    } else if (id == "shape_series") {
        auxiliary.assign(levels, input);
    } else if (operation == "roots") {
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
        else if (real_primitive) result(calculus::evaluate_real(input, context));
        else if (operation == "primitive") result(calculus::antiderivative(input, variable, context));
        else if (operation == "differentiate") result(calculus::differentiate(input, variable, context));
        else if (operation == "expand") result(algebra::expand(input, context));
        else if (operation == "factor") result(algebra::factor(input, context));
        else if (operation == "approximate") actual = take(approximate(input, policy.precision, context));
        else if (operation == "normalize") actual = take(semantics::normalize(input, context));
        else if (operation == "simplify") result(semantics::simplify(input, context));
        else if (operation == "coefficients") {
            auto polynomial = take(algebra::coefficients(input, variable, algebra::CoefficientDomain::Integer, context));
            if (!polynomial) throw std::runtime_error("unrecognized integer polynomial");
            conditions = std::move(polynomial->conditions);
            actual = take(vector(std::move(polynomial->coefficients), context));
        } else if (operation == "matvec") {
            auto product = take(sparse::multiply(*matrix, input, context));
            if (!product) throw std::runtime_error("unresolved sparse product");
            actual = std::move(*product);
        } else if (operation == "multiply_series") {
            actual = take(vector(take(analysis::multiply_series(auxiliary, auxiliary, levels, context)), context));
        } else if (operation == "set_builder") actual = take(set_builder(variable, auxiliary[0], input, context));
        else if (operation == "finite_set") actual = take(collections::finite_set({input, auxiliary[0]}, context));
        else if (operation == "same_structure") {
            if (!same_structure(input, auxiliary[0])) throw std::runtime_error("DAG copies differ");
            verdict = static_cast<int>(semantics::Verdict::Proven);
            status = "PROOF";
        } else if (operation == "query") {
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
        std::cout << ",\"repetition\":" << repetition << ",\"phase\":\"production\",\"operation\":";
        quoted(std::cout, fixture.operation);
        std::cout << ",\"input\":";
        quoted(std::cout, fixture.input);
        std::cout << ",\"instrumented\":" << (detail::profile::enabled ? "true" : "false");
        error_fields(failure);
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
    if (operation == "approximate" && (!actual.number_properties() || actual.precision() != policy.precision))
        throw std::runtime_error("constant did not evaluate at the requested precision");
    std::optional<bool> core_valid;
    double core_wall = 0, core_cpu = 0;
    std::size_t core_steps = 0;
    detail::profile::Snapshot core_counters;
    if (core_check && (operation == "number" || shape || id == "dag_coefficients")) {
        Context verification(budget, policy, assumptions);
        detail::profile::reset();
        const auto check_start = Clock::now();
        const auto check_cpu = cpu_time();
        if (operation == "number") core_valid = take(numeric_equal(actual, input, verification));
        else if (id == "shape_deep" || id == "shape_wide") core_valid = same_structure(actual, input);
        else if (id == "shape_left" || id == "shape_right") {
            auto multiple = levels == 1 ? parameter :
                take(multiply(take(numbers::from_unsigned(levels, verification)), parameter, verification));
            auto expected = take(id == "shape_left" ? add(variable, multiple, verification) :
                add(multiple, variable, verification));
            core_valid = same_structure(actual, expected);
        } else {
            const auto count = id == "dag_coefficients" ? 2 : levels;
            core_valid = actual.kind() == ExpressionKind::Vector && actual.child_count() == count;
            for (std::size_t i = 0; *core_valid && i < count; ++i) {
                std::uint64_t expected = 1;
                if (id == "dag_coefficients") expected = i ? UINT64_C(1) << levels : 0;
                if (id == "shape_sparse") expected = (i == 0) + (i + 1 == count);
                if (id == "shape_series") expected = i + 1;
                const auto value = take(actual.child(i));
                core_valid = !value.precision() && take(numbers::to_uint64(value, verification)) == expected;
            }
        }
        core_wall = seconds(check_start);
        core_cpu = cpu_time() - check_cpu;
        core_steps = verification.steps_used();
        core_counters = detail::profile::snapshot();
    }
    Context report(budget, policy, assumptions);
    std::size_t obligations = 0;
    std::cout << "{\"case\":";
    quoted(std::cout, fixture.id);
    std::cout << ",\"repetition\":" << repetition << ",\"phase\":\"production\",\"operation\":";
    quoted(std::cout, real_primitive ? "primitive" : fixture.operation);
    std::cout << ",\"input\":";
    quoted(std::cout, fixture.input);
    std::cout << ",\"variable\":";
    quoted(std::cout, fixture.variable);
    std::cout << ",\"domain\":\"" << (real_primitive ? "real coordinate" : "real coordinate; finite real a")
        << "\",\"positive_parameter\":" << (positive_parameter ? "true" : "false")
        << ",\"seed\":null,\"precision\":" << policy.precision << ",\"max_steps\":" << (budget.max_steps == Budget::unlimited ? 0 : budget.max_steps)
        << ",\"construct_wall_seconds\":" << construct_wall << ",\"construct_cpu_seconds\":" << construct_cpu_seconds
        << ",\"construct_steps\":" << construction.steps_used() << ",\"wall_seconds\":" << wall
        << ",\"cpu_seconds\":" << cpu_seconds << ",\"steps\":" << steps
        << ",\"input_nodes\":" << (dag ? dag_nodes(input) : operation == "multiply_series" ? levels : nodes(input))
        << ",\"output_nodes\":" << (dag ? dag_nodes(actual) : nodes(actual, real_primitive ? &obligations : nullptr)) << ",\"status\":";
    quoted(std::cout, status);
    if (dag || shape) {
        // Text expansion and serialization would skew peak memory.
        std::cout << ",\"structural_hash\":" << structural_hash(actual);
    } else {
        std::cout << ",\"actual\":";
        quoted(std::cout, take(display(actual, report)));
        std::cout << ",\"graph\":";
        quoted(std::cout, take(encode(actual, report)));
    }
    std::cout << ",\"workload\":{";
    if (dag) {
        const auto recurrence = id == "dag_sum" || id == "dag_coefficients" ? "t+t" :
            id == "dag_product" ? "t*t" : id == "dag_braid" ? "(t+u,t-u); u=y" :
            id == "dag_overlap" ? "sin(t)+cos(previous)" : "sin(t)+cos(t)";
        std::cout << "\"recurrence\":\"" << recurrence << "\",\"levels\":" << levels;
    } else if (shape) {
        std::cout << "\"levels\":" << levels;
        if (matrix) std::cout << ",\"rows\":" << levels << ",\"stored_entries\":" << matrix->stored_entries()
            << ",\"bands\":[-1,2,-1],\"rhs\":\"ones\"";
        else if (operation == "multiply_series") std::cout << ",\"order\":" << levels << ",\"coefficients\":\"ones\"";
        else if (operation == "coefficients") std::cout << ",\"degree\":" << levels - 1 << ",\"coefficients\":\"ones\"";
        else if (id == "shape_wide") std::cout << ",\"terms\":\"x0,...,x(n-1)\"";
        else std::cout << ",\"recurrence\":\"" << (id == "shape_deep" ? "sin(t)" : id == "shape_left" ? "t+a" : "a+t") << '"';
    } else if (real_primitive)
        std::cout << "\"entry\":\"calculus::evaluate_real\",\"remaining_integrals\":" << obligations;
    else if (operation == "roots")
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
        const IdealFixture *ideal = nullptr;
        bool solve_only = false, basis_only = false;
        std::string_view method = "buchberger";
        Budget budget;
        NumericalPolicy policy;
        policy.precision = 34;
        std::size_t repeat = 1;
        std::size_t levels = 13;
        bool core_check = false;
        for (int i = 1; i < argc; ++i) {
            const std::string argument(argv[i]);
            if (argument == "--basis-only") { basis_only = true; continue; }
            if (argument == "--solve-only") {
                solve_only = true;
                continue;
            }
            if (argument == "--core-check") {
                core_check = true;
                continue;
            }
            if (argument == "--help") {
                std::cout << "lmcas_benchmark --case ID [--precision 34] [--steps 0] [--repeat 1] [--core-check] [--levels 13]\n"
                    "Use --list for fixtures. Levels sets DAG depth or shape size/order. Steps 0 means unlimited; other Budget limits are unlimited.\n"
                    "Construction and production are measured separately; display/encoding are outside both.\n"
                    "--basis-only stops after the g09 basis; --algorithm selects buchberger, f5, f4 or modular.\n"
                    "g09 cases measure each stage with its own step budget. --solve-only skips diagnostic stages.\n";
                return 0;
            }
            if (argument == "--list") {
                for (const auto &entry : fixtures) std::cout << entry.id << '\n';
                for (const auto &entry : ideals) std::cout << entry.id << '\n';
                return 0;
            }
            if (i + 1 == argc) throw std::invalid_argument("missing option value");
            const char *value = argv[++i];
            if (argument == "--algorithm") method = value;
            else if (argument == "--case") {
                if (fixture || ideal) throw std::invalid_argument("expected one case");
                for (const auto &entry : fixtures) if (value == std::string_view(entry.id)) fixture = &entry;
                for (const auto &entry : ideals) if (value == std::string_view(entry.id)) ideal = &entry;
                if (!fixture && !ideal) throw std::invalid_argument("unknown case");
            } else if (argument == "--steps") {
                const auto steps = positive(value, true);
                budget.max_steps = steps == 0 ? Budget::unlimited : steps;
            } else if (argument == "--repeat") repeat = positive(value);
            else if (argument == "--levels") levels = positive(value);
            else if (argument == "--precision") {
                const auto precision = positive(value);
                if (precision > std::size_t(std::numeric_limits<std::int64_t>::max())) throw std::invalid_argument("precision out of range");
                policy.precision = static_cast<std::int64_t>(precision);
            } else throw std::invalid_argument("unknown option");
        }
        if (!fixture && !ideal) throw std::invalid_argument("--case is required; use --list");
        if ((basis_only || method != "buchberger") && (!ideal || solve_only))
            throw std::invalid_argument("basis options require a g09 diagnostic stage");
        if (solve_only && !ideal) throw std::invalid_argument("--solve-only requires a g09 case");
        int result = 0;
        for (std::size_t i = 0; i < repeat; ++i)
            result |= ideal ? run_ideal(*ideal, i, budget, policy, solve_only, basis_only, method) :
                run(*fixture, i, budget, policy, core_check, levels);
        return result;
    } catch (const Failure &failure) {
        std::cerr << "construction/report failure: " << failure.message << '\n';
        return 1;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
