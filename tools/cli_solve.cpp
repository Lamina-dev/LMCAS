#include "cli_solve.hpp"
#include "cli_common.hpp"
#include <lmcas/transcendental.hpp>
#include <lmcas/transcendental_factor.hpp>

namespace lmcas_cli {
namespace {
template<class T> T take(lmcas::Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
} // namespace

lmcas::Outcome<std::string> solve_command(std::string_view mode, const lmcas::Expression &input,
    const lmcas::Expression &variable, lmcas::Context &context) try {
    using namespace lmcas;
    if (mode == "factor_transcendental") {
        auto result = take(algebra::factor_transcendental(input, variable, context));
        if (!result) return std::string("unsupported");
        std::string output = "factors(";
        for (std::size_t i = 0; i < result->factors.size(); ++i) {
            if (i) output += ',';
            output += display_value(result->factors[i], context);
        }
        return conditional(output + ')', result->conditions, context);
    }
    if (mode == "substitution_polynomial") {
        auto result = take(algebra::substitution_polynomial(input, variable, context));
        if (!result) return std::string("unsupported");
        return conditional("substitution(" + display_value(result->variable, context) + ',' +
            display_value(result->atom, context) + ',' + display_value(result->polynomial, context) + ')',
            result->conditions, context);
    }
    auto result = take(solve::transcendental(input, variable, context));
    if (const auto *all = std::get_if<solve::AllRealSolutions>(&result))
        return conditional("all_real_roots", all->conditions, context);
    if (const auto *none = std::get_if<solve::NoRealSolutions>(&result))
        return conditional("no_real_roots", none->conditions, context);
    if (const auto *interval = std::get_if<solve::IntervalCase>(&result))
        return conditional(display_value(interval->intervals, context), interval->conditions, context);
    if (const auto *preimage = std::get_if<solve::RealPreimage>(&result))
        return "preimage(" + display_value(preimage->variable, context) + ',' +
            display_value(preimage->predicate, context) + ')';
    std::string output = "real_roots(";
    const auto &families = std::get<solve::RealSolutionFamilies>(result).values;
    for (std::size_t i = 0; i < families.size(); ++i) {
        if (i) output += ',';
        const auto &family = families[i];
        std::string value = display_value(family.value, context);
        if (!family.integer_parameters.empty()) {
            value.insert(0, "family(");
            for (const auto &parameter : family.integer_parameters)
                value += ",integer(" + display_value(parameter, context) + ')';
            value += ')';
        }
        output += conditional(std::move(value), family.conditions, context);
    }
    return output + ')';
} catch (const lmcas::Failure &failure) { return failure; }
} // namespace lmcas_cli
