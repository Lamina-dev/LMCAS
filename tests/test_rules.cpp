#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

static_assert(!std::is_default_constructible_v<Rule>);
static_assert(!std::is_constructible_v<Rule, Expression, Expression>);
static_assert(std::is_nothrow_copy_constructible_v<Rule>);

template<class T>
T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}

template<class T>
bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}

std::string frame(const std::string &text) {
    return std::to_string(text.size()) + ':' + text;
}

std::string next_frame(const std::string &text, std::size_t &offset) {
    const auto colon = text.find(':', offset);
    const auto size = static_cast<std::size_t>(std::stoull(text.substr(offset, colon - offset)));
    const auto result = text.substr(colon + 1, size);
    offset = colon + 1 + size;
    return result;
}

Expression replace_leaf(const Expression &expression, const Expression &replacement, Context &context) {
    auto encoded = value(encode(expression, context));
    const auto leaf = value(encode(replacement, context));
    std::size_t source = encoded.find(';') + 1;
    std::size_t target = leaf.find(';') + 1;
    (void)next_frame(encoded, source);
    (void)next_frame(leaf, target);
    const auto begin = source;
    (void)next_frame(encoded, source);
    encoded.replace(begin, source - begin, frame(next_frame(leaf, target)));
    return value(decode(encoded, context));
}

bool simultaneous() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto three = value(integer(3, context)), four = value(integer(4, context));
    const auto xy = value(rule(x, y, context)), y3 = value(rule(y, three, context));
    CHECK(same_structure(value(substitute(x, std::vector<Rule>{xy, y3}, context)), y));
    CHECK(same_structure(value(substitute(x, std::vector<Rule>{y3, xy}, context)), y));
    const auto sum = value(add(x, y, context));
    const auto replaced = value(substitute(sum, std::vector<Rule>{xy, y3}, context));
    CHECK(replaced.kind() == ExpressionKind::Add);
    CHECK(same_structure(value(replaced.child(0)), y));
    CHECK(same_structure(value(replaced.child(1)), three));
    const auto whole = value(rule(sum, four, context));
    CHECK(same_structure(value(substitute(sum, std::vector<Rule>{xy, whole}, context)), four));
    CHECK(same_structure(value(substitute(sum, std::vector<Rule>{whole, xy}, context)), four));
    const auto saved = value(rule(x, sum, context));
    CHECK(same_structure(value(substitute(x, std::vector<Rule>{saved, y3}, context)), sum));

    const auto conflict = value(rule(y, four, context));
    CHECK(fails(substitute(x, std::vector<Rule>{y3, conflict}, context), ErrorCode::ConflictingRules));
    const auto duplicate = value(rule(value(symbol("y", context)), value(integer(3, context)), context));
    CHECK(same_structure(value(substitute(y, std::vector<Rule>{y3, duplicate}, context)), three));
    CHECK(same_structure(y3, duplicate));
    CHECK(structural_hash(y3) == structural_hash(duplicate));
    CHECK(!same_structure(y3, conflict));
    CHECK(same_structure(value(substitute(sum, std::vector<Rule>{}, context)), sum));
    CHECK(same_structure(saved.right(), sum));
    return true;
}

bool raw_structure() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto three = value(integer(3, context)), four = value(integer(4, context));
    const auto source = value(add(x, four, context));
    const auto raw = value(substitute(source, value(rule(x, three, context)), context));
    CHECK(raw.kind() == ExpressionKind::Add);
    CHECK(same_structure(value(raw.child(0)), three));
    CHECK(same_structure(value(raw.child(1)), four));
    const auto saved = value(rule(x, raw, context));
    const auto replaced = value(substitute(x, saved, context));
    CHECK(same_structure(replaced, raw));
    CHECK(value(encode(replaced, context)) == value(encode(raw, context)));
    const auto simplified = value(semantics::simplify(replaced, context));
    CHECK(same_structure(simplified.expression(), value(integer(7, context))));
    CHECK(saved.right().kind() == ExpressionKind::Add);
    const auto rewritten = value(rewrite(source, value(rule(x, three, context)), {}, context));
    CHECK(same_structure(rewritten, raw));
    return true;
}

bool captures() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto a = value(symbol("a", context)), b = value(symbol("b", context));
    const auto pair = value(symbolic_function("pair", 2, context));
    const auto pattern = value(apply(pair, {x, y}, context));
    const auto input = value(apply(pair, {a, b}, context));
    const auto result = value(match_expr(input, pattern, {y, x, y}, context));
    CHECK(result && result->size() == 2);
    CHECK(same_structure((*result)[0].variable, y) && same_structure((*result)[0].value, b));
    CHECK(same_structure((*result)[1].variable, x) && same_structure((*result)[1].value, a));
    CHECK(value(match_expr(input, input, {}, context))->empty());
    CHECK(!value(match_expr(input, pattern, {}, context)));
    CHECK(!value(match_expr(value(add(input, a, context)), pattern, {x, y}, context)));
    const auto repeated = value(apply(pair, {x, x}, context));
    CHECK(!value(match_expr(input, repeated, {x}, context)));
    const auto shared = value(apply(pair, {input, input}, context));
    const auto captured = value(match_expr(shared, repeated, {x}, context));
    CHECK(captured && captured->size() == 1 && same_structure((*captured)[0].value, input));

    const auto real_x = value(Assumptions::create({{x, semantics::Property::Real}}, context));
    Context assumptions({}, {}, real_x);
    CHECK(!value(match_expr(value(add(x, y, context)), value(add(y, x, context)), {}, assumptions)));
    CHECK(!value(match_expr(value(subtract(x, x, context)), value(integer(0, context)), {}, assumptions)));
    return true;
}

bool precision_and_zero() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto one = value(integer(1, context));
    const auto p3 = value(approximate(one, 3, context)), p15 = value(approximate(one, 15, context));
    const auto pair = value(symbolic_function("pair", 2, context));
    const auto pattern = value(apply(pair, {x, x}, context));
    const auto mixed = value(apply(pair, {p3, p15}, context));
    CHECK(!value(match_expr(mixed, pattern, {x}, context)));
    const auto equal = value(apply(pair, {p3, p3}, context));
    const auto result = value(match_expr(equal, pattern, {x}, context));
    CHECK(result && (*result)[0].value.precision() == 3);
    CHECK(value(encode((*result)[0].value, context)) == value(encode(p3, context)));
    const auto cohort_record = frame("N") + frame("N1A" + frame("3") + frame("1.00"));
    const auto cohort = value(decode("LMCAS-GRAPH/1;" + frame("1") + frame(cohort_record) + frame("0"), context));
    CHECK(value(numeric_equal(p3, cohort, context)));
    const auto cohort_capture = value(match_expr(cohort, x, {x}, context));
    CHECK(cohort_capture && value(encode((*cohort_capture)[0].value, context)) == value(encode(cohort, context)));
    const auto cohort_list = value(vector({one, one, p3}, context));
    const auto cohort_replaced = value(substitute(cohort_list, value(rule(p3, cohort, context)), context));
    CHECK(value(encode(value(cohort_replaced.child(2)), context)) == value(encode(cohort, context)));
    const auto two_variables = value(apply(pair, {x, y}, context));
    const auto all = value(match_expr(mixed, two_variables, {x, y}, context));
    CHECK(all && all->size() == 2 && (*all)[0].value.precision() == 3 && (*all)[1].value.precision() == 15);
    CHECK(!value(match_expr(value(approximate(y, 15, context)), value(approximate(x, 3, context)), {x}, context)));
    CHECK(value(match_expr(value(approximate(y, 3, context)), value(approximate(x, 3, context)), {x}, context)));

    const auto positive = value(import_binary64(0.0, context)), negative = value(import_binary64(-0.0, context));
    const auto zeros = value(apply(pair, {positive, negative}, context));
    CHECK(!value(match_expr(zeros, pattern, {x}, context)));
    const auto captured = value(match_expr(negative, x, {x}, context));
    CHECK(captured && (*captured)[0].value.number_properties()->signbit);
    CHECK(value(encode((*captured)[0].value, context)) == value(encode(negative, context)));
    const auto collection = value(vector({positive, one, positive}, context));
    const auto changed = value(substitute(collection, value(rule(positive, negative, context)), context));
    CHECK(value(changed.child(0)).number_properties()->signbit);
    CHECK(value(changed.child(2)).number_properties()->signbit);
    CHECK(value(collection.child(0)).number_properties()->signbit == false);
    CHECK(fails(substitute(one, std::vector<Rule>{value(rule(x, p3, context)), value(rule(x, p15, context))}, context),
                ErrorCode::ConflictingRules));
    return true;
}

bool round_result_precision() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    for (const auto precision : {3, 15}) {
        const auto pattern = value(round_result(x, precision, context));
        const auto input = value(round_result(y, precision, context));
        const auto different = value(round_result(y, precision == 3 ? 15 : 3, context));
        CHECK(pattern.kind() == ExpressionKind::RoundResult && pattern.precision() == precision);
        CHECK(!value(match_expr(different, pattern, {x}, context)));
        const auto captured = value(match_expr(input, pattern, {x}, context));
        CHECK(captured && captured->size() == 1);
        CHECK(same_structure((*captured)[0].variable, x) && same_structure((*captured)[0].value, y));
        const auto replacement = value(rule(pattern, x, context));
        CHECK(same_structure(value(rewrite(different, replacement, {x}, context)), different));
        CHECK(same_structure(value(rewrite(input, replacement, {x}, context)), y));
    }
    return true;
}

bool names_and_functions() {
    Context context;
    const std::string bytes{'f', '\0', static_cast<char>(0xff), '"', '\\'};
    const auto named = value(symbol(bytes, context)), empty = value(symbol("", context));
    const auto x = value(symbol("x", context));
    const auto f = value(symbolic_function(bytes, 3, context));
    const auto input = value(apply(f, {empty, named, empty}, context));
    const auto variables = value(free_variables(input, context));
    CHECK(variables.size() == 2);
    CHECK(variables[0].symbol_name().empty() && variables[1].symbol_name() == bytes);
    const auto target_only = value(apply(f, {x, x, x}, context));
    const auto only_x = value(free_variables(target_only, context));
    CHECK(only_x.size() == 1 && same_structure(only_x[0], x));
    CHECK(fails(match_expr(target_only, target_only, {named}, context), ErrorCode::InvalidPatternVariables));
    const auto replaced = value(substitute(target_only, value(rule(named, empty, context)), context));
    CHECK(same_structure(replaced, target_only));
    const auto nullary = value(symbolic_function(bytes, 0, context));
    const auto call = value(apply(nullary, {}, context));
    CHECK(value(free_variables(call, context)).empty());
    CHECK(value(match_expr(call, call, {}, context)));
    CHECK(!value(match_expr(call, named, {}, context)));
    const auto sin_decl = value(symbolic_function("sin", 1, context));
    const auto builtin = value(apply(Function::Sin, x, context));
    const auto uninterpreted = value(apply(sin_decl, {x}, context));
    CHECK(!value(match_expr(uninterpreted, builtin, {x}, context)));
    const auto other = value(symbolic_function("other", 3, context));
    CHECK(!value(match_expr(value(apply(other, {x, x, x}, context)), target_only, {x}, context)));
    const auto input_match = value(match_expr(input, value(apply(f, {x, named, x}, context)), {x, named}, context));
    CHECK(input_match && input_match->size() == 2);
    CHECK((*input_match)[0].value.symbol_name().empty() && (*input_match)[1].value.symbol_name() == bytes);
    return true;
}

bool postorder() {
    Context context;
    const auto x = value(symbol("x", context)), a = value(symbol("a", context));
    const auto f = value(symbolic_function("f", 1, context));
    const auto g = value(symbolic_function("g", 1, context));
    const auto fx = value(apply(f, {x}, context));
    const auto fa = value(apply(f, {a}, context));
    const auto nested = value(apply(f, {fa}, context));
    const auto remove = value(rule(fx, x, context));
    CHECK(same_structure(value(rewrite(nested, remove, {x}, context)), a));
    CHECK(same_structure(value(rewrite(nested, value(rule(fa, a, context)), {}, context)), a));
    const auto grow = value(rule(fx, value(apply(f, {fx}, context)), context));
    const auto grown = value(rewrite(fa, grow, {x}, context));
    CHECK(same_structure(grown, nested));
    const auto rename = value(rule(fx, value(apply(g, {x}, context)), context));
    const auto ga = value(apply(g, {a}, context));
    CHECK(same_structure(value(rewrite(nested, rename, {x}, context)), value(apply(g, {ga}, context))));

    const auto y = value(symbol("y", context));
    const auto pair = value(symbolic_function("pair", 2, context));
    const auto swap = value(rule(value(apply(pair, {x, y}, context)), value(apply(pair, {y, x}, context)), context));
    const auto original = value(apply(pair, {y, a}, context));
    const auto swapped = value(rewrite(original, swap, {x, y}, context));
    CHECK(same_structure(swapped, value(apply(pair, {a, y}, context))));
    const auto wildcard = value(rule(x, fx, context));
    CHECK(same_structure(value(rewrite(a, wildcard, {x}, context)), fa));
    CHECK(same_structure(value(rewrite(fa, wildcard, {x}, context)), value(apply(f, {nested}, context))));
    return true;
}

bool all_nodes() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto replacement = value(rule(x, y, context));
    const auto two = value(integer(2, context));
    const std::vector<Expression> nodes{
        value(add(x, two, context)), value(subtract(x, two, context)),
        value(multiply(x, two, context)), value(divide(x, two, context)),
        value(power(x, two, context)), value(negate(x, context)),
        value(approximate(x, 7, context)), value(complex(x, two, context)),
        value(apply(Function::Sin, x, context))};
    for (const auto &node : nodes) {
        const auto replaced = value(substitute(node, replacement, context));
        CHECK(replaced.kind() == node.kind());
        CHECK(same_structure(value(replaced.child(0)), y));
        if (node.kind() == ExpressionKind::Approximate) CHECK(replaced.precision() == 7);
        const auto matched = value(match_expr(replaced, node, {x}, context));
        CHECK(matched && matched->size() == 1 && same_structure((*matched)[0].value, y));
        CHECK(same_structure(value(rewrite(node, replacement, {}, context)), replaced));
    }
    const auto list = value(vector({two, two, x, x}, context));
    const auto changed = value(substitute(list, replacement, context));
    CHECK(changed.shape() == list.shape());
    CHECK(same_structure(value(changed.child(2)), y) && same_structure(value(changed.child(3)), y));
    const auto square = value(matrix(2, 2, {x, two, two, x}, context));
    const auto rewritten = value(rewrite(square, replacement, {}, context));
    CHECK(rewritten.shape() == square.shape());
    CHECK(same_structure(value(rewritten.child(0)), y) && same_structure(value(rewritten.child(3)), y));
    CHECK(same_structure(value(substitute(square, value(rule(y, two, context)), context)), square));
    CHECK(value(free_variables(square, context)).size() == 1);
    CHECK(same_structure(value(substitute(two, replacement, context)), two));
    CHECK(fails(rule(list, x, context), ErrorCode::InvalidArgument));
    CHECK(fails(rule(x, list, context), ErrorCode::InvalidArgument));
    CHECK(fails(match_expr(list, x, {x}, context), ErrorCode::InvalidArgument));
    CHECK(fails(match_expr(x, list, {x}, context), ErrorCode::InvalidArgument));
    return true;
}

bool invalid_variables() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto one = value(integer(1, context));
    const auto replacement = value(rule(x, y, context));
    CHECK(fails(match_expr(one, x, {one}, context), ErrorCode::InvalidPatternVariables));
    CHECK(fails(match_expr(one, x, {y}, context), ErrorCode::InvalidPatternVariables));
    CHECK(fails(match_expr(one, x, {value(add(x, y, context))}, context), ErrorCode::InvalidPatternVariables));
    CHECK(fails(rewrite(one, replacement, {y}, context), ErrorCode::InvalidPatternVariables));
    CHECK(fails(rewrite(one, replacement, {one}, context), ErrorCode::InvalidPatternVariables));
    const auto duplicate = value(match_expr(one, x, {x, value(symbol("x", context))}, context));
    CHECK(duplicate && duplicate->size() == 1);
    auto moved = x;
    const auto retained = std::move(moved);
    CHECK(fails(match_expr(one, x, {moved}, context), ErrorCode::InvalidPatternVariables));
    CHECK(fails(rewrite(one, replacement, {moved}, context), ErrorCode::InvalidPatternVariables));
    CHECK(same_structure(retained, x));
    return true;
}

bool definedness() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto inverse = value(divide(one, x, context));
    const auto to_zero = value(rule(x, zero, context));
    CHECK(fails(substitute(inverse, to_zero, context), ErrorCode::Domain));
    CHECK(fails(rewrite(inverse, to_zero, {}, context), ErrorCode::Domain));
    const auto unresolved = value(substitute(inverse, value(rule(x, y, context)), context));
    CHECK(unresolved.kind() == ExpressionKind::Divide);
    CHECK(value(semantics::query(unresolved, semantics::Property::Defined, context)).verdict() ==
          semantics::Verdict::Undetermined);
    const auto logarithm = value(apply(Function::Ln, x, context));
    const auto undefined = replace_leaf(logarithm, zero, context);
    const auto saved = value(rule(y, undefined, context));
    CHECK(same_structure(saved.right(), undefined));
    CHECK(fails(substitute(y, saved, context), ErrorCode::Domain));
    CHECK(fails(rewrite(y, saved, {}, context), ErrorCode::Domain));
    CHECK(same_structure(value(substitute(one, saved, context)), one));
    CHECK(fails(substitute(undefined, std::vector<Rule>{}, context), ErrorCode::Domain));
    const auto collection = value(vector({x, inverse}, context));
    CHECK(fails(substitute(collection, to_zero, context), ErrorCode::Domain));
    CHECK(same_structure(value(collection.child(0)), x));
    CHECK(same_structure(value(collection.child(1)), inverse));
    CHECK(value(match_expr(undefined, undefined, {}, context)));
    return true;
}

bool failures_and_moves() {
    Context source;
    const auto x = value(symbol("x", source)), y = value(symbol("y", source));
    const auto replacement = value(rule(x, y, source));
    const auto source_tree = value(add(x, y, source));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(rule(x, y, cancelled), ErrorCode::Cancelled));
    CHECK(fails(substitute(x, replacement, cancelled), ErrorCode::Cancelled));
    CHECK(fails(substitute(x, std::vector<Rule>{}, cancelled), ErrorCode::Cancelled));
    CHECK(fails(free_variables(x, cancelled), ErrorCode::Cancelled));
    CHECK(fails(match_expr(x, x, {x}, cancelled), ErrorCode::Cancelled));
    CHECK(fails(rewrite(x, replacement, {}, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    CHECK(fails(rule(x, y, limited), ErrorCode::ResourceLimit));
    CHECK(fails(substitute(x, replacement, limited), ErrorCode::ResourceLimit));
    CHECK(fails(free_variables(x, limited), ErrorCode::ResourceLimit));
    CHECK(fails(match_expr(x, x, {x}, limited), ErrorCode::ResourceLimit));
    CHECK(fails(rewrite(x, replacement, {}, limited), ErrorCode::ResourceLimit));
    budget = Budget{};
    budget.max_output_nodes = 3;
    Context output_limited(budget);
    const auto grow = value(rule(x, source_tree, source));
    CHECK(fails(substitute(source_tree, grow, output_limited), ErrorCode::ResourceLimit));
    CHECK(same_structure(value(source_tree.child(0)), x));
    budget = Budget{};
    budget.max_depth = 1;
    Context shallow(budget);
    CHECK(fails(free_variables(source_tree, shallow), ErrorCode::ResourceLimit));
    CHECK(fails(rule(source_tree, x, shallow), ErrorCode::ResourceLimit));
    const auto large = value(vector({source_tree, source_tree}, source));
    budget = Budget{};
    budget.max_output_nodes = 6;
    Context occurrences(budget);
    CHECK(fails(substitute(large, std::vector<Rule>{}, occurrences), ErrorCode::ResourceLimit));

    bool wrong_thread = false;
    std::thread worker([&] {
        wrong_thread = fails(rule(x, y, source), ErrorCode::WrongThread) &&
            fails(substitute(x, replacement, source), ErrorCode::WrongThread) &&
            fails(free_variables(x, source), ErrorCode::WrongThread) &&
            fails(match_expr(x, x, {x}, source), ErrorCode::WrongThread) &&
            fails(rewrite(x, replacement, {}, source), ErrorCode::WrongThread);
    });
    worker.join();
    CHECK(wrong_thread);
    auto moved_expression = x;
    const auto live_expression = std::move(moved_expression);
    CHECK(fails(rule(moved_expression, y, source), ErrorCode::InvalidArgument));
    CHECK(fails(rule(y, moved_expression, source), ErrorCode::InvalidArgument));
    CHECK(fails(substitute(moved_expression, replacement, source), ErrorCode::InvalidArgument));
    CHECK(fails(free_variables(moved_expression, source), ErrorCode::InvalidArgument));
    CHECK(fails(match_expr(x, moved_expression, {}, source), ErrorCode::InvalidArgument));
    CHECK(fails(match_expr(moved_expression, x, {}, source), ErrorCode::InvalidArgument));
    CHECK(fails(rewrite(moved_expression, replacement, {}, source), ErrorCode::InvalidArgument));
    auto moved_rule = replacement;
    const auto live_rule = std::move(moved_rule);
    CHECK(fails(substitute(x, moved_rule, source), ErrorCode::InvalidArgument));
    CHECK(fails(substitute(y, std::vector<Rule>{replacement, moved_rule}, source), ErrorCode::InvalidArgument));
    CHECK(fails(rewrite(x, moved_rule, {}, source), ErrorCode::InvalidArgument));
    CHECK(structural_hash(moved_rule) == 0 && same_structure(moved_rule, moved_rule));
    CHECK(!same_structure(moved_rule, live_rule));
    CHECK(same_structure(live_expression, x) && same_structure(live_rule, replacement));
    return true;
}

bool binding_variables() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto inner = value(integral(x, {x, x, y}, context));
    const auto outer = value(integral(inner, {x, zero, one}, context));
    const auto free = value(free_variables(outer, context));
    CHECK(free.size() == 1 && same_structure(free[0], y));
    const auto endpoint = value(integral(outer, {y, x, one}, context));
    const auto endpoint_free = value(free_variables(endpoint, context));
    CHECK(endpoint_free.size() == 1 && same_structure(endpoint_free[0], x));
    const auto closed = value(integral(x, {x, zero, one}, context));
    CHECK(value(free_variables(closed, context)).empty());
    CHECK(same_structure(value(substitute(closed, value(rule(x, y, context)), context)), closed));
    CHECK(same_structure(value(rewrite(closed, value(rule(x, y, context)), {}, context)), closed));
    CHECK(same_structure(value(substitute(closed, std::vector<Rule>{}, context)), closed));
    CHECK(fails(match_expr(closed, closed, {x}, context), ErrorCode::InvalidPatternVariables));
    CHECK(fails(rewrite(closed, value(rule(closed, one, context)), {x}, context),
                ErrorCode::InvalidPatternVariables));

    const auto pattern = value(integral(x, {x, zero, x}, context));
    const auto input = value(integral(x, {x, zero, y}, context));
    const auto matched = value(match_expr(input, pattern, {x}, context));
    CHECK(matched && matched->size() == 1 && same_structure((*matched)[0].value, y));
    const auto other_binder = value(integral(y, {y, zero, y}, context));
    CHECK(!value(match_expr(other_binder, pattern, {x}, context)));
    CHECK(same_structure(value(substitute(pattern, value(rule(x, y, context)), context)), input));
    CHECK(same_structure(value(substitute(input, value(rule(input, one, context)), context)), one));
    CHECK(same_structure(value(substitute(input, value(rule(y, x, context)), context)), pattern));
    CHECK(same_structure(value(substitute(input,
        std::vector<Rule>{value(rule(y, x, context)), value(rule(input, one, context))}, context)), one));

    const std::string bytes{'x', '\0', static_cast<char>(0xff)};
    const auto named = value(symbol(bytes, context)), empty = value(symbol("", context));
    const auto unusual = value(integral(named, {named, empty, named}, context));
    const auto unusual_free = value(free_variables(unusual, context));
    CHECK(unusual_free.size() == 2 && same_structure(unusual_free[0], empty) &&
          same_structure(unusual_free[1], named));
    CHECK(fails(match_expr(closed, closed, {y}, context), ErrorCode::InvalidPatternVariables));
    return true;
}

bool binding_substitution() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto z = value(symbol("z", context)), zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto f = value(symbolic_function("f", 1, context));
    const auto pair = value(symbolic_function("pair", 2, context));
    const auto fx = value(apply(f, {x}, context));
    const auto original = value(integral(fx, {x, zero, fx}, context));
    const auto replaced = value(substitute(original, value(rule(fx, y, context)), context));
    CHECK(replaced.binding_scope()->variable == "x");
    CHECK(same_structure(value(replaced.child(0)), fx));
    CHECK(same_structure(value(replaced.child(2)), y));

    const auto body = value(apply(pair, {x, y}, context));
    const auto source = value(integral(body, {x, zero, x}, context));
    const auto to_x = value(rule(y, x, context));
    const auto changed = value(substitute(source, to_x, context));
    const auto renamed = value(symbol(changed.binding_scope()->variable, context));
    CHECK(!same_structure(renamed, x));
    const auto changed_body = value(changed.child(0));
    CHECK(same_structure(value(changed_body.child(0)), renamed));
    CHECK(same_structure(value(changed_body.child(1)), x));
    CHECK(same_structure(value(changed.child(2)), x));
    const auto free = value(free_variables(changed, context));
    CHECK(free.size() == 1 && same_structure(free[0], x));
    CHECK(same_structure(value(substitute(source, value(rule(z, x, context)), context)), source));
    CHECK(fails(substitute(source, std::vector<Rule>{to_x, value(rule(y, z, context))}, context),
                ErrorCode::ConflictingRules));
    const auto simultaneous = value(substitute(source,
        std::vector<Rule>{to_x, value(rule(x, z, context))}, context));
    CHECK(same_structure(value(value(simultaneous.child(0)).child(1)), x));
    CHECK(same_structure(value(simultaneous.child(2)), z));

    const auto inner = value(integral(body, {x, x, one}, context));
    const auto nested = value(integral(value(apply(pair, {x, inner}, context)), {x, zero, x}, context));
    const auto nested_result = value(substitute(nested, to_x, context));
    const auto outer_name = value(symbol(nested_result.binding_scope()->variable, context));
    const auto nested_body = value(nested_result.child(0));
    const auto inner_result = value(nested_body.child(1));
    const auto inner_name = value(symbol(inner_result.binding_scope()->variable, context));
    CHECK(!same_structure(outer_name, x) && !same_structure(inner_name, x));
    CHECK(!same_structure(outer_name, inner_name));
    CHECK(same_structure(value(nested_body.child(0)), outer_name));
    CHECK(same_structure(value(inner_result.child(1)), outer_name));
    CHECK(same_structure(value(value(inner_result.child(0)).child(0)), inner_name));
    CHECK(same_structure(value(value(inner_result.child(0)).child(1)), x));
    CHECK(same_structure(value(nested_result.child(2)), x));
    return true;
}

bool binding_rewrite() {
    Context context;
    const auto x = value(symbol("x", context)), p = value(symbol("p", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto f = value(symbolic_function("f", 1, context));
    const auto g = value(symbolic_function("g", 1, context));
    const auto pair = value(symbolic_function("pair", 2, context));
    const auto fx = value(apply(f, {x}, context)), fp = value(apply(f, {p}, context));
    const auto source = value(integral(fx, {x, zero, one}, context));
    const auto preserve = value(rule(fp, value(apply(g, {p}, context)), context));
    const auto preserved = value(rewrite(source, preserve, {p}, context));
    CHECK(preserved.binding_scope()->variable == "x");
    CHECK(same_structure(value(preserved.child(0)), value(apply(g, {x}, context))));
    CHECK(value(free_variables(preserved, context)).empty());
    const auto introduce = value(rule(fp, value(apply(pair, {p, x}, context)), context));
    const auto introduced = value(rewrite(source, introduce, {p}, context));
    const auto name = value(symbol(introduced.binding_scope()->variable, context));
    CHECK(!same_structure(name, x));
    const auto introduced_body = value(introduced.child(0));
    CHECK(same_structure(value(introduced_body.child(0)), name));
    CHECK(same_structure(value(introduced_body.child(1)), x));
    const auto introduced_free = value(free_variables(introduced, context));
    CHECK(introduced_free.size() == 1 && same_structure(introduced_free[0], x));

    const auto template_integral = value(integral(p, {x, zero, x}, context));
    const auto wrap = value(rule(fp, template_integral, context));
    const auto wrapped = value(rewrite(fx, wrap, {p}, context));
    CHECK(wrapped.binding_scope()->variable != "x");
    CHECK(same_structure(value(wrapped.child(0)), x));
    CHECK(same_structure(value(wrapped.child(2)), x));
    const auto wrapped_bound = value(rewrite(source, wrap, {p}, context));
    CHECK(wrapped_bound.binding_scope()->variable != "x");
    const auto outer_name = value(symbol(wrapped_bound.binding_scope()->variable, context));
    const auto wrapped_inner = value(wrapped_bound.child(0));
    CHECK(wrapped_inner.binding_scope()->variable == "x");
    CHECK(same_structure(value(wrapped_inner.child(0)), outer_name));
    CHECK(same_structure(value(wrapped_inner.child(2)), x));

    const auto inner_pattern = value(integral(p, {x, zero, one}, context));
    const auto remove = value(rule(inner_pattern, p, context));
    const auto inner = value(integral(x, {x, zero, one}, context));
    const auto nested = value(integral(value(apply(pair, {x, inner}, context)), {x, zero, two}, context));
    const auto released = value(rewrite(nested, remove, {p}, context));
    const auto released_name = value(symbol(released.binding_scope()->variable, context));
    CHECK(!same_structure(released_name, x));
    const auto released_body = value(released.child(0));
    CHECK(same_structure(value(released_body.child(0)), released_name));
    CHECK(same_structure(value(released_body.child(1)), x));
    const auto released_free = value(free_variables(released, context));
    CHECK(released_free.size() == 1 && same_structure(released_free[0], x));
    CHECK(same_structure(value(rewrite(inner, remove, {p}, context)), x));
    const auto rounded_body = value(approximate(one, 15, context));
    const auto rounded_integral = value(integral(rounded_body, {x, zero, one}, context));
    CHECK(same_structure(value(rewrite(rounded_integral, remove, {p}, context)), rounded_body));
    const auto no_hit = value(rule(value(apply(g, {p}, context)), x, context));
    CHECK(same_structure(value(rewrite(nested, no_hit, {p}, context)), nested));
    CHECK(same_structure(value(rewrite(source, value(rule(fp, fp, context)), {p}, context)), source));
    const auto grow = value(rule(fp, value(apply(f, {fp}, context)), context));
    const auto grown = value(rewrite(source, grow, {p}, context));
    CHECK(grown.binding_scope()->variable == "x");
    CHECK(same_structure(value(grown.child(0)), value(apply(f, {fx}, context))));

    const auto repeated = value(rule(value(apply(pair, {p, p}, context)), p, context));
    const auto twins = value(apply(pair, {inner, inner}, context));
    CHECK(same_structure(value(rewrite(twins, repeated, {p}, context)), inner));
    const auto release_pair = value(rule(value(apply(pair, {inner_pattern, p}, context)), p, context));
    const auto free_pair = value(apply(pair, {inner, x}, context));
    CHECK(same_structure(value(rewrite(free_pair, release_pair, {p}, context)), x));
    const auto bound_pair = value(integral(free_pair, {x, zero, two}, context));
    CHECK(same_structure(value(rewrite(bound_pair, release_pair, {p}, context)), bound_pair));
    const auto duplicate = value(rule(fp, value(apply(pair, {p, p}, context)), context));
    CHECK(same_structure(value(rewrite(value(apply(f, {inner}, context)), duplicate, {p}, context)), twins));
    const auto y = value(symbol("y", context));
    const auto shadowed = value(rule(fx, value(integral(x, {x, zero, x}, context)), context));
    const auto shadowed_result = value(rewrite(value(apply(f, {y}, context)), shadowed, {x}, context));
    CHECK(shadowed_result.binding_scope()->variable == "x");
    CHECK(same_structure(value(shadowed_result.child(0)), x));
    CHECK(same_structure(value(shadowed_result.child(2)), y));
    return true;
}

bool binding_fresh_names() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    std::vector<Expression> names;
    std::vector<semantics::Condition> facts;
    for (int i = 0; i != 8; ++i) {
        names.push_back(value(symbol("$rule" + std::to_string(i), context)));
        facts.push_back({names.back(), semantics::Property::Real});
    }
    const auto assumptions = value(Assumptions::create(std::move(facts), context));
    Context scoped({}, {}, assumptions);
    const auto source = value(integral(y, {x, zero, one}, context));
    const auto replacement = value(rule(y, x, context));
    const auto changed = value(substitute(source, replacement, scoped));
    CHECK(changed.binding_scope()->variable != "x");
    for (const auto &name : names)
        CHECK(changed.binding_scope()->variable != name.symbol_name());
    const auto declared = value(integral(one, {names[0], zero, one}, context));
    const auto input = value(vector({source, declared}, context));
    const auto declaration_safe = value(substitute(input, replacement, context));
    CHECK(value(declaration_safe.child(0)).binding_scope()->variable != names[0].symbol_name());
    CHECK(same_structure(value(declaration_safe.child(1)), declared));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(substitute(source, replacement, cancelled), ErrorCode::Cancelled));
    CHECK(fails(rewrite(source, replacement, {}, cancelled), ErrorCode::Cancelled));
    CHECK(fails(free_variables(source, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_output_nodes = 3;
    Context limited(budget);
    CHECK(fails(substitute(source, replacement, limited), ErrorCode::ResourceLimit));
    return true;
}

bool condition_substitution() {
    using semantics::Condition;
    using semantics::FunctionalScope;
    using semantics::Property;
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto z = value(symbol("z", context)), a = value(symbol("a", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto interval = value(sets::interval(zero, a, true, false, context));
    const auto body = value(add(x, y, context));
    const Condition source{body, Property::Continuous, false, FunctionalScope{x, interval}};
    const auto x_to_z = value(rule(x, z, context));
    const auto unchanged = value(semantics::substitute(source, x_to_z, context));
    CHECK(same_structure(unchanged, source));
    CHECK(structural_hash(unchanged) == structural_hash(source));
    CHECK(same_structure(value(semantics::substitute(source, std::vector<Rule>{}, context)), source));
    const auto a_to_one = value(rule(a, one, context));
    const auto outside = value(semantics::substitute(source, a_to_one, context));
    CHECK(!outside.truth && outside.property == source.property);
    CHECK(same_structure(outside.subject, source.subject));
    CHECK(same_structure(outside.scope->variable, x));
    CHECK(same_structure(value(outside.scope->interval.child(1)), one));
    CHECK(same_structure(outside.scope->interval, value(sets::interval(zero, one, true, false, context))));

    const auto y_to_x = value(rule(y, x, context));
    const auto capture = value(semantics::substitute(source, y_to_x, context));
    CHECK(!same_structure(capture.scope->variable, x));
    CHECK(same_structure(value(capture.subject.child(0)), capture.scope->variable));
    CHECK(same_structure(value(capture.subject.child(1)), x));
    CHECK(same_structure(capture.scope->interval, interval));
    CHECK(!capture.truth && capture.property == source.property);
    const auto endpoint_only = value(semantics::substitute(source, value(rule(a, x, context)), context));
    CHECK(same_structure(endpoint_only.scope->variable, x));
    CHECK(same_structure(value(endpoint_only.scope->interval.child(1)), x));
    CHECK(same_structure(endpoint_only.subject, source.subject));
    const Condition same_name{body, Property::Continuous, false,
        FunctionalScope{x, value(sets::interval(zero, x, true, false, context))}};
    CHECK(semantics::query(same_name, context));
    CHECK(same_structure(value(semantics::substitute(same_name, std::vector<Rule>{}, context)), same_name));
    const auto outside_name = value(semantics::substitute(same_name, x_to_z, context));
    CHECK(same_structure(outside_name.scope->variable, x));
    CHECK(same_structure(outside_name.subject, body));
    CHECK(same_structure(value(outside_name.scope->interval.child(1)), z));

    const auto nested = value(integral(body, {x, zero, one}, context));
    const Condition shadowed{value(add(nested, x, context)), Property::Bounded, true,
        FunctionalScope{x, interval}};
    CHECK(same_structure(value(semantics::substitute(shadowed, x_to_z, context)), shadowed));
    const auto renamed = value(semantics::substitute(shadowed, y_to_x, context));
    const auto inner = value(renamed.subject.child(0));
    CHECK(renamed.scope->variable.symbol_name() != "x");
    CHECK(inner.binding_scope()->variable != "x");
    CHECK(inner.binding_scope()->variable != renamed.scope->variable.symbol_name());
    CHECK(same_structure(value(renamed.subject.child(1)), renamed.scope->variable));
    CHECK(same_structure(value(value(inner.child(0)).child(1)), x));

    const auto y_to_z = value(rule(y, z, context));
    const auto a_to_y = value(rule(a, y, context));
    const auto simultaneous = value(semantics::substitute(source, std::vector<Rule>{y_to_z, a_to_y}, context));
    CHECK(same_structure(value(simultaneous.subject.child(1)), z));
    CHECK(same_structure(value(simultaneous.scope->interval.child(1)), y));
    CHECK(same_structure(value(semantics::substitute(source,
        std::vector<Rule>{y_to_z, y_to_z}, context)),
        value(semantics::substitute(source, y_to_z, context))));
    CHECK(fails(semantics::substitute(source, std::vector<Rule>{y_to_z, y_to_x}, context),
        ErrorCode::ConflictingRules));
    const Condition negative{y, Property::Nonzero, false};
    const auto negative_result = value(semantics::substitute(negative, y_to_x, context));
    CHECK(!negative_result.truth && !negative_result.scope);
    CHECK(negative_result.property == Property::Nonzero && same_structure(negative_result.subject, x));
    const Condition undefined{value(divide(one, y, context)), Property::Defined, false};
    const auto at_zero = value(semantics::substitute(undefined, value(rule(y, zero, context)), context));
    CHECK(!at_zero.truth && at_zero.property == Property::Defined);
    CHECK(value(semantics::query(at_zero, context)).verdict() == semantics::Verdict::Proven);

    Context cancelled;
    cancelled.cancel();
    CHECK(fails(semantics::substitute(source, y_to_x, cancelled), ErrorCode::Cancelled));
    CHECK(fails(semantics::substitute(source, std::vector<Rule>{}, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    CHECK(fails(semantics::substitute(source, y_to_x, limited), ErrorCode::ResourceLimit));
    budget = Budget{};
    budget.max_output_nodes = 6;
    Context nodes(budget);
    CHECK(fails(semantics::substitute(source, std::vector<Rule>{}, nodes), ErrorCode::ResourceLimit));
    CHECK(same_structure(source.subject, body) && same_structure(source.scope->variable, x));
    return true;
}

bool condition_periodic_capture() {
    using semantics::Condition;
    using semantics::Property;
    Context context;
    const auto x = value(symbol("x", context)), a = value(symbol("a", context));
    const auto zero = value(integer(0, context));
    const auto f = value(symbolic_function("f", 1, context));
    const auto fx = value(apply(f, {x}, context));
    const auto shifted = value(apply(f, {value(add(x, a, context))}, context));
    const Condition source{value(relations::relation(RelationOp::Equal, shifted, fx, context)), Property::Periodic, false};
    const auto a_to_x = value(rule(a, x, context));
    const auto capture = value(semantics::substitute(source, a_to_x, context));
    CHECK(!capture.truth && capture.property == Property::Periodic && !capture.scope);
    const auto coordinate = value(value(capture.subject.child(1)).child(0));
    CHECK(coordinate.kind() == ExpressionKind::Symbol && !same_structure(coordinate, x));
    const auto expected = value(relations::relation(RelationOp::Equal,
        value(apply(f, {value(add(coordinate, x, context))}, context)),
        value(apply(f, {coordinate}, context)), context));
    CHECK(same_structure(capture.subject, expected));

    const auto simultaneous = value(semantics::substitute(source,
        std::vector<Rule>{a_to_x, value(rule(x, zero, context))}, context));
    const auto renamed = value(value(simultaneous.subject.child(1)).child(0));
    CHECK(!same_structure(renamed, x));
    CHECK(same_structure(value(value(simultaneous.subject.child(0)).child(0)),
        value(add(renamed, x, context))));
    CHECK(same_structure(source.subject, value(relations::relation(RelationOp::Equal, shifted, fx, context))));
    return true;
}

bool condition_periodic_substitution() {
    using semantics::Condition;
    using semantics::Property;
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto f = value(symbolic_function("f", 1, context));
    const auto x_two = value(add(x, two, context)), x_one = value(add(x, one, context));
    const Condition source{value(relations::relation(RelationOp::Equal,
        value(apply(f, {x_two}, context)), value(apply(f, {x}, context)), context)), Property::Periodic};
    const auto compound = value(rule(x_two, x_one, context));
    CHECK(same_structure(value(semantics::substitute(source, compound, context)), source));
    CHECK(same_structure(value(semantics::substitute(source, value(rule(x, zero, context)), context)), source));
    CHECK(same_structure(value(semantics::substitute(source, std::vector<Rule>{}, context)), source));
    const auto changed = value(semantics::substitute(source,
        std::vector<Rule>{compound, value(rule(two, one, context))}, context));
    CHECK(same_structure(changed.subject, value(relations::relation(RelationOp::Equal,
        value(apply(f, {x_one}, context)), value(apply(f, {x}, context)), context))));
    CHECK(changed.truth && changed.property == Property::Periodic && !changed.scope);

    Context cancelled;
    cancelled.cancel();
    CHECK(fails(semantics::substitute(source, compound, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    CHECK(fails(semantics::substitute(source, compound, limited), ErrorCode::ResourceLimit));
    return true;
}
}

int main() {
    return simultaneous() && raw_structure() && captures() && precision_and_zero() && round_result_precision() &&
        names_and_functions() && postorder() && all_nodes() && invalid_variables() &&
        definedness() && failures_and_moves() && binding_variables() && binding_substitution() &&
        binding_rewrite() && binding_fresh_names() && condition_substitution() &&
        condition_periodic_capture() && condition_periodic_substitution() ? 0 : 1;
}
