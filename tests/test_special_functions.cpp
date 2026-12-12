#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
template<class T> T value(Outcome<T> result) {
    if (!result) { std::fprintf(stderr, "%s\n", result.error().message); std::exit(1); }
    return std::move(result).value();
}
Expression expr(const char *text, Context &context) { return value(parse(text, context)); }
bool number_equal(const Expression &actual, const char *text, Context &context) {
    return actual.kind() == ExpressionKind::Number &&
        value(numeric_equal(actual, expr(text, context), context));
}
bool rounded_equal(const Expression &actual, const char *reference, std::int64_t precision, Context &context) {
    CHECK(actual.kind() == ExpressionKind::Number && actual.precision() == precision);
    CHECK(value(numeric_equal(actual, value(approximate(expr(reference, context), precision, context)), context)));
    return true;
}

bool registry() {
    Context context;
    const char *names[] = {
        "sin", "cos", "exp", "ln", "log10", "sqrt", "abs", "asin", "acos", "atan",
        "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "expm1", "log1p",
        "real_part", "imag_part", "conjugate", "arg", "erf", "erfc", "ei", "si", "ci", "li",
        "gamma", "log_gamma", "digamma", "beta", "lambert_w", "lambert_w_minus_one",
        "atan2", "max", "min", "sign", "floor", "ceil", "round", "log"
    };
    static_assert(sizeof(names) / sizeof(names[0]) == 46);
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    for (std::size_t index = 0; index < 46; ++index) {
        const auto function = static_cast<Function>(index);
        const auto *info = function_info(function);
        CHECK(info && info->function == function && info->name == names[index]);
        CHECK(find_function(names[index]) == function);
        const bool binary = function == Function::Beta || function == Function::Atan2 || function == Function::Log;
        const bool variadic = function == Function::Max || function == Function::Min;
        CHECK(info->minimum_arity == (binary ? 2u : 1u));
        CHECK(variadic ? !info->maximum_arity : info->maximum_arity == info->minimum_arity);
        const auto arguments = variadic ? std::vector<Expression>{x, y, z} :
            binary ? std::vector<Expression>{x, y} : std::vector<Expression>{x};
        const auto call = value(apply(function, arguments, context));
        CHECK(call.function() == function && call.child_count() == arguments.size());
        for (std::size_t i = 0; i < arguments.size(); ++i)
            CHECK(same_structure(value(call.child(i)), arguments[i]));
        const auto encoded = value(encode(call, context));
        CHECK(same_structure(value(decode(encoded, context)), call));
        CHECK(same_structure(value(parse(value(display(call, context)), context)), call));
        const auto empty = apply(function, std::vector<Expression>{}, context);
        CHECK(!empty && empty.error().code == ErrorCode::InvalidArgument);
        if (binary) {
            const auto short_call = apply(function, x, context);
            CHECK(!short_call && short_call.error().code == ErrorCode::InvalidArgument);
        }
        if (!variadic) {
            const auto long_call = apply(function, std::vector<Expression>(info->minimum_arity + 1, x), context);
            CHECK(!long_call && long_call.error().code == ErrorCode::InvalidArgument);
        }
    }
    CHECK(!function_info(static_cast<Function>(std::numeric_limits<int>::max())) &&
          !find_function("unregistered_special"));
    return true;
}

bool endpoints() {
    Context context;
    struct Example { const char *source; const char *expected; };
    const Example examples[] = {
        {"erf(0)", "0"}, {"erfc(0)", "1"}, {"si(0)", "0"},
        {"zeta(0)", "-1/2"}, {"zeta(-1)", "-1/12"}, {"zeta(-2)", "0"}, {"zeta(-3)", "1/120"},
        {"elliptic_e(1)", "1"}, {"zeta(infinity(1))", "1"},
        {"gamma(1)", "1"}, {"gamma(2)", "1"}, {"log_gamma(1)", "0"}, {"log_gamma(2)", "0"},
        {"gamma(6)", "120"}, {"gamma(21)", "2432902008176640000"},
        {"gamma(-1/2)/gamma(1/2)", "-2"}, {"gamma(-3/2)/gamma(7/2)", "32/45"},
        {"gamma(-13/4)/gamma(3/4)", "256/585"}, {"gamma(3/4)/gamma(-13/4)", "585/256"},
        {"gamma(10/3)/gamma(1/3)", "28/27"}, {"gamma(-5/3)/gamma(1/3)", "9/10"},
        {"lambert_w(0)", "0"}, {"lambert_w(exp(1))", "1"},
        {"lambert_w(-exp(-1))", "-1"}, {"lambert_w_minus_one(-exp(-1))", "-1"},
        {"erf(infinity(1))", "1"}, {"erf(infinity(-1))", "-1"},
        {"erfc(infinity(1))", "0"}, {"erfc(infinity(-1))", "2"},
        {"max(-2,7,3,1)", "7"}, {"min(-2,7,3,1)", "-2"},
        {"sign(-3/2)", "-1"}, {"floor(-3/2)", "-2"}, {"ceil(-3/2)", "-1"},
        {"round(-3/2)", "-2"}, {"round(3/2)", "2"}
    };
    for (const auto &example : examples) {
        const auto result = expr(example.source, context);
        CHECK(result.precision() == 0 && number_equal(result, example.expected, context));
        CHECK(same_structure(value(decode(value(encode(result, context)), context)), result));
    }
    return true;
}

bool references() {
    struct Reference { const char *source; const char *expected; };
    // mpmath at 160 decimal digits; Gamma(1/2)=sqrt(pi), Beta(1/2,1/2)=pi,
    // logGamma(1/2)=log(pi)/2, and digamma(1)=-Euler's constant.
    const Reference references[] = {
        {"erf(1)", "0.842700792949714869341220635082609259296066997966302908459937897834717254096010841261983325348144888454158261532021694364852339058255207"},
        {"erfc(1)", "0.157299207050285130658779364917390740703933002033697091540062102165282745903989158738016674651855111545841738467978305635147660941744793"},
        {"gamma(1/2)", "1.77245385090551602729816748334114518279754945612238712821380778985291128459103218137495065673854466541622682362428257066623615286572442"},
        {"gamma(-1/3)", "-4.06235381827920125083586408446354135655798179817038109518206740389134889620522762502750244385891873331930447083009917656242678465775864"},
        {"gamma(-13/4)", "0.536250727916385431030853274634017051066525209428489019615231535388366939208992101628574578309432918025703222804824848700397033696475258"},
        {"log_gamma(1/2)", "0.572364942924700087071713675676529355823647406457655785756811535736068884942413039891811635137744853851004906114348994579524102763961728"},
        {"digamma(1)", "-0.577215664901532860606512090082402431042159335939923598805767234884867726777664670936947063291746749514631447249807082480960504014486543"},
        {"beta(1/2,1/2)", "3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058"},
        {"lambert_w(1)", "0.567143290409783872999968662210355549753815787186512508135131079223045793086684566693219446961752294557638024972866789785452358465940073"},
        {"lambert_w_minus_one(-1/10)", "-3.57715206395729721840939196351199488040179625779307592368352775579168723635057546286146365562084680801773246562759705947055884456905175"}
    };
    for (const auto &reference : references) {
        for (const auto precision : {15, 100}) {
            Context context;
            const auto call = expr(reference.source, context);
            CHECK(call.kind() == ExpressionKind::Call && call.precision() == 0);
            CHECK(rounded_equal(value(approximate(call, precision, context)), reference.expected, precision, context));
            CHECK(rounded_equal(value(round_result(call, precision, context)), reference.expected, precision, context));
        }
    }
    for (const auto precision : {15, 25, 100}) {
        Context context;
        CHECK(rounded_equal(value(approximate(expr("gamma(-1/2)", context), precision, context)),
            "-3.54490770181103205459633496668229036559509891224477425642761557970582256918206436274990131347708933083245364724856514133247230573144885",
            precision, context));
        CHECK(rounded_equal(value(approximate(expr("gamma(7/2)", context), precision, context)),
            "3.32335097044784255118406403126464721774540523022947586540088960597420865860818534007803248138477124765542529429552981999919278662323329",
            precision, context));
        CHECK(rounded_equal(value(approximate(expr("gamma(-13/4)/gamma(3/4)", context), precision, context)),
            "256/585", precision, context));
    }
    return true;
}

bool zeta_rounding() {
    Context context;
    // The tail after 2^-100 is below (1 + 3/99) * 3^-100 and cannot change digit 45.
    const char *reference = "1+1/2^100";
    CHECK(rounded_equal(expr("zeta(approximate(100,45))", context), reference, 45, context));
    const auto reduced = expr("zeta(100)", context);
    CHECK(reduced.precision() == 0);
    CHECK(rounded_equal(value(round_result(reduced, 45, context)), reference, 45, context));
    // For c*pi^100, approximate rounds pi, then the power, then the product.
    CHECK(rounded_equal(value(approximate(reduced, 45, context)),
        "1.00000000000000000000000000000078886090522103", 45, context));
    return true;
}

bool stored_values() {
    Context context;
    struct Example { Function function; double input; const char *expected; };
    const Example examples[] = {
        {Function::Floor, std::nextafter(1.0, 0.0), "0"},
        {Function::Ceil, std::nextafter(1.0, 2.0), "2"},
        {Function::Floor, std::nextafter(-1.0, -2.0), "-2"},
        {Function::Ceil, std::nextafter(-1.0, 0.0), "0"},
        {Function::Round, std::nextafter(1.5, 0.0), "1"},
        {Function::Round, std::nextafter(-1.5, 0.0), "-1"},
        {Function::Sign, std::numeric_limits<double>::denorm_min(), "1"},
        {Function::Sign, -std::numeric_limits<double>::denorm_min(), "-1"},
        {Function::Sign, -0.0, "0"}
    };
    for (const auto &example : examples) {
        const auto imported = value(import_binary64(example.input, context));
        const auto result = value(apply(example.function, imported, context));
        CHECK(result.precision() == 15 && number_equal(result, example.expected, context));
        CHECK(rounded_equal(value(approximate(result, 100, context)), example.expected, 100, context));
    }
    for (const auto rounding : {Rounding::HalfEven, Rounding::HalfDown, Rounding::Floor, Rounding::Ceiling,
                                Rounding::Truncate, Rounding::Up, Rounding::Down, Rounding::HalfUp, Rounding::ZeroFiveUp}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context local({}, policy);
        for (const auto input : {2.5, -2.5}) {
            const auto result = value(apply(Function::Round, value(import_binary64(input, local)), local));
            CHECK(result.precision() == 15 && number_equal(result, input < 0 ? "-3" : "3", local));
        }
    }
    const auto above = value(import_binary64(std::nextafter(1.0, 2.0), context));
    const auto below = value(import_binary64(std::nextafter(1.0, 0.0), context));
    const auto low = value(approximate(expr("-10", context), 100, context));
    const auto high = value(approximate(expr("10", context), 100, context));
    const auto middle_high = expr("1.0000000000000001", context);
    const auto middle_low = expr("0.9999999999999999", context);
    for (const auto &arguments : {std::vector<Expression>{above, middle_high, low}, {low, middle_high, above}}) {
        const auto maximum = value(apply(Function::Max, arguments, context));
        CHECK(maximum.precision() == 100 && value(numeric_equal(maximum, above, context)));
    }
    for (const auto &arguments : {std::vector<Expression>{below, middle_low, high}, {high, middle_low, below}}) {
        const auto minimum = value(apply(Function::Min, arguments, context));
        CHECK(minimum.precision() == 100 && value(numeric_equal(minimum, below, context)));
    }
    CHECK(rounded_equal(value(apply(Function::Beta,
        {value(approximate(expr("2", context), 3, context)), value(approximate(expr("3", context), 100, context))}, context)),
        "1/12", 100, context));
    CHECK(rounded_equal(value(apply(Function::Log,
        {value(approximate(expr("8", context), 3, context)), value(approximate(expr("2", context), 100, context))}, context)),
        "3", 100, context));
    CHECK(rounded_equal(value(apply(Function::Atan2,
        {value(approximate(expr("1", context), 3, context)), value(approximate(expr("1", context), 100, context))}, context)),
        "0.785398163397448309615660845819875721049292349843776455243736148076954101571552249657008706335529266995537021628320576661773461", 100, context));
    const auto low_precision = value(apply(Function::Erf, value(approximate(expr("1", context), 3, context)), context));
    CHECK(rounded_equal(low_precision, "0.843", 3, context));
    CHECK(rounded_equal(value(add(low_precision, value(approximate(expr("1", context), 100, context)), context)),
        "1.843", 100, context));
    return true;
}

bool unsupported_calls() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    for (const auto function : {Function::Beta, Function::Atan2, Function::Log, Function::Max, Function::Min}) {
        const bool variadic = function == Function::Max || function == Function::Min;
        const auto arguments = variadic ? std::vector<Expression>{x, y, z} : std::vector<Expression>{x, y};
        const auto call = value(apply(function, arguments, context));
        for (const auto precision : {15, 100}) {
            const auto held = value(approximate(call, precision, context));
            CHECK(held.kind() == ExpressionKind::Approximate && held.precision() == precision);
            const auto restored = value(held.child(0));
            CHECK(restored.function() == function && restored.child_count() == arguments.size());
            for (std::size_t i = 0; i < arguments.size(); ++i)
                CHECK(same_structure(value(restored.child(i)), arguments[i]));
            CHECK(same_structure(value(decode(value(encode(held, context)), context)), held));
            const auto rounded = value(round_result(call, precision, context));
            CHECK(rounded.kind() == ExpressionKind::RoundResult && same_structure(value(rounded.child(0)), call));
        }
    }
    for (const auto *source : {"ei(2)", "si(complex(1,1))", "ci(2)", "li(2)",
                               "erf(complex(1,1))", "beta(complex(1,1),2)"}) {
        const auto call = expr(source, context);
        const auto held = value(approximate(call, 100, context));
        CHECK(held.kind() == ExpressionKind::Approximate);
        const auto body = value(held.child(0));
        CHECK(body.function() == call.function() && body.child_count() == call.child_count());
        for (std::size_t i = 0; i < call.child_count(); ++i)
            CHECK(value(numeric_equal(value(body.child(i)), value(call.child(i)), context)));
        CHECK(same_structure(value(decode(value(encode(held, context)), context)), held));
    }
    return true;
}

bool atan2_and_lambert() {
    Context context;
    for (const auto precision : {15, 100}) {
        const auto half_pi = value(round_result(expr("acos(-1)/2", context), precision, context));
        const auto quarter_pi = value(round_result(expr("acos(-1)/4", context), precision, context));
        CHECK(value(numeric_equal(value(approximate(expr("atan2(infinity(1),1)", context), precision, context)), half_pi, context)));
        CHECK(value(numeric_equal(value(approximate(expr("atan2(infinity(1),infinity(1))", context), precision, context)), quarter_pi, context)));
        CHECK(value(numeric_equal(value(approximate(expr("atan2(infinity(-1),infinity(-1))", context), precision, context)),
            value(round_result(expr("-3*acos(-1)/4", context), precision, context)), context)));
    }
    for (const auto zero : {0.0, -0.0}) {
        const auto ordinate = value(import_binary64(zero, context));
        const auto result = value(apply(Function::Atan2, {ordinate, expr("-1", context)}, context));
        CHECK(rounded_equal(result, std::signbit(zero) ? "-3.14159265358979" : "3.14159265358979", 15, context));
        const auto origin = apply(Function::Atan2, {ordinate, expr("0", context)}, context);
        CHECK(!origin && origin.error().code == ErrorCode::Domain);
    }
    // This is the actual binary64 -INV_E payload, strictly below the real branch point.
    const auto below = value(import_binary64(-0x1.78b56362cef38p-2, context));
    const auto inside = value(import_binary64(std::nextafter(-0x1.78b56362cef38p-2, 0.0), context));
    for (const auto function : {Function::LambertW, Function::LambertWMinusOne}) {
        CHECK(number_equal(value(apply(function, expr("-exp(-1)", context), context)), "-1", context));
        const auto held = value(apply(function, below, context));
        CHECK(held.kind() == ExpressionKind::Approximate && held.precision() == 15);
        const auto call = value(held.child(0));
        CHECK(call.function() == function && call.child_count() == 1);
        CHECK(same_structure(value(call.child(0)), below));
        CHECK(same_structure(value(decode(value(encode(held, context)), context)), held));
        const auto regular = value(apply(function, inside, context));
        CHECK(regular.kind() == ExpressionKind::Number && regular.precision() == 15);
        CHECK(value(numeric_compare(regular, expr("-1", context), context)) ==
            (function == Function::LambertW ? 1 : -1));
    }
    return true;
}

bool failures() {
    Context context;
    for (const auto *source : {"gamma(0)", "gamma(-2)", "log_gamma(-1)", "digamma(0)", "ei(0)", "ci(0)",
                               "gamma(-5)/gamma(-2)", "gamma(2)/gamma(0)",
                               "li(1)", "beta(0,2)", "beta(2,0)", "log(2,1)", "log(2,0)",
                               "atan2(0,0)", "max(1,complex(0,1))", "min(complex(0,1),1)"}) {
        const auto invalid = parse(source, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    for (const auto *source : {"gamma(14)", "gamma(-11/2)", "gamma(2/3)/gamma(17/3)"}) {
        Budget budget;
        budget.max_expansion_terms = 4;
        Context limited(budget);
        const auto result = parse(source, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    const auto input = expr("erf(1)", context);
    Budget budget;
    budget.max_steps = 0;
    Context exhausted(budget);
    const auto failed = approximate(input, 100, exhausted);
    CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = approximate(input, 100, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto unknown = expr("beta(x,y)", context);
    Budget small;
    small.max_output_nodes = 1;
    Context limited(small);
    const auto too_large = approximate(unknown, 100, limited);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    return true;
}
} // namespace

int main() {
    return registry() && endpoints() && references() && zeta_rounding() && stored_values() && unsupported_calls() &&
        atan2_and_lambert() && failures() ? 0 : 1;
}
