#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>
#include <lmcas/calculus.hpp>

#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

template<class T>
T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}

Expression evaluate(Function function, Expression input, std::int64_t precision, Context &context) {
    return value(approximate(value(apply(function, std::move(input), context)), precision, context));
}

bool equals(const Expression &actual, const char *expected, Context &context) {
    Context reference;
    return value(numeric_compare(actual, value(exact(expected, reference)), context)) == 0;
}

// Reference intervals were computed with integer/rational arithmetic, not the
// production Decimal implementation. Sin/cos use 180 Taylor terms and the next
// term bound; exp uses 300 terms and its geometric tail bound. ln(x) uses 1500
// terms of 2*atanh((x-1)/(x+1)), with a geometric tail bound. Log10 is the
// quotient of those ln intervals. sqrt(2) is bracketed by consecutive integers
// around sqrt(2*10^500), divided by 10^250. Both endpoints round to each fixture.
struct Reference {
    Function function;
    const char *input;
    const char *expected[3];
};

const Reference references[] = {
    {Function::Sin, "1", {
        "0.841470984807897",
        "0.8414709848078965066525023216302989996225630607983710656727517099919104043912396689486397435430526959",
        "0.84147098480789650665250232163029899962256306079837106567275170999191040439123966894863974354305269585434903790792067429325911892099189888119341032772921240948079195582676660699990776401197840878273257"}},
    {Function::Cos, "1", {
        "0.540302305868140",
        "0.5403023058681397174009366074429766037323104206179222276700972553811003947744717645179518560871830893",
        "0.54030230586813971740093660744297660373231042061792222767009725538110039477447176451795185608718308934357173116003008909786063376002166345640651226541731858471797116447447949423311792455139325433594352"}},
    {Function::Exp, "1", {
        "2.71828182845905",
        "2.718281828459045235360287471352662497757247093699959574966967627724076630353547594571382178525166427",
        "2.7182818284590452353602874713526624977572470936999595749669676277240766303535475945713821785251664274274663919320030599218174135966290435729003342952605956307381323286279434907632338298807531952510190"}},
    {Function::Ln, "2", {
        "0.693147180559945",
        "0.6931471805599453094172321214581765680755001343602552541206800094933936219696947156058633269964186875",
        "0.69314718055994530941723212145817656807550013436025525412068000949339362196969471560586332699641868754200148102057068573368552023575813055703267075163507596193072757082837143519030703862389167347112335"}},
    {Function::Log10, "2", {
        "0.301029995663981",
        "0.3010299956639811952137388947244930267681898814621085413104274611271081892744245094869272521181861720",
        "0.30102999566398119521373889472449302676818988146210854131042746112710818927442450948692725211818617204068447719143099537909476788113352350599969233370469557506450296425419340266181973431160294350118390"}},
    {Function::Sqrt, "2", {
        "1.41421356237310",
        "1.414213562373095048801688724209698078569671875376948073176679737990732478462107038850387534327641573",
        "1.4142135623730950488016887242096980785696718753769480731766797379907324784621070388503875343276415727350138462309122970249248360558507372126441214970999358314132226659275055927557999505011527820605715"}},
    {Function::Abs, "-1.25", {"1.25", "1.25", "1.25"}}
};

bool arbitrary_precision() {
    const std::int64_t precisions[] = {15, 100, 200};
    for (const auto &reference : references) {
        for (std::size_t i = 0; i != 3; ++i) {
            Context context;
            const auto input = value(exact(reference.input, context));
            const auto call = value(apply(reference.function, input, context));
            const auto result = value(approximate(call, precisions[i], context));
            CHECK(equals(result, reference.expected[i], context));
            CHECK(result.precision() == precisions[i]);
        }
    }
    return true;
}

bool exact_ratios() {
    const char *expected[] = {
        "0.327194696796152",
        "0.3271946967961522441733440852676206060643014068937597915900562770705763744817615233969107939075693610",
        "0.32719469679615224417334408526762060606430140689375979159005627707057637448176152339691079390756936098215402681191502391241235739789204202191853779394473171327883893564985120372503876317847303750115774"
    };
    const std::int64_t precisions[] = {15, 100, 200};
    for (std::size_t i = 0; i != 3; ++i) {
        Context context;
        const auto third = value(rational(value(integer(1, context)), value(integer(3, context)), context));
        CHECK(equals(evaluate(Function::Sin, third, precisions[i], context), expected[i], context));
    }
    Context context;
    const auto denominator = value(exact("10000000000000000000000000000000000000000", context));
    const auto numerator = value(add(denominator, value(integer(1, context)), context));
    const auto near_one = value(rational(numerator, denominator, context));
    // ln(1+t) lies in [t-t^2/2,t] for t=10^-40. Rounding the input first
    // would instead turn this into ln(1)=0.
    CHECK(equals(evaluate(Function::Ln, near_one, 15, context), "1e-40", context));
    const auto nine = value(integer(9, context));
    const auto root = evaluate(Function::Sqrt,
        value(rational(value(integer(1, context)), nine, context)), 15, context);
    CHECK(equals(root, "0.333333333333333", context));
    return true;
}

bool principal_constants() {
    // Machin's identity, with 380 alternating terms in each atan, supplies pi
    // bounds. Dividing by the independent ln(10) bounds supplies Log10's phase.
    const char *pi[] = {
        "3.14159265358979",
        "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068",
        "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679821480865132823066470938446095505822317253594081284811174502841027019385211055596446229489549303820"
    };
    const char *phase[] = {
        "1.36437635384184",
        "1.364376353841841347485783625431355770210127483723925399900854731995922817360262165266934942060476727",
        "1.3643763538418413474857836254313557702101274837239253999008547319959228173602621652669349420604767273416064538354523379840386281001338652748649650989242821720633231970668034895618739435460615202601407"
    };
    const std::int64_t precisions[] = {15, 100, 200};
    for (std::size_t i = 0; i != 3; ++i) {
        Context context;
        const auto minus_one = value(integer(-1, context));
        const auto logarithm = evaluate(Function::Ln, minus_one, precisions[i], context);
        CHECK(logarithm.kind() == ExpressionKind::Complex);
        CHECK(equals(value(logarithm.child(0)), "0", context));
        CHECK(equals(value(logarithm.child(1)), pi[i], context));
        const auto decimal_log = evaluate(Function::Log10, minus_one, precisions[i], context);
        CHECK(decimal_log.kind() == ExpressionKind::Complex);
        CHECK(equals(value(decimal_log.child(0)), "0", context));
        CHECK(equals(value(decimal_log.child(1)), phase[i], context));
    }
    Context context;
    const auto root = evaluate(Function::Sqrt, value(integer(-4, context)), 15, context);
    CHECK(root.kind() == ExpressionKind::Complex);
    CHECK(equals(value(root.child(0)), "0", context));
    CHECK(equals(value(root.child(1)), "2", context));
    return true;
}

bool reduction() {
    struct Case { Function function; const char *input; const char *expected; };
    // Directed fixed-point integer intervals at scale 10^260: Machin reduction
    // (500 atan terms), then 200 Taylor terms. Endpoint rounding agrees.
    const Case cases[] = {
        {Function::Sin, "4", "-0.756802495307928"},
        {Function::Cos, "4", "-0.653643620863612"},
        {Function::Sin, "10", "-0.544021110889370"},
        {Function::Cos, "10", "-0.839071529076452"},
        {Function::Sin, "-10", "0.544021110889370"},
        {Function::Cos, "-10", "-0.839071529076452"},
        {Function::Sin, "1e100", "-0.372376123661277"},
        {Function::Cos, "1e100", "-0.928081905074655"}
    };
    for (const auto &item : cases) {
        Context context;
        CHECK(equals(evaluate(item.function, value(exact(item.input, context)), 15, context), item.expected, context));
    }
    for (const auto function : {Function::Sin, Function::Cos}) {
        Context context;
        const char *expected = function == Function::Sin ?
            "-0.3723761236612766882620866955531642957196678835674347023644153882967192240437564411887366004162030232" :
            "-0.9280819050746553434561946437769559281831820764390503933251142095425212220307967012613811770051118718";
        CHECK(equals(evaluate(function, value(exact("1e100", context)), 100, context), expected, context));
    }
    return true;
}

bool integer_periods() {
    Context source;
    const auto k = value(symbol("K", source)), l = value(symbol("L", source));
    const auto assumptions = value(Assumptions::create({
        {k, semantics::Property::Integer}, {l, semantics::Property::Integer}}, source));
    Context context({}, {}, assumptions);
    struct Case { Function function; const char *angle; const char *expected; };
    const Case cases[] = {
        {Function::Sin, "acos(-1)*(1/2+2*K)", "1"},
        {Function::Sin, "-acos(-1)*(1/2+2*K)", "-1"},
        {Function::Cos, "acos(-1)*(1/3-2*K)", "1/2"},
        {Function::Sec, "acos(-1)*(1/3+2*K)", "2"},
        {Function::Csc, "acos(-1)*(1/6-2*K)", "2"},
        {Function::Tan, "acos(-1)*(1/4+K)", "1"},
        {Function::Cot, "acos(-1)*(3/4-K)", "-1"},
        {Function::Sin, "2*K*acos(-1)", "0"},
        {Function::Cos, "2*K*acos(-1)", "1"},
        {Function::Tan, "K*acos(-1)", "0"},
        {Function::Cot, "acos(-1)*(1/2+K)", "0"},
        {Function::Cos, "acos(-1)*(2/3-2*K)", "-1/2"},
        {Function::Sec, "acos(-1)*(2/3+2*K)", "-2"},
        {Function::Csc, "acos(-1)*(7/6-2*K)", "-2"},
        {Function::Sin, "acos(-1)/2+2*acos(-1)*(K+L)", "1"},
        {Function::Sin, "acos(-1)*(1/2+2*K*(K+1))", "1"},
        {Function::Cos, "acos(-1)*(2*K-1/3)", "1/2"},
        {Function::Cos, "acos(-1)*(1/7+2*K)", "cos(acos(-1)/7)"}
    };
    for (const auto &test : cases) {
        const auto angle = value(parse(test.angle, context));
        const auto actual = value(apply(test.function, angle, context));
        const auto expected = value(parse(test.expected, context));
        const auto proof = value(semantics::equivalent(actual, expected, context));
        CHECK(proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty());
    }
    struct Pole { Function function; const char *angle; };
    const Pole poles[] = {
        {Function::Tan, "acos(-1)*(1/2+K)"},
        {Function::Sec, "acos(-1)*(1/2-2*K)"},
        {Function::Cot, "acos(-1)*(K-1)"},
        {Function::Csc, "acos(-1)*(2*K+1)"}
    };
    for (const auto &test : poles) {
        const auto result = apply(test.function, value(parse(test.angle, context)), context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    for (const auto function : {Function::Sin, Function::Cos, Function::Tan,
                                Function::Cot, Function::Sec, Function::Csc}) {
        const auto angle = value(parse("acos(-1)*(1/2+2*K)", source));
        const auto actual = value(apply(function, angle, source));
        CHECK(actual.kind() == ExpressionKind::Call && actual.function() == function);
        CHECK(same_structure(value(actual.child(0)), angle));
    }
    const auto real_assumptions = value(Assumptions::create({
        {k, semantics::Property::Real}}, source));
    Context real({}, {}, real_assumptions);
    const auto angle = value(parse("acos(-1)*(1/2+2*K)", real));
    const auto unresolved = value(apply(Function::Sin, angle, real));
    CHECK(unresolved.kind() == ExpressionKind::Call && same_structure(value(unresolved.child(0)), angle));
    const auto half_period = value(parse("acos(-1)*(1/2+K)", context));
    const auto alternating = value(apply(Function::Sin, half_period, context));
    CHECK(alternating.kind() == ExpressionKind::Call);
    const auto conditional_angle = value(parse("acos(-1)*(1/2+2*(K-L)/(K-L))", context));
    const auto conditional = value(apply(Function::Sin, conditional_angle, context));
    CHECK(conditional.kind() == ExpressionKind::Call);
    CHECK(same_structure(value(conditional.child(0)), conditional_angle));
    return true;
}

bool rounding_modes() {
    struct Case { Rounding rounding; const char *exp; const char *negative_sin; const char *tie; };
    const Case cases[] = {
        {Rounding::Up, "2.8", "-0.85", "1.3"},
        {Rounding::Down, "2.7", "-0.84", "1.2"},
        {Rounding::Ceiling, "2.8", "-0.84", "1.3"},
        {Rounding::Floor, "2.7", "-0.85", "1.2"},
        {Rounding::HalfUp, "2.7", "-0.84", "1.3"},
        {Rounding::HalfDown, "2.7", "-0.84", "1.2"},
        {Rounding::HalfEven, "2.7", "-0.84", "1.2"},
        {Rounding::ZeroFiveUp, "2.7", "-0.84", "1.2"},
        {Rounding::Truncate, "2.7", "-0.84", "1.2"}
    };
    for (const auto &item : cases) {
        NumericalPolicy policy;
        policy.rounding = item.rounding;
        Context context({}, policy);
        CHECK(equals(evaluate(Function::Exp, value(integer(1, context)), 2, context), item.exp, context));
        CHECK(equals(evaluate(Function::Sin, value(integer(-1, context)), 2, context), item.negative_sin, context));
        const auto square = value(rational(value(integer(25, context)), value(integer(16, context)), context));
        CHECK(equals(evaluate(Function::Sqrt, square, 2, context), item.tie, context));
        CHECK(equals(evaluate(Function::Abs, value(exact("-1.25", context)), 2, context), item.tie, context));
        const bool upward = item.rounding == Rounding::Up || item.rounding == Rounding::Ceiling;
        CHECK(equals(evaluate(Function::Ln, value(integer(2, context)), 2, context),
            upward ? "0.70" : "0.69", context));
        CHECK(equals(evaluate(Function::Log10, value(integer(2, context)), 2, context),
            upward || item.rounding == Rounding::ZeroFiveUp ? "0.31" : "0.30", context));
        CHECK(equals(evaluate(Function::Cos, value(integer(1, context)), 2, context),
            upward ? "0.55" : "0.54", context));
        const auto negative_log = evaluate(Function::Ln, value(integer(-1, context)), 2, context);
        CHECK(equals(value(negative_log.child(1)), upward ? "3.2" : "3.1", context));
    }
    return true;
}

bool identities_and_status() {
    for (const auto function : {Function::Sin, Function::Sqrt, Function::Abs}) {
        Context context;
        const auto negative_zero = value(import_binary64(-0.0, context));
        const auto result = evaluate(function, negative_zero, 200, context);
        CHECK(result.number_properties().has_value());
        CHECK(result.number_properties()->zero);
        CHECK(result.number_properties()->signbit == (function != Function::Abs));
        CHECK(context.numeric_status() == 0);
    }
    for (const auto function : {Function::Cos, Function::Exp}) {
        Context context;
        CHECK(equals(evaluate(function, value(integer(0, context)), 200, context), "1", context));
        CHECK(context.numeric_status() == 0);
    }
    for (const auto function : {Function::Ln, Function::Log10}) {
        Context context;
        CHECK(equals(evaluate(function, value(integer(1, context)), 200, context), "0", context));
        CHECK(context.numeric_status() == 0);
    }
    Context context;
    CHECK(equals(evaluate(Function::Log10, value(integer(1000, context)), 200, context), "3", context));
    CHECK(context.numeric_status() == 0);
    CHECK(equals(evaluate(Function::Sqrt, value(integer(4, context)), 200, context), "2", context));
    CHECK(context.numeric_status() == 0);
    CHECK(equals(evaluate(Function::Sin, value(integer(1, context)), 15, context), "0.841470984807897", context));
    CHECK(context.numeric_status() != 0);
    return true;
}

bool failures() {
    for (const auto function : {Function::Ln, Function::Log10}) {
        Context context;
        const auto zero = value(integer(0, context));
        const auto call = apply(function, zero, context);
        if (!call) CHECK(call.error().code == ErrorCode::Domain);
        else {
            const auto result = approximate(call.value(), 15, context);
            CHECK(!result && result.error().code == ErrorCode::Domain);
        }
    }
    Context source;
    const auto input = value(apply(Function::Sin, value(integer(1, source)), source));
    Context cancelled;
    cancelled.cancel();
    const auto interrupted = approximate(input, 200, cancelled);
    CHECK(!interrupted && interrupted.error().code == ErrorCode::Cancelled);
    CHECK(cancelled.numeric_status() == 0);
    Budget budget;
    budget.max_steps = 1;
    Context limited(budget);
    const auto exhausted = approximate(input, 200, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    CHECK(limited.numeric_status() == 0);
    budget = Budget{};
    budget.max_integer_bits = 64;
    Context small(budget);
    const auto too_precise = approximate(input, 200, small);
    CHECK(!too_precise && too_precise.error().code == ErrorCode::ResourceLimit);
    const auto frame = [](std::string_view field) {
        return std::to_string(field.size()) + ":" + std::string(field);
    };
    const auto number = std::string("N1A") + frame("15") + frame("1E+999999999999999999");
    const auto node = frame("N") + frame(number);
    const auto huge = value(decode("LMCAS-GRAPH/1;" + frame("1") + frame(node) + frame("0"), source));
    Context reduction_budget;
    const auto reduction_failure = apply(Function::Sin, huge, reduction_budget);
    CHECK(!reduction_failure && reduction_failure.error().code == ErrorCode::ResourceLimit);
    NumericalPolicy policy;
    policy.emax = 2;
    Context ranged({}, policy);
    const auto large_exp = value(apply(Function::Exp, value(integer(100, source)), source));
    const auto overflow = approximate(large_exp, 15, ranged);
    CHECK(!overflow && overflow.error().code == ErrorCode::NumericalRange);
    return true;
}

bool power_components(const Expression &actual, const char *real, const char *imaginary,
                      std::int64_t precision, Context &context) {
    Context real_reference, imaginary_reference, reference;
    const auto expected = value(complex(value(exact(real, real_reference)),
        value(exact(imaginary, imaginary_reference)), reference));
    CHECK(value(numeric_equal(actual, expected, context)));
    CHECK(actual.precision() == precision);
    if (actual.kind() == ExpressionKind::Complex) {
        CHECK(value(actual.child(0)).precision() == precision);
        CHECK(value(actual.child(1)).precision() == precision);
    }
    return true;
}

bool power_case(const char *exponent_text, const char *real, const char *imaginary,
                std::int64_t precision) {
    Context context;
    const auto base = value(integer(-2, context));
    const auto exponent = value(exact(exponent_text, context));
    const auto inferred = value(power(base, value(approximate(exponent, precision, context)), context));
    CHECK(power_components(inferred, real, imaginary, precision, context));
    Context explicit_context;
    const auto requested = value(approximate(value(power(base, exponent, explicit_context)),
        precision, explicit_context));
    CHECK(power_components(requested, real, imaginary, precision, explicit_context));
    CHECK(value(numeric_equal(inferred, requested, explicit_context)));
    return true;
}

bool near_integer_powers() {
    // For b=1+d, (-2)^b=-2*exp(d*ln(2))*(cos(pi*d)+i*sin(pi*d)).
    // Independent rational bounds: Machin pi uses 300/100 alternating terms;
    // ln(2)=2*atanh(1/3) uses 400 terms and its geometric tail. Small exp uses
    // 40 terms with a geometric tail; sin/cos use 40 terms and next-term bounds.
    // Both endpoints round to each listed nearest-even result.
    CHECK(power_case("0.999999999999999", "-2.00000000000000", "6.28318530717958e-15", 15));
    CHECK(power_case("1.00000000000000", "-2", "0", 15));
    CHECK(power_case("1.00000000000001", "-2.00000000000001", "-6.28318530717963e-14", 15));
    CHECK(power_case("1.00000000000002", "-2.00000000000003", "-1.25663706143593e-13", 15));
    CHECK(power_case("1.00000000000001",
        "-2.000000000000013862943611197967273205925306714034376135232010846759211154970046194739101857065704738",
        "-6.283185307179630028647092837719011992054352357723086667929272319114319897204184718232398884400980418e-14", 100));
    CHECK(power_case("1.00000000000001",
        "-2.0000000000000138629436111979672732059253067140343761352320108467592111549700461947391018570657047380721943385408279918469872734210360926816360993952995667904423661674583426935296435585125252391009224",
        "-6.2831853071796300286470928377190119920543523577230866679292723191143198972041847182323988844009804181940501754055002882578332544222230567005908751042817229666582529282602980565735901695521616133700586e-14", 200));

    const char *ffi_real[] = {
        "-2.00000000000000",
        "-2.000000000000000307819183724664332318722048051185521726284449313922951921740077289327113071460686900",
        "-2.0000000000000003078191837246643323187220480511855217262844493139229519217400772893271130714606869001938426609147410753536279467348845016418924716876273749676611788303807016949026914830520865077203472"
    };
    const char *ffi_imaginary[] = {
        "-1.39514739920345e-15",
        "-1.395147399203452974518263161035034215192621293336307842738428363454980953549146950392610841722033659e-15",
        "-1.3951473992034529745182631610350342151926212933363078427384283634549809535491469503926108417220336588143163030244722856640521322817812928235055509051191863014657137028959771910729751405396634851469099e-15"
    };
    const std::int64_t precisions[] = {15, 100, 200};
    for (std::size_t i = 0; i != 3; ++i) {
        Context context;
        const auto base = value(integer(-2, context));
        const auto imported = value(import_binary64(0x1.0000000000001p0, context));
        CHECK(imported.precision() == 15 && !imported.number_properties()->integer);
        const auto exponent = i == 0 ? imported : value(approximate(imported, precisions[i], context));
        const auto result = value(power(base, exponent, context));
        CHECK(power_components(result, ffi_real[i], ffi_imaginary[i], precisions[i], context));
        const auto rounded = value(approximate(imported, 15, context));
        CHECK(rounded.number_properties()->integer);
        const auto integer_result = value(power(base, rounded, context));
        CHECK(integer_result.kind() == ExpressionKind::Number);
        CHECK(power_components(integer_result, "-2", "0", 15, context));
    }
    return true;
}

bool inverse_circular() {
    Context context;
    const auto third = value(parse("rational(1,3)", context));
    const Function functions[] = {Function::Asin, Function::Acos, Function::Atan};
    const char *const expected[] = {"0.339836909454122", "1.23095941734077", "0.321750554396642"};
    const char *const stored_expected[] = {"0.339836909454122", "1.23095941734078", "0.321750554396642"};
    for (std::size_t i = 0; i != 3; ++i) {
        const auto call = value(apply(functions[i], third, context));
        CHECK(call.kind() == ExpressionKind::Call && call.precision() == 0);
        CHECK(equals(value(round_result(call, 15, context)), expected[i], context));
        const auto stored = value(apply(functions[i], value(approximate(third, 15, context)), context));
        CHECK(stored.precision() == 15 && equals(stored, stored_expected[i], context));
        CHECK(same_structure(value(decode(value(encode(call, context)), context)), call));
    }
    for (const auto &sample : {
        std::pair<const char *, const char *>{"atan(sqrt(12)/2)", "acos(-1)/3"},
        {"atan(-sqrt(12)/2)", "-acos(-1)/3"},
        {"atan(2/sqrt(12))", "acos(-1)/6"},
        {"atan(-2/sqrt(12))", "-acos(-1)/6"},
        {"asin(sqrt(2)/2)", "acos(-1)/4"},
        {"asin(-sqrt(2)/2)", "-acos(-1)/4"},
        {"acos(sqrt(2)/2)", "acos(-1)/4"},
        {"acos(-sqrt(2)/2)", "3*acos(-1)/4"},
        {"asin(sqrt(3)/2)", "acos(-1)/3"},
        {"asin(-sqrt(3)/2)", "-acos(-1)/3"},
        {"acos(sqrt(3)/2)", "acos(-1)/6"},
        {"acos(-sqrt(3)/2)", "5*acos(-1)/6"}}) {
        Budget budget;
        budget.max_steps = 20000;
        Context exact_angles(budget);
        const auto actual = value(parse(sample.first, exact_angles));
        const auto expected_angle = value(parse(sample.second, exact_angles));
        const auto proof = value(semantics::equivalent(actual, expected_angle, exact_angles));
        CHECK(proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty());
    }
    const auto stored_root = value(approximate(value(parse("sqrt(3)", context)), 15, context));
    const auto stored_angle = value(apply(Function::Atan, stored_root, context));
    CHECK(stored_angle.precision() == 15 && equals(stored_angle, "1.04719755119660", context));
    for (const auto sign : {-1, 1}) {
        const auto input = value(integer(sign * 2, context));
        const auto sine = evaluate(Function::Asin, input, 15, context);
        CHECK(power_components(sine, sign < 0 ? "-1.57079632679490" : "1.57079632679490",
            "1.31695789692482", 15, context));
        const auto cosine = evaluate(Function::Acos, input, 15, context);
        CHECK(power_components(cosine, sign < 0 ? "3.14159265358979" : "0", "-1.31695789692482", 15, context));
        const auto endpoint = value(infinity(sign < 0 ? InfinitySign::Negative : InfinitySign::Positive, context));
        const auto angle = value(apply(Function::Atan, endpoint, context));
        CHECK(angle.precision() == 0);
        const auto exact_angle = value(parse(sign < 0 ? "-acos(-1)/2" : "acos(-1)/2", context));
        const auto identity = value(semantics::equivalent(angle, exact_angle, context));
        CHECK(identity.verdict() == semantics::Verdict::Proven && identity.conditions().empty());
        CHECK(value(semantics::query(angle, semantics::Property::Real, context)).verdict() == semantics::Verdict::Proven);
        CHECK(equals(value(round_result(angle, 15, context)),
            sign < 0 ? "-1.57079632679490" : "1.57079632679490", context));
        const auto twice = value(multiply(value(integer(2, context)), angle, context));
        CHECK(equals(value(round_result(twice, 15, context)),
            sign < 0 ? "-3.14159265358979" : "3.14159265358979", context));
    }
    const auto sum = value(parse("acos(rational(1,3))+asin(rational(1,3))", context));
    CHECK(equals(value(round_result(sum, 15, context)), "1.57079632679490", context));
    const auto x = value(symbol("x", context)), zero = value(integer(0, context));
    for (const auto function : functions) {
        const auto call = value(derivative(value(apply(function, x, context)),
            {x, zero, BindingDomain::Real}, context));
        const auto result = value(calculus::differentiate(call, context));
        CHECK(result.kind() == semantics::ResultKind::Value);
        CHECK(equals(result.expression(), function == Function::Acos ? "-1" : "1", context));
    }
    const auto outside = value(derivative(value(apply(Function::Asin, x, context)),
        {x, value(integer(2, context)), BindingDomain::Real}, context));
    const auto derivative = value(calculus::differentiate(outside, context));
    CHECK(derivative.kind() == semantics::ResultKind::Value);
    const auto rounded = value(round_result(derivative.expression(), 15, context));
    CHECK(power_components(rounded, "0", "0.577350269189626", 15, context));
    return true;
}

bool complex_function_values() {
    struct Case { Function function; const char *real; const char *imaginary; };
    // Independent mpmath evaluations at 300 and 500 decimal places agree
    // after Python Decimal's half-even rounding to these target values.
    const Case cases[] = {
        {Function::Sin, "0.353721146918380", "0.388143263482305"},
        {Function::Cos, "1.02156684723770", "-0.134395982699367"},
        {Function::Exp, "1.28544416749257", "0.543477077082381"},
        {Function::Ln, "-0.652613269015554", "0.876058050598193"},
        {Function::Log10, "-0.283426341550298", "0.380467177201715"},
        {Function::Sqrt, "0.653458738200219", "0.306063701207589"},
        {Function::Abs, "0.520683311727110", "0"},
        {Function::Asin, "0.312344253636142", "0.408851537943170"},
        {Function::Acos, "1.25845207315876", "-0.408851537943170"},
        {Function::Atan, "0.370420842630619", "0.370186635003395"}
    };
    for (const auto &test : cases) {
        Context context;
        const auto input = value(parse("complex(rational(1,3),rational(2,5))", context));
        const auto held = value(apply(test.function, input, context));
        CHECK(held.kind() == ExpressionKind::Call && held.precision() == 0);
        CHECK(power_components(value(approximate(held, 15, context)), test.real, test.imaginary, 15, context));
        CHECK(power_components(value(round_result(held, 15, context)), test.real, test.imaginary, 15, context));
    }
    Context context;
    const auto mixed = value(parse("complex(approximate(rational(1,3),15),approximate(rational(2,5),100))", context));
    const auto inferred = value(apply(Function::Asin, mixed, context));
    CHECK(power_components(inferred,
        "0.3123442536361411835483719762311735417439207303167150380163890758369053951757250519628769522678865795",
        "0.4088515379431701068260740348918194537055327343818414506352646270215894511473501360003101607817276025",
        100, context));
    const auto symbolic = value(parse("asin(complex(x,1))", context));
    const auto unresolved = value(round_result(symbolic, 100, context));
    CHECK(unresolved.kind() == ExpressionKind::RoundResult);
    CHECK(same_structure(value(unresolved.child(0)), symbolic));
    return true;
}

bool complex_function_boundaries() {
    for (const auto function : {Function::Abs, Function::Sqrt}) {
        Context context;
        const auto input = value(parse(function == Function::Abs ?
            "complex(rational(5,13),rational(12,13))" : "complex(3,4)", context));
        const auto result = evaluate(function, input, 200, context);
        CHECK(power_components(result, function == Function::Abs ? "1" : "2",
            function == Function::Abs ? "0" : "1", 200, context));
        CHECK(context.numeric_status() == 0);
    }
    for (const bool negative_side : {false, true}) {
        Context context;
        const auto zero = value(import_binary64(negative_side ? -0.0 : 0.0, context));
        const auto input = value(complex(value(integer(-1, context)), zero, context));
        CHECK(power_components(value(apply(Function::Sqrt, input, context)), "0",
            negative_side ? "-1" : "1", 15, context));
        CHECK(power_components(value(apply(Function::Ln, input, context)), "0",
            negative_side ? "-3.14159265358979" : "3.14159265358979", 15, context));
        const auto origin = value(complex(value(integer(0, context)), zero, context));
        const auto cosine = value(apply(Function::Acos, origin, context));
        CHECK(value(cosine.child(1)).number_properties()->zero);
        CHECK(value(cosine.child(1)).number_properties()->signbit == !negative_side);
        const auto cut = value(complex(value(integer(2, context)), zero, context));
        CHECK(power_components(value(apply(Function::Asin, cut, context)), "1.57079632679490",
            negative_side ? "-1.31695789692482" : "1.31695789692482", 15, context));
        const auto imaginary_cut = value(complex(zero, value(integer(2, context)), context));
        CHECK(power_components(value(apply(Function::Atan, imaginary_cut, context)),
            negative_side ? "-1.57079632679490" : "1.57079632679490", "0.549306144334055", 15, context));
    }
    for (const auto rounding : {Rounding::Ceiling, Rounding::Floor}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context context({}, policy);
        const auto input = value(parse("-asin(complex(rational(1,3),rational(2,5)))", context));
        const auto result = value(round_result(input, 15, context));
        CHECK(power_components(result, rounding == Rounding::Ceiling ? "-0.312344253636141" : "-0.312344253636142",
            rounding == Rounding::Ceiling ? "-0.408851537943170" : "-0.408851537943171", 15, context));
    }
    for (const auto sign : {-1, 1}) {
        Context context;
        const auto pole = value(complex(value(integer(0, context)), value(integer(sign, context)), context));
        const auto invalid = apply(Function::Atan, pole, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    return true;
}

} // namespace

int main() {
    return arbitrary_precision() && exact_ratios() && principal_constants() && reduction() && integer_periods() &&
        rounding_modes() && identities_and_status() && failures() && near_integer_powers() && inverse_circular() &&
        complex_function_values() && complex_function_boundaries() ? 0 : 1;
}
