#include <lmcas/functions.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdlib>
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
    return value(numeric_equal(actual, expr(text, context), context));
}
bool components(const Expression &actual, const char *real, const char *imaginary,
                std::int64_t precision, Context &context) {
    CHECK(actual.precision() == precision);
    if (actual.kind() == ExpressionKind::Complex) {
        const auto a = value(actual.child(0)), b = value(actual.child(1));
        CHECK(a.precision() == precision && b.precision() == precision);
        CHECK(number_equal(a, real, context) && number_equal(b, imaginary, context));
    } else {
        CHECK(actual.kind() == ExpressionKind::Number && number_equal(actual, real, context));
        CHECK(number_equal(expr(imaginary, context), "0", context));
    }
    return true;
}

bool references() {
    Context context;
    const auto a = expr("rational(1,3)", context);
    const auto z = value(complex(a, expr("rational(2,5)", context), context));
    struct Reference { Function function; const char *real; const char *imaginary; const char *zr; const char *zi; };
    // mpmath at 300 and 500 decimal digits agrees after independent
    // decimal round-to-nearest, ties-to-even at the requested precision.
    const Reference cases[] = {
    {Function::Tan, "0.346253549510575", "0.0",
     "0.2912274929388127264479163452211123145320403771408941011090077612363082219712799834678136403001911390",
     "0.4182624658780353595857886993112260240271143722590445575523693514814489131248270045633650225992735619"},
    {Function::Cot, "2.88805703627728", "0.0",
     "1.121153835461903376462285801707469936086892458626726065380761296635502212550338116583450567291302242",
     "-1.610207069108811822635086472748154889850186214289182716529790980687879438981882365251380653749300974"},
    {Function::Sec, "1.05824927146144", "0.0",
     "0.9622344115561214292277433567677682672372982778188020795157677032344288435825519575141352294757159690",
     "0.1265902859689626822770798653992108080414176970580144456109708818815484772056296273883772492941896361"},
    {Function::Csc, "3.05628425457952", "0.0",
     "1.282649374477302927094273419891096167530352513829275002545500737874194144441363273133922544895540418",
     "-1.407469466981102812965292240651890474639492485798811801885514221153473223786495082905103329384591260"},
    {Function::Sinh, "0.339540557256150", "0.0",
     "0.3127375631706431623549872650730016381768111678680424053078803135319108522891390692815953066634658941",
     "0.4112537561291352362707148177844698754406237656061967567356648214517242549949497502526102204429830800"},
    {Function::Cosh, "1.05607186782994", "0.0",
     "0.9727066043219274518572513525210430346146036673094937643354633422552873397461768404955986074053286996",
     "0.1322233209532454164096464957894459450385543091438486863224265133974516426950023000835489645480602148"},
    {Function::Tanh, "0.321512737531634", "0.0",
     "0.3721086760143117163522171315966663123451679367838024400328738625265473306380934004798421313911613013",
     "0.3722112193156063679977522557698508114575710072752271300637269550328724755195172411272836956471937089"},
    {Function::Asinh, "0.327450150237258", "0.0",
     "0.3524481128861941511751703591300564811416268126446450575186477355385692663803512557903531566905310163",
     "0.3858859649053029262460436504956382051260813393212870481902228718201095473920297231851239223252610403"},
    {Function::Acosh, "0.0", "1.23095941734077",
     "0.4088515379431701466089123997049278836085140532736976880045893370410760261450933404635340424478404095",
     "1.258452073158755117746660930262169955721082038198091681298972065082416228568841029615723064137454526"},
    {Function::Atanh, "0.346573590279973", "0.0",
     "0.2912468394032455776776374282194746368491614341393077779142389518263042716061342463065120192318827844",
     "0.4159381473742256237195914930207455518191579252373289036942831582484489984472095755769940986877948998"},
    {Function::Expm1, "0.395612425086090", "0.0",
     "0.2854441674925706142122386175940446727914148351775361696433436557871981920353159097771939140687945938",
     "0.5434770770823806526803613135739158204791780747500454430580913348491758976899520503361591849910432948"},
    {Function::Log1p, "0.287682072451781", "0.0",
     "0.3307709205723070936098857774140640494325826640206036570107745617221719831410094749741168300702333742",
     "0.2914567944778670919956046214328911935031675990120654192722060830872990149105089980715136487087625240"},
    };
    for (const auto &item : cases) {
        const auto real_call = value(apply(item.function, a, context));
        const auto complex_call = value(apply(item.function, z, context));
        CHECK(real_call.kind() == ExpressionKind::Call && real_call.precision() == 0);
        CHECK(complex_call.kind() == ExpressionKind::Call && complex_call.precision() == 0);
        CHECK(value(semantics::query(complex_call, semantics::Property::Defined, context)).verdict() ==
            semantics::Verdict::Proven);
        CHECK(same_structure(value(decode(value(encode(complex_call, context)), context)), complex_call));
        CHECK(components(value(round_result(real_call, 15, context)), item.real, item.imaginary, 15, context));
        CHECK(components(value(approximate(real_call, 15, context)), item.real, item.imaginary, 15, context));
        CHECK(components(value(round_result(complex_call, 100, context)), item.zr, item.zi, 100, context));
    }
    const auto imported = value(import_binary64(0.1, context));
    const auto precise = value(approximate(expr("rational(2,5)", context), 100, context));
    const auto mixed = value(apply(Function::Expm1, value(complex(imported, precise, context)), context));
    CHECK(components(mixed,
        "0.01792982434583708375862836288195716907069953585702769721343882691719648166740595972628509261373016351",
        "0.4303738268847480782588257735213227789225339858701159547682069065195054064151295065753840855272449901", 100, context));
    return true;
}

bool cuts_and_domains() {
    Context context;
    const auto positive_zero = value(import_binary64(0.0, context));
    const auto negative_zero = value(import_binary64(-0.0, context));
    for (bool negative : {false, true}) {
        const auto zero = negative ? negative_zero : positive_zero;
        const auto minus_two = value(complex(expr("-2", context), zero, context));
        const auto two = value(complex(expr("2", context), zero, context));
        CHECK(components(value(apply(Function::Acosh, minus_two, context)), "1.31695789692482",
            negative ? "-3.14159265358979" : "3.14159265358979", 15, context));
        CHECK(components(value(apply(Function::Atanh, two, context)), "0.549306144334055",
            negative ? "-1.57079632679490" : "1.57079632679490", 15, context));
        CHECK(components(value(apply(Function::Log1p, minus_two, context)), "0",
            negative ? "-3.14159265358979" : "3.14159265358979", 15, context));
        CHECK(components(value(apply(Function::Asinh, value(complex(zero, expr("2", context), context)), context)),
            negative ? "-1.31695789692482" : "1.31695789692482", "1.57079632679490", 15, context));
    }
    for (const auto function : {Function::Cot, Function::Csc}) {
        const auto invalid = apply(function, expr("0", context), context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    for (const auto *text : {"-1", "1"}) {
        const auto invalid = apply(Function::Atanh, expr(text, context), context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    const auto invalid = apply(Function::Log1p, expr("-1", context), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    const auto symbolic = value(apply(Function::Log1p, expr("x", context), context));
    const auto held = value(approximate(symbolic, 100, context));
    CHECK(held.kind() == ExpressionKind::Approximate && same_structure(value(held.child(0)), symbolic));
    return true;
}

bool exact_angles_and_infinity() {
    Context context;
    const auto half_pi = expr("atan(infinity(1))", context);
    const auto pi = value(multiply(expr("2", context), half_pi, context));
    for (const auto function : {Function::Tan, Function::Sec}) {
        const auto invalid = apply(function, half_pi, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    for (const auto function : {Function::Cot, Function::Csc}) {
        const auto invalid = apply(function, pi, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    CHECK(number_equal(expr("sin(atan(infinity(1))/3)", context), "rational(1,2)", context));
    CHECK(number_equal(expr("cos(2*atan(infinity(1))/3)", context), "rational(1,2)", context));
    CHECK(number_equal(expr("tan(atan(infinity(1))/2)", context), "1", context));
    CHECK(number_equal(expr("cot(-atan(infinity(1))/2)", context), "-1", context));
    CHECK(number_equal(expr("sin((10^100+1)*atan(infinity(1)))", context), "1", context));
    CHECK(number_equal(expr("cos((10^100+1)*atan(infinity(1)))", context), "0", context));
    CHECK(number_equal(expr("round_result(piecewise(tan(atan(infinity(1))),relation(\"eq\",1,0),3),15)", context), "3", context));
    const auto negative_zero = expr("-0.00", context);
    const auto sine_zero = value(apply(Function::Sin, negative_zero, context));
    CHECK(value(display(sine_zero, context)) == "-0.00");
    CHECK(value(approximate(sine_zero, 15, context)).number_properties()->signbit);
    CHECK(number_equal(expr("tanh(infinity(1))", context), "1", context));
    CHECK(number_equal(expr("tanh(infinity(-1))", context), "-1", context));
    CHECK(number_equal(expr("expm1(infinity(-1))", context), "-1", context));
    CHECK(same_structure(expr("sinh(infinity(-1))", context), expr("infinity(-1)", context)));
    CHECK(same_structure(expr("asinh(infinity(-1))", context), expr("infinity(-1)", context)));
    CHECK(same_structure(expr("cosh(infinity(-1))", context), expr("infinity(1)", context)));
    CHECK(same_structure(expr("acosh(infinity(1))", context), expr("infinity(1)", context)));
    return true;
}

bool domain_premises() {
    using semantics::Property;
    using semantics::Verdict;
    Context setup;
    for (const auto *premise : {"x-1", "x+(-1)", "(-1)+x"}) {
        const auto facts = value(Assumptions::create({{expr(premise, setup), Property::Positive}}, setup));
        Context regular({}, {}, facts);
        for (const auto *positive : {"x", "x+1", "1+x", "x-(-1)"})
            CHECK(value(semantics::query(expr(positive, setup), Property::Positive, regular)).verdict() == Verdict::Proven);
        for (const auto *undecided : {"x-2", "y+1"})
            CHECK(value(semantics::query(expr(undecided, setup), Property::Positive, regular)).verdict() == Verdict::Undetermined);
    }
    const auto facts = value(Assumptions::create({{expr("x+2", setup), Property::Nonnegative}}, setup));
    Context boundary({}, {}, facts);
    CHECK(value(semantics::query(expr("x+3", setup), Property::Positive, boundary)).verdict() == Verdict::Proven);
    CHECK(value(semantics::query(expr("x+1", setup), Property::Positive, boundary)).verdict() == Verdict::Undetermined);
    const auto interval = value(Assumptions::create({
        {expr("1-x", setup), Property::Nonnegative}, {expr("1+x", setup), Property::Nonnegative}}, setup));
    Context endpoints({}, {}, interval);
    for (const auto *quadratic : {"1-x^2", "1+(-1*x^2)", "1-x*x"}) {
        CHECK(value(semantics::query(expr(quadratic, setup), Property::Nonnegative, endpoints)).verdict() == Verdict::Proven);
        CHECK(value(semantics::query(expr(quadratic, setup), Property::Nonzero, endpoints)).verdict() == Verdict::Undetermined);
    }
    return true;
}
} // namespace

int main() { return references() && cuts_and_domains() && exact_angles_and_infinity() && domain_premises() ? 0 : 1; }
