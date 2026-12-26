#include <lmcas/scalar_tasks.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/text.hpp>
#include <lmmc/decimal_context.h>

#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
template<class T>
T take(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}
Expression rounded(const std::string &source, int precision, Context &context) {
    auto result = round_result(take(parse(source, context)), precision, context);
    if (!result) std::fprintf(stderr, "rounding %s at p%d after %zu steps\n", source.c_str(), precision, context.steps_used());
    return take(std::move(result));
}
bool agrees(const Expression &actual, const char *reference, int precision, Context &context) {
    const auto expected = take(approximate(take(parse(reference, context)), precision, context));
    CHECK(actual.kind() == ExpressionKind::Number && actual.precision() == precision);
    CHECK(take(numeric_equal(actual, expected, context)));
    return true;
}

bool closed_values() {
    {
        Budget budget;
        budget.max_steps = 100'000;
        Context context(budget);
        CHECK(agrees(rounded("(2*pi+5*pi)/(40*pi)", 30, context), "0.175", 30, context));
        CHECK(!(context.numeric_status() & LMMC_DECIMAL_INEXACT));
    }
    struct Fixture { const char *source; const char *reference; };
    // Independent mpmath 1.3.0 references at 180–300 digits; retained digits exceed the tested precision.
    const Fixture fixtures[] = {
        {"sin(exp(1))", "0.4107812905029086954760094920183605918883069703934153453045716588061351824376549958759786190454355935399829172599330261102561205821"},
        {"cos(ln(2))", "0.7692389013639721265783299936612707014408959949119638531698715074290813468073407890597897424260168072712953109523655652002573979396"},
        {"(exp(1)-2.718281828459045)^2", "0.000000000000000000000000000000055394464918597765069545897508330927897482002816966510024724523058049788057753369616787503289162181806221723078889659689882606781"},
        {"(exp(1)-3)^-3", "-44.72552189943183013924322303066911389734787502854516208290200350585532444517408354939811962181745483850898345748516681593749725445"},
        {"sqrt(exp(1)-2.7)", "0.1352103119552840738888612183096126376414996826988322548610191207286629365267594892564960938261068023038124948217022197207314195701"},
        {"(sqrt(2)+sqrt(3))/(sqrt(5)-2)", "13.32778974625974090183642907564625903557743110299146505591005205379140852131803140672660292740775410992492946630642770227152795877"},
        {"exp(1)^(1/3)", "1.395612425086089528628125319602586837597906515199406982617516706031739015645951846969788817295830224135211184410418862096122123293"},
        {"(exp(1)-3)*(ln(2)-1)", "0.08644601522483894629017528119820913271351755967401604876359882359862070922205286085580457386776332847401408117769528725387792529753"},
        {"tan(sqrt(2))", "6.334119167042191554056833264227735874459892802653056271958326844684402498352539214657917568980072401284912316653987090673113515216"},
        {"cot(sqrt(2))", "0.1578751478505833741231903109293671646890497002377947378870173893571848542481316179438307896004210886629720756727304269991700029957"},
        {"sec(sqrt(2))", "6.412570905829522798530948986558400309197368094037988918073550411180196708472310676484195078930738171626088449636513410319707239843"},
        {"csc(sqrt(2))", "1.012385579860185266642603329832537867129474604306901055637144753083006358528785490890991655368100130459897030136814167584702767467"},
        {"sinh(sqrt(2))", "1.935066822174356653184359747320179218970369910229452677257548968901588846528746408748131210292088777031161432036148187067773666863"},
        {"cosh(sqrt(2))", "2.17818355660857086398922206782012528343129403292165693281081574094992093930206091916837394310903919052930938811320102906774905336"},
        {"tanh(sqrt(2))", "0.8883855615856605449530003057280316490203708484854308204292306831551936949039491838345727244775176716233836464567256531431863992559"},
        {"asinh(sqrt(2))", "1.146215834780588843900393655674007715810934120007855123802508222415673927861928286742027538042509628062887715470565406402346387245"},
        {"acosh(sqrt(2))", "0.881373587019543025232609324979792309028160328261635410753295608653377184222026087833706891910256042856739816192106492188762072512"},
        {"atanh(sqrt(2)-1)", "0.440686793509771512616304662489896154514080164130817705376647804326688592111013043916853445955128021428369908096053246094381036256"},
        {"expm1(sqrt(2))", "3.113250378782927517173581815140304502401663943151109610068364709851509785830807327916505153401127967560470820149349216135522720223"},
        {"log1p(sqrt(2))", "0.881373587019543025232609324979792309028160328261635410753295608653377184222026087833706891910256042856739816192106492188762072512"},
        {"cosh(sqrt(2)-1.4142135623730950488016887242097)", "1.000000000000000000000000000000000000000000000000000000000000000001845947252918548303547882616784859363671450748536327350799323967"}
    };
    for (const auto &fixture : fixtures) {
        for (int precision : {15, 100}) {
            Context context;
            CHECK(agrees(rounded(fixture.source, precision, context), fixture.reference, precision, context));
        }
    }
    Context context;
    const auto x = take(symbol("x", context));
    const auto solved = take(solve::polynomial(take(parse("x^3-2", context)), x, solve::RootDomain::Real, context));
    CHECK(solved && std::holds_alternative<solve::FinitePolynomialSolutions>(*solved));
    const auto &roots = std::get<solve::FinitePolynomialSolutions>(*solved).roots;
    CHECK(roots.size() == 1);
    const auto source = take(display(roots[0].value, context)) + "+sqrt(2)";
    CHECK(agrees(rounded(source, 100, context),
        "2.674134612267968213568899331487926429139923340078456053258654850146032154976066522579784096763896666889324102266527962284323860096", 100, context));
    return true;
}

bool complex_values() {
    Context context;
    const auto residual = rounded("exp(I*1e-45)-1", 30, context);
    CHECK(residual.kind() == ExpressionKind::Complex);
    CHECK(agrees(take(residual.child(0)), "-5e-91", 30, context));
    CHECK(agrees(take(residual.child(1)), "1e-45", 30, context));
    const auto shifted = rounded("exp(I*1e-70)-1+1e-200", 35, context);
    CHECK(agrees(take(shifted.child(0)), "-5e-141", 35, context));
    CHECK(agrees(take(shifted.child(1)), "1e-70", 35, context));
    CHECK(agrees(rounded("exp(I*1e-45)+exp(-I*1e-45)-2", 30, context), "-1e-90", 30, context));
    CHECK(agrees(rounded("(exp(I*1e-45)-exp(-I*1e-45))/(2*I)-1e-45", 30, context),
        "-1.66666666666666666666666666666666666666667e-136", 30, context));

    // Both cosines round to the same value in either working direction.
    const auto difference = take(parse("exp(I*1e-150)-exp(I*2e-150)", context));
    for (const auto &image : {take(round_result(difference, 100, context)),
                              take(approximate(difference, 100, context))}) {
        CHECK(image.kind() == ExpressionKind::Complex);
        CHECK(agrees(take(image.child(0)), "1.5e-300", 100, context));
        CHECK(agrees(take(image.child(1)), "-1e-150", 100, context));
    }
    NumericalPolicy directed;
    directed.rounding = Rounding::Floor;
    Context floor({}, directed);
    const auto lower = take(round_result(difference, 15, floor));
    CHECK(agrees(take(lower.child(0)), "1.49999999999999e-300", 15, floor));
    CHECK(agrees(take(lower.child(1)), "-1e-150", 15, floor));
    directed.rounding = Rounding::Ceiling;
    Context ceiling({}, directed);
    const auto upper = take(round_result(difference, 15, ceiling));
    CHECK(agrees(take(upper.child(0)), "1.5e-300", 15, ceiling));
    CHECK(agrees(take(upper.child(1)), "-9.99999999999999e-151", 15, ceiling));
    const auto conjugate_sum = rounded(
        "(exp(I*1e-100)-exp(I*2e-100))+(exp(-I*1e-100)-exp(-I*2e-100))", 30, context);
    CHECK(take(numeric_equal(conjugate_sum, take(parse("3e-200", context)), context)));
    const auto phase = take(parse("exp(I*(exp(2e-100)-exp(1e-100)))", context));
    const auto image = take(approximate(phase, 30, context));
    CHECK(image.kind() == ExpressionKind::Complex);
    CHECK(agrees(take(image.child(0)), "1", 30, context));
    CHECK(agrees(take(image.child(1)), "1e-100", 30, context));
    const auto step = take(scalar::approximate_step(phase, 30, context));
    CHECK(take(numeric_equal(step, take(integer(1, context)), context)));
    const auto offset = rounded("I*(10^400+pi)-I*10^400", 30, context);
    CHECK(agrees(take(offset.child(0)), "0", 30, context));
    CHECK(agrees(take(offset.child(1)), "3.14159265358979323846264338328", 30, context));
    Context exact;
    CHECK(take(numeric_equal(rounded("exp(I)*exp(-I)-1", 30, exact), take(integer(0, exact)), exact)));
    CHECK(take(numeric_equal(rounded("sin(I)+sin(-I)", 30, exact), take(integer(0, exact)), exact)));
    CHECK(exact.numeric_status() == 0);

    NumericalPolicy policy;
    policy.emin = -10;
    Context narrow({}, policy);
    const auto failed = round_result(take(parse("exp(I*1e-45)-1", narrow)), 20, narrow);
    CHECK(!failed && failed.error().code == ErrorCode::NumericalRange);
    CHECK(narrow.numeric_status() & LMMC_DECIMAL_UNDERFLOW);
    return true;
}

bool complex_powers() {
    struct Example { const char *source, *real, *imaginary; };
    const Example examples[] = {
        {"(1+I)^(-2/3)", "0.6873648184993013131917395984430061387821196168131747",
            "-0.3968502629920498686879264098180770650978733319749633"},
        {"2^(-1/2-I/7)", "0.7036429640309344866112058236227279471390679261464708",
            "-0.06990407119589699763561024335435214768982359453410088"},
        {"(-1-2*I)^(3/10+I/2)", "3.4447571201585577403549843417255066875681534783391292",
            "-0.7269298868897578115643186303995314361764652681300138"},
        {"(-1+I)^(-2/3)", "0", "-0.7937005259840997373758528196361541301957466639499265"}
    };
    for (const auto &example : examples) {
        Context context;
        const auto source = take(parse(example.source, context));
        for (const auto &image : {take(round_result(source, 40, context)), take(approximate(source, 40, context))}) {
            CHECK(image.kind() == ExpressionKind::Complex);
            CHECK(agrees(take(image.child(0)), example.real, 40, context));
            CHECK(agrees(take(image.child(1)), example.imaginary, 40, context));
        }
    }
    Context context;
    const auto residual = rounded("2^(-1/2-I/7)-0.703642964030934486611205823622727947139067926", 20, context);
    CHECK(agrees(take(residual.child(0)), "1.46470843338076789558911911e-46", 20, context));
    CHECK(agrees(rounded("(-1)^I", 30, context), "0.043213918263772249774417737171728011275728", 30, context));
    CHECK(agrees(rounded("complex(-1,-0)^I", 30, context), "23.140692632779269005729086367948547380266", 30, context));
    CHECK(agrees(rounded("0^(1+I)", 30, context), "0", 30, context));
    const auto pole = parse("round_result(0^I,30)", context);
    CHECK(!pole && pole.error().code == ErrorCode::Domain);
    return true;
}

bool large_powers() {
    Budget budget;
    budget.max_integer_bits = 4096;
    Context context(budget);
    const std::string base = "piecewise(100000000000000/100000000000001,relation(\"lt\",1,2),exp(10000000000000000000))";
    CHECK(agrees(rounded("1-" + base + "^10001", 40, context),
        "1.000099999949984999001667666849968291652082084484041840271421e-10", 40, context));
    CHECK(agrees(rounded("(-1/(1+ln(1+1e-14)))^10001", 40, context),
        "-0.99999999989999000000500200014983318329666850667008389566148", 40, context));
    Context exact(budget);
    CHECK(agrees(rounded(base + "^10001/" + base + "^10001", 40, exact), "1", 40, exact));
    CHECK(exact.numeric_status() == 0);
    return true;
}

bool logarithms() {
    struct Example { const char *source; const char *expected; };
    const Example examples[] = {
        {"ln(8)/ln(2)", "3"}, {"ln(100)/ln(10)", "2"}, {"ln(3)/ln(9)", "0.5"},
        {"ln(1/8)/ln(4)", "-1.5"}, {"ln(8)/ln(1/4)", "-1.5"},
        {"ln(27/8)/ln(9/4)", "1.5"}, {"log(8/27,4/9)", "1.5"},
        {"log10(27)/log10(9)", "1.5"}, {"log(27,7)/log(9,7)", "1.5"},
        {"3*(ln(2)/ln(8))", "1"}, {"3*log(2,8)", "1"},
        {"3*ln(2)/ln(8)", "1"}, {"ln(27)/(2*ln(3))", "1.5"},
        {"ln(7^123)/ln(7^3)", "41"}, {"log(7^123,7^3)", "41"}
    };
    Budget budget;
    budget.max_steps = 20000;
    for (const auto &example : examples) {
        Context context(budget);
        const auto result = rounded(example.source, 30, context);
        CHECK(context.numeric_status() == 0);
        CHECK(agrees(result, example.expected, 30, context));
    }
    for (const auto mode : {Rounding::HalfEven, Rounding::HalfUp, Rounding::Floor, Rounding::Ceiling}) {
        NumericalPolicy policy;
        policy.rounding = mode;
        for (const auto *source : {"log(32,16)", "ln(32)/ln(16)"}) {
            Context context({}, policy);
            const auto result = rounded(source, 2, context);
            CHECK(context.numeric_status() == (LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED));
            CHECK(agrees(result, "1.25", 2, context));
        }
    }
    for (const auto *source : {"log(8+1e-70,2)", "ln(8+1e-70)/ln(2)"}) {
        Context context;
        const auto result = rounded(source, 10, context);
        CHECK(context.numeric_status() == (LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED));
        CHECK(agrees(result, "3", 10, context));
    }
    Context context;
    CHECK(take(export_binary64(take(parse("ln(9)/ln(3)", context)), context)) == 2.0);
    CHECK(context.numeric_status() == 0);
    return true;
}

bool rounding_policies() {
    const char *reference = "0.0000000000000002353602874713526624977572470936999595749669676277240766303535475945713821785251664274274663919320030599218174135966290435729003343";
    for (const auto mode : {Rounding::Up, Rounding::Down, Rounding::Ceiling, Rounding::Floor, Rounding::HalfUp,
                            Rounding::HalfDown, Rounding::HalfEven, Rounding::ZeroFiveUp, Rounding::Truncate}) {
        NumericalPolicy policy;
        policy.rounding = mode;
        Context positive({}, policy), negative({}, policy);
        CHECK(agrees(rounded("exp(1)-2.718281828459045", 15, positive), reference, 15, positive));
        const auto negative_reference = "-" + std::string(reference);
        CHECK(agrees(rounded("-(exp(1)-2.718281828459045)", 15, negative), negative_reference.c_str(), 15, negative));
        CHECK(positive.numerical().rounding == mode && negative.numerical().rounding == mode);
    }
    NumericalPolicy policy;
    policy.emax = 2;
    policy.emin = -2;
    Context narrow({}, policy);
    const auto result = rounded("(exp(1000)+exp(999))/(exp(1000)-exp(999))", 15, narrow);
    CHECK(narrow.numeric_status() == (LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED));
    CHECK(agrees(result, "2.16395341373865284877000401021802311709373860215079227253357411929608763478333948657440941880975011530924047716140809170665852691", 15, narrow));
    CHECK(narrow.numerical().emax == 2 && narrow.numerical().emin == -2);
    Context overflow({}, policy);
    const auto failed = parse("round_result(exp(1000)+1,15)", overflow);
    CHECK(!failed && failed.error().code == ErrorCode::NumericalRange);
    CHECK(overflow.numeric_status() & LMMC_DECIMAL_OVERFLOW);
    Context exact;
    CHECK(agrees(rounded("sin(1)-sin(1)", 15, exact), "0", 15, exact));
    CHECK(exact.numeric_status() == 0);
    return true;
}

bool execution_contracts() {
    Context setup;
    const auto source = take(parse("sin(exp(1))", setup));
    Context measured;
    take(round_result(source, 100, measured));
    Budget budget;
    budget.max_steps = measured.steps_used() - 1;
    Context limited(budget);
    const auto exhausted = round_result(source, 100, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = round_result(source, 100, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Context owner;
    bool wrong_thread = false;
    std::thread thread([&] {
        const auto result = round_result(source, 100, owner);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    thread.join();
    CHECK(wrong_thread);
    Context symbolic;
    const auto deferred = rounded("exp(10000000000000000000)+x", 15, symbolic);
    CHECK(deferred.kind() == ExpressionKind::RoundResult && symbolic.numeric_status() == 0);
    const auto survivor = [] {
        Context temporary;
        return rounded("sin(exp(1))", 15, temporary);
    }();
    CHECK(agrees(survivor, "0.4107812905029086954760094920183605918883069703934153453045716588061351824376549958759786190454355935399829172599330261102561205821", 15, symbolic));
    return true;
}
} // namespace

int main() {
    return closed_values() && complex_values() && complex_powers() && large_powers() && logarithms() &&
        rounding_policies() && execution_contracts() ? 0 : 1;
}
