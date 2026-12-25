#include <lmcas/functions.hpp>
#include <lmcas/scalar_tasks.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <limits>
#include <utility>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using test::value;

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
        "atan2", "max", "min", "sign", "floor", "ceil", "round", "log", "remainder",
        "zeta", "elliptic_e", "elliptic_k", "e1", "root_of", "bessel_j", "factorial", "binomial",
        "rising", "falling", "elliptic_f", "elliptic_e_inc", "elliptic_pi", "jacobi_p"
    };
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    for (std::size_t index = 0; index < sizeof(names) / sizeof(names[0]); ++index) {
        const auto function = static_cast<Function>(index);
        const auto *info = function_info(function);
        CHECK(info && info->function == function && info->name == names[index]);
        CHECK(find_function(names[index]) == function);
        const bool binary = function == Function::Beta || function == Function::Atan2 ||
            function == Function::Log || function == Function::Remainder ||
            function == Function::BesselJ || function == Function::Binomial ||
            function == Function::Rising || function == Function::Falling ||
            function == Function::EllipticF || function == Function::EllipticEIncomplete;
        const bool variadic = function == Function::Max || function == Function::Min || function == Function::RootOf;
        CHECK(info->minimum_arity == (function == Function::JacobiP ? 4u : function == Function::EllipticPi ? 3u :
            binary || function == Function::RootOf ? 2u : 1u));
        CHECK(variadic ? !info->maximum_arity : info->maximum_arity == info->minimum_arity);
        const auto arguments = function == Function::RootOf ? std::vector<Expression>{expr("1", context), x, y} :
            function == Function::JacobiP ? std::vector<Expression>{x, y, z, x} :
            variadic || function == Function::EllipticPi ? std::vector<Expression>{x, y, z} :
            binary ? std::vector<Expression>{x, y} : std::vector<Expression>{x};
        const auto call = value(apply(function, arguments, context));
        CHECK(call.function() == function && call.child_count() == arguments.size());
        for (std::size_t i = 0; i < arguments.size(); ++i)
            CHECK(same_structure(value(call.child(i)), arguments[i]));
        const auto encoded = value(encode(call, context));
        CHECK(same_structure(value(decode(encoded, context)), call));
        const auto parsed = value(parse(value(display(call, context)), context));
        // A symbolic base in math text admits principal logarithms, unlike the registered real-base call.
        CHECK(same_structure(parsed, function == Function::Log ? expr("ln(x)/ln(y)", context) : call));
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
    const auto log = value(apply(Function::Log, {x, expr("2", context)}, context));
    CHECK(same_structure(value(parse(value(display(log, context)), context)), log));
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
        {"factorial(0)", "1"}, {"factorial(21)", "51090942171709440000"},
        {"binomial(5,6)", "0"}, {"binomial(100,50)", "100891344545564193334812497256"},
        {"bessel_j(0,0)", "1"}, {"bessel_j(-3,0)", "0"},
        {"gamma(-1/2)/gamma(1/2)", "-2"}, {"gamma(-3/2)/gamma(7/2)", "32/45"},
        {"gamma(-13/4)/gamma(3/4)", "256/585"}, {"gamma(3/4)/gamma(-13/4)", "585/256"},
        {"gamma(10/3)/gamma(1/3)", "28/27"}, {"gamma(-5/3)/gamma(1/3)", "9/10"},
        {"lambert_w(0)", "0"}, {"lambert_w(exp(1))", "1"},
        {"lambert_w(-exp(-1))", "-1"}, {"lambert_w_minus_one(-exp(-1))", "-1"},
        {"lambert_w(3*exp(3))", "3"}, {"lambert_w(-exp(-1/2)/2)", "-1/2"},
        {"lambert_w_minus_one(-3*exp(-3))", "-3"},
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
    CHECK(expr("lambert_w(-3*exp(-3))", context).function() == Function::LambertW);
    CHECK(expr("lambert_w_minus_one(-exp(-1/2)/2)", context).function() == Function::LambertWMinusOne);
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
    {
        Context context;
        const auto call = expr("bessel_j(1,2)", context);
        CHECK(rounded_equal(value(approximate(call, 18, context)), "0.576724807756873387", 18, context));
        CHECK(rounded_equal(value(round_result(expr("1+2*bessel_j(1,2)", context), 18, context)),
            "2.15344961551374677", 18, context));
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

bool compositions() {
    Context context;
    struct Sample { const char *input, *expected; };
    for (const auto &sample : {Sample{"digamma(-sqrt(2))+1", "2.527988034212010215629484"},
             Sample{"digamma(-1/3)+1", "2.681765584213411527597659"},
             Sample{"lambert_w(-exp(-2))", "-0.1585943395630393621533953"},
             Sample{"lambert_w_minus_one(-exp(-2))", "-3.146193220620582585237061"},
             Sample{"zeta(ln(2))", "-2.704464884742836917718151"},
             Sample{"real_part(gamma(complex(1,1)))+1", "1.498015668118356042713691"},
             Sample{"imag_part(ei(complex(-2,0)))-3", "0.1415926535897932384626434"},
             Sample{"imag_part(ei(complex(-2,-0)))+3", "-0.1415926535897932384626434"},
             Sample{"real_part(elliptic_k(complex(2,0)))+imag_part(elliptic_k(complex(2,0)))",
                 "2.62205755429211981046484"},
             Sample{"elliptic_e(ln(2))", "1.245736780688100756648828"}}) {
        const auto call = expr(sample.input, context);
        CHECK(rounded_equal(value(round_result(call, 25, context)), sample.expected, 25, context));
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
    CHECK(rounded_equal(value(approximate(reduced, 45, context)), reference, 45, context));
    CHECK(rounded_equal(value(scalar::approximate_step(reduced, 45, context)),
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

bool integral_functions() {
    Context context;
    struct Sample { const char *input, *real, *imaginary; };
    const Sample samples[] = {
        {"Ei(2)", "4.954234356001890163379505130227035275518053562420042054527095254570707913298407190883096971852850163141514197", nullptr},
        {"E1(1)", "0.2193839343955202736771637754601216490310472934069082075779786130735686985591415447222102510351372499547582346", nullptr},
        {"Ci(2)", "0.422980828774864995698565153198255894135737756306187688110162455765602303699641621422469802337879789691701213", nullptr},
        {"li(2)", "1.045163780117492784844588889194613136522615578151201575832909144075013205210359530172717405626383356306020829", nullptr},
        {"Si(complex(1,1))", "1.104222658235581739558753969850167529521414121894665247941707952040589743278928710193367016496981375111955753",
            "0.882453805007917743376124044694948448420273067530323262705879308029091842541478355191772855924051616757386960"},
        {"digamma(-1/2)", "0.0364899739785765205590236670012444328068403953395658929528727461283450292829458978513262827154158754013655907", nullptr},
        {"digamma(complex(1,1))", "0.094650320622476977271878482721910722476262971763541623232989724118905114759280653383470709495453671813764612",
            "1.076674047468581174134050794750000490445656266403816665575062484390154247918310021743565551759395491876517890"},
        // mpmath, 165 digits, independent of the interval kernels.
        {"lambert_w(complex(1.3,2.25))", "0.90793633975844850823629364751327054064657421033229486046731342728328863599844650301403244191439779069884867894",
            "0.52369402501733253680555494720260470084927611411733857147448908015842757288456638866698283221845740278745753456"},
        {"lambert_w_minus_one(complex(1.3,2.25))", "-0.3231798637950443857618897282068895095341121556641601787237741187022728444755079302995889450565353023387885236",
            "-3.5753662790102446717756721744692018950851072873715753833677805820271644855110081945619994224219174396518085293"},
        {"elliptic_k(complex(1.3,2.25))", "1.1805369766310082355973920642036815096901303460139505068448005296352098683861531504113361617601299975095157767",
            "0.60080863910619340625846569850264387709528939328801377770288515078634035039832463796564316782617717601784436805"},
        {"elliptic_e(complex(1.3,2.25))", "1.4686346351984146475613245044482320573626652669306443060136548956747907763305217172091590619359562085140775936",
            "-0.94182431878770111326241093751967327741336891659855414866050589868721447467461424940400677638432676574144623139"},
        {"zeta(complex(1.3,2.25))", "0.68490450899321263856976812392035870504865596194857690755342250992180507658183547165751385196906175191988946789",
            "-0.27735656428389160539040710317621172359423243865307740991710012696850867927342515625401161170209848693233935143"},
        {"gamma(complex(1.3,2.25))", "0.10735865027206744748641670588694545191433113179285235067245764554774509964781610789540654929172040886922998699",
            "0.091978180599093369411357988301958237358403025535829029296123221128435403787283015021829745397969177765359030689"},
        {"e1(complex(1.3,2.25))", "-0.085508298213714344742436003866722067103541022388625904814757528065330518842001906640356291664878536638906697299",
            "-0.0041614841619272617948312749190159866006885128464915296840835112920282077133475530919229565896529485367380719269"},
        {"ei(complex(1.3,2.25))", "0.95233787431650746564980066787373662286748425698540805895128384206110332470600988230373601556700640453983601314",
            "4.202783567112879702879901065409799264353398900473526032694514698591091391159122029332198988927047149243847855"},
        {"li(complex(1.3,2.25))", "1.6631964154892535838133183552567907799810595199706254678863877897148341652289737767992954132536319621248765742",
            "2.4557211457364648015996575958904042722079843377198098636854019434039336772086327200575643188428816477491091336"},
        {"erfc(complex(1.3,2.25))", "5.5677771274845822332227416155732279374838785556016906373662645120787464711509792271064782395835588931283859001",
            "-3.3405216473112329815973013964458243478574145487742676709557396693105200293110887589609912121897703036308686967"},
        {"ci(complex(1.3,2.25))", "2.063021807091532556375641156361286255705228782625602978597630404749199147579541328242711498899647323990545384",
            "-0.820585390164365312140117640382980320902089816187375088375937158955669667896998082825238504363234779612279227"},
        // mpmath 1.3.0, decimal strings at 160 and 260 digits. Principal W and E1;
        // ellipk takes the parameter m, not the modulus. Round each component separately.
        {"lambert_w(1+2*I)", "0.82377121670923049896271423468090286786023500505307192224036827894125327743395503473581408892217441125410454178",
            "0.53292898679544160508820142257233008533933039330859679576793786667589449651328288099051702732946659870436489658"},
        {"gamma(-3/2+0.1*I)", "2.2512010880494538094710774983642668963490275151130587890130569429475278985486904572764492271670596367771884686",
            "0.15864510613144550723206020497374760772266784373453941207377069413816152309661151759622628778774022462501870566"},
        {"gamma(1/2+2*I)", "0.08985517670643163581424781294543541297925210076446203711254632357624627144156771831134569591038878270217911728",
            "-0.060493760292887568479767679440822914353111236870529183282916214550706175817642404223892119213946498044236433605"},
        {"elliptic_k(0.99+0.001*I)", "3.6931557646712194725541503683983474080295582467077071643520758695703077973910941149089960201657208539857871833",
            "0.049280853559101239599104963315038023389647631724483769602838541085720879629081559851645027411912254560675925503"},
        {"elliptic_k(0.5+0.2*I)", "1.8197852947856399210570853297196589672228408221580105417094855459229931704877262668662267269319161980580727446",
            "0.16017026045285438614821894880944234734557952690812236096545728466877081443028072243968065448116492201332096254"},
        {"e1(1+I)", "0.00028162445198141832550992803865893083224172339221507082558201498705677209330685607511055368727962025750461404677",
            "-0.17932453503935894014528414940346100536450560165248061174450344110258943959635478390673099850396275086724911936"},
        {"zeta(2+I)", "1.1503557032549026717428499347448667155728546401305274706601318884534596735783286371849866525404252237850532939",
            "-0.43753086591960788111752789859284305986715700991701748815734769962703318590582980707742554009867075776617550439"},
        {"zeta(1/2+14*I)", "0.022241142609993589246213199203968626386786243194923632475936481360388746615999557459658712623491837326764504911",
            "-0.10325812326645005790236309555257383450754903046410071471742902502871792653489523040791553103171930263984716528"},
        {"erf(complex(1,1))", "1.316151281697947644880271080243670369027706529252016378147339762622543139210274187678640989140299866150447161",
            "0.190453469237834686284108861969162442437777309750714731345898170029983132307806829865408744073502914113914432"}
    };
    for (const auto &sample : samples) {
        const auto call = expr(sample.input, context);
        const auto restored = value(decode(value(encode(call, context)), context));
        CHECK(same_structure(call, restored));
        for (const auto precision : {15, 100}) {
            const auto result = value(round_result(restored, precision, context));
            CHECK(same_structure(result, value(approximate(call, precision, context))));
            if (sample.imaginary) {
                CHECK(result.kind() == ExpressionKind::Complex);
                CHECK(rounded_equal(value(result.child(0)), sample.real, precision, context));
                CHECK(rounded_equal(value(result.child(1)), sample.imaginary, precision, context));
            } else CHECK(rounded_equal(result, sample.real, precision, context));
            CHECK(same_structure(value(decode(value(encode(result, context)), context)), result));
        }
    }
    return true;
}

bool incomplete_elliptic() {
    Context context;
    // mpmath ellipf, ellipe and ellippi, 118 decimal digits; m is the parameter.
    struct Sample { const char *input; const char *expected; };
    const Sample samples[] = {
        {"elliptic_f(1,1/2)", "1.083216772845168750444132451565314687848946641405311656797818722631450760784494491592341014826798783843295999056845305"},
        {"elliptic_e_inc(1,1/2)", "0.9273298836244400669659041649607605317696019009502299615651435416105782929364262938324459423096651384742707829943641247"},
        {"elliptic_pi(1/4,1,1/2)", "1.171635421618677187048425540329655176150360772136388918740224491340204750642970322271478766133304205830668881729954924"},
        {"elliptic_f(-8,-2)", "-5.941604308018035721466805491921005457201067703026545201229361928721721052494457907708036292053757643809413571146773146"},
        {"elliptic_e_inc(6,-1)", "7.353528201374185022748362852722792437245071308335167172068524891310448417290918703030902268201863631528045285502373702"},
        {"elliptic_pi(-3,4,1/2)", "2.360024135243607516099429523681408102157560337439519451358646155959089824748658842492465961881580925678888982104524115"},
        {"elliptic_pi(1,1/2,2)", "0.6067901726319758797204260679578765965348702024610736802546773116003358584169470665409052522637203726750179634629401737"},
        {"elliptic_pi(1/2,1,1/2)", "1.288978174244979231569108543981862163532944994484682210748473363097770823675783387834676771900848952935535423628210078"}
    };
    for (const auto &sample : samples) {
        const auto call = expr(sample.input, context);
        for (const auto precision : {15, 100}) {
            const auto result = value(round_result(call, precision, context));
            CHECK(rounded_equal(result, sample.expected, precision, context));
            CHECK(same_structure(result, value(approximate(call, precision, context))));
        }
    }
    CHECK(rounded_equal(value(round_result(expr("elliptic_pi(1/4,acos(-1)/2,1/2)", context), 60, context)),
        "2.1676193607665559599061575715383974749391430104821240858821614094832823857474730689", 60, context));
    CHECK(rounded_equal(value(round_result(expr("elliptic_pi(-1e40,1,1/2)", context), 60, context)),
        "1.57079632679489661922771994393532826900676297485376684065982248521758120181e-20", 60, context));
    // Less than pi/4 by about 1e-55: 1-2*sin(phi)^2 vanishes at working precision.
    CHECK(rounded_equal(value(round_result(expr(
        "elliptic_f(0.7853981633974483096156608458198757210492923498437764551437361480769541,2)", context),
        30, context)), "1.3110287771460599052324197944983461113414195", 30, context));
    NumericalPolicy policy;
    policy.rounding = Rounding::Floor;
    Context floor({}, policy);
    CHECK(rounded_equal(value(round_result(expr("-elliptic_pi(1/4,1,1/2)", floor), 16, floor)),
        "-1.171635421618678", 16, floor));
    for (const auto *source : {"elliptic_f(3,2)", "elliptic_e_inc(-3,2)", "elliptic_pi(2,3,1/2)"}) {
        // The endpoint itself is regular but the integration path is not.
        const auto call = expr(source, context);
        CHECK(value(approximate(call, 30, context)).kind() == ExpressionKind::Approximate);
        CHECK(value(round_result(call, 30, context)).kind() == ExpressionKind::RoundResult);
    }
    return true;
}

bool sensitive_arguments() {
    Context context;
    constexpr auto precision = 60;
    const auto within = [&](const Expression &part, const char *expected, const char *tolerance) {
        CHECK(part.kind() == ExpressionKind::Number && part.precision() == precision);
        const auto center = expr(expected, context), radius = expr(tolerance, context);
        CHECK(value(numeric_compare(part, value(subtract(center, radius, context)), context)) > 0);
        CHECK(value(numeric_compare(part, value(add(center, radius, context)), context)) < 0);
        return true;
    };

    // mpmath 1.3.0 at 260 digits. Near -1/e, |W0'| is about 1165, amplifying
    // the rounding of exp(1) and its reciprocal in step mode.
    const char *real = "-0.99835128009635348295827044978112196940236155983911937163741428578417458152";
    const char *imag = "0.0016469104522173180722345917653937421346073548418906811329245819007691938907";
    const auto step = value(scalar::approximate_step(expr("lambert_w(-1/e+1e-6*I)", context), precision, context));
    CHECK(step.kind() == ExpressionKind::Complex);
    CHECK(within(value(step.child(0)), real, "2e-57"));
    CHECK(within(value(step.child(1)), imag, "2e-57"));

    // The 125-digit decimal for -1/e changes W0 by less than 5e-123.
    const auto decimal = expr("lambert_w(complex(-0.36787944117144232159552377016146086744581113103176783450783680169746149574489980335714727434591964374662732527684399520824698,1e-6))", context);
    const auto final = value(round_result(decimal, precision, context));
    CHECK(final.kind() == ExpressionKind::Complex);
    CHECK(rounded_equal(value(final.child(0)), real, precision, context));
    CHECK(rounded_equal(value(final.child(1)), imag, precision, context));

    // This decimal ordinate is not a zero. Use absolute half-ulp bounds.
    const auto zeta = value(round_result(expr("zeta(1/2+14.134725141734693790*I)", context), precision, context));
    CHECK(zeta.kind() == ExpressionKind::Complex);
    CHECK(within(value(zeta.child(0)), "5.7019244502253568325394864477920677516241651302773915960683668893159606776e-20", "5e-80"));
    CHECK(within(value(zeta.child(1)), "-3.5816388376876392555757871445216278258827262108896158148270176971097140856e-19", "5e-79"));
    return true;
}

bool unsupported_calls() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    for (const auto function : {Function::Beta, Function::Atan2, Function::Log, Function::Max, Function::Min,
                                Function::BesselJ, Function::Binomial}) {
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
    for (const auto *source : {"beta(complex(1,1),2)", "log_gamma(complex(1,1))"}) {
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
        const auto outside = value(apply(function, below, context));
        CHECK(outside.kind() == ExpressionKind::Complex);
        CHECK(rounded_equal(value(outside.child(0)), "-1", 15, context));
        CHECK(rounded_equal(value(outside.child(1)), function == Function::LambertW ?
            "8.22007971483661770773928e-9" : "-8.22007971483661770773928e-9", 15, context));
        CHECK(same_structure(value(decode(value(encode(outside, context)), context)), outside));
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
                               "e1(0)", "li(0)", "li(1)", "lambert_w_minus_one(0)",
                               "beta(0,2)", "beta(2,0)", "log(2,1)", "log(2,0)",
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
    for (const auto *source : {"gamma(complex(-2,1e-25))", "zeta(complex(1,1e-40))",
             "elliptic_pi(1/4,1,1/2)",
             "elliptic_e(complex(1,1e-30))", "lambert_w_minus_one(complex(-1/5,1e-40))",
             "imag_part(li(complex(1/2,0)))+1"}) {
        const auto value = expr(source, context);
        const auto result = round_result(value, 100, cancelled);
        CHECK(!result && result.error().code == ErrorCode::Cancelled);
        Budget limited;
        limited.max_steps = 250;
        Context short_run(limited);
        const auto stopped = round_result(value, 100, short_run);
        CHECK(!stopped && stopped.error().code == ErrorCode::ResourceLimit);
    }
    const auto unknown = expr("beta(x,y)", context);
    Budget small;
    small.max_output_nodes = 1;
    Context limited(small);
    const auto too_large = approximate(unknown, 100, limited);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    return true;
}
} // namespace

int unit_test_special_functions(int, char **) {
    return registry() && endpoints() && references() && compositions() && zeta_rounding() && stored_values() && unsupported_calls() &&
        integral_functions() && incomplete_elliptic() && sensitive_arguments() && atan2_and_lambert() && failures() ? 0 : 1;
}
