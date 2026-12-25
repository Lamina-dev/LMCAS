#include <lmcas/statistics.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdint>
#include <string>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using test::take;

Budget budget() { Budget result; result.max_steps = 200'000'000; return result; }
Expression value(const char *text, Context &context) { return take(parse(text, context)); }
Expression exact_value(const Expression &input, Context &context) {
    return take(exact(take(display(input, context)), context));
}
bool equal(const Expression &actual, const Expression &expected, Context &context) {
    return take(numeric_compare(actual, expected, context)) == 0;
}
bool near(const Expression &actual, const char *expected, std::int64_t precision, Context &context) {
    auto difference = take(subtract(exact_value(actual, context), value(expected, context), context));
    auto error = take(approximate(take(apply(Function::Abs, difference, context)), precision + 10, context));
    return take(numeric_compare(error, value(precision == 15 ? "1e-13" : "1e-90", context), context)) < 0;
}
Expression statistic(statistics::Statistic kind, const Expression &input, std::int64_t precision,
                     Context &context, std::optional<Expression> paired = {}, std::optional<Expression> p = {}) {
    return take(statistics::summarize({kind, input, std::move(paired), std::move(p)}, precision, context));
}

bool moments() {
    using S = statistics::Statistic;
    for (const auto precision : {15, 100}) {
        NumericalPolicy policy; policy.precision = 3;
        Context context(budget(), policy);
        auto x = value("vector(1,2,3)", context), y = value("vector(3,5,7)", context);
        const std::pair<S, const char *> cases[] = {
            {S::Mean,"2"}, {S::VariancePopulation,"2/3"}, {S::VarianceSample,"1"},
            {S::StddevPopulation,"0.81649658092772603273242802490196379732198249355222337614423085575032012581910500884661981103488007827286486708"},
            {S::StddevSample,"1"}, {S::CovariancePopulation,"4/3"}, {S::CovarianceSample,"2"},
            {S::CorrelationPopulation,"1"}, {S::CorrelationSample,"1"}, {S::Median,"2"}, {S::Quantile,"1.5"}
        };
        for (const auto &item : cases) {
            auto result = statistic(item.first, x, precision, context, y, value("1/4", context));
            CHECK(result.precision() == precision && near(result, item.second, precision, context));
        }
        auto rational = value("vector(1/3,2/3,1)", context);
        CHECK(near(statistic(S::Mean, rational, precision, context), "2/3", precision, context));
        CHECK(near(statistic(S::VarianceSample, rational, precision, context), "1/9", precision, context));
        CHECK(near(statistic(S::StddevSample, rational, precision, context), "1/3", precision, context));
        auto cancelling = value("vector(1e1000/3,1,-(1e1000+1)/3)", context);
        CHECK(near(statistic(S::Mean, cancelling, precision, context), "2/9", precision, context));
        auto offset = value("vector(1e1000,1e1000+1,1e1000+2)", context);
        CHECK(equal(statistic(S::VarianceSample, offset, precision, context), value("1", context), context));
        const auto input_encoding = take(encode(x, context));
        (void)statistic(S::Median, x, precision, context);
        CHECK(take(encode(x, context)) == input_encoding);
    }
    NumericalPolicy policy; policy.emax = 1000; policy.emin = -1000;
    Context context(budget(), policy);
    auto x = value("vector(-1e1000,1e1000)", context);
    CHECK(equal(statistic(S::Mean, x, 100, context), value("0", context), context));
    CHECK(equal(statistic(S::StddevPopulation, x, 100, context), value("1e1000", context), context));
    CHECK(equal(statistic(S::CorrelationPopulation, x, 100, context, x), value("1", context), context));
    auto variance = statistics::summarize({S::VariancePopulation, x, {}, {}}, 100, context);
    CHECK(!variance && variance.error().code == ErrorCode::NumericalRange);
    return true;
}

bool matrix_and_histogram() {
    using M = statistics::MatrixStatistic;
    Context context(budget());
    auto input = value("matrix(3,2,1,3,2,5,3,7)", context);
    auto means = take(statistics::matrix(M::ColumnMean, input, 100, context));
    CHECK(means.kind() == ExpressionKind::Vector && means.child_count() == 2);
    CHECK(equal(take(means.child(0)), value("2", context), context));
    CHECK(equal(take(means.child(1)), value("5", context), context));
    for (const auto kind : {M::CovariancePopulation, M::CovarianceSample, M::CorrelationPopulation, M::CorrelationSample}) {
        auto result = take(statistics::matrix(kind, input, 100, context));
        CHECK(result.kind() == ExpressionKind::Matrix && result.shape()->rows == 2 && result.shape()->cols == 2);
        const bool covariance = kind == M::CovariancePopulation || kind == M::CovarianceSample;
        const char *expected[] = {"1", "2", "2", "4"};
        for (std::size_t i = 0; i < 4; ++i) {
            auto target = value(covariance ? expected[i] : "1", context);
            if (kind == M::CovariancePopulation) target = take(multiply(target, value("2/3", context), context));
            CHECK(near(take(result.child(i)), take(display(target, context)).c_str(), 100, context));
        }
    }
    auto constant = value("matrix(2,2,1,2,1,3)", context);
    auto invalid = statistics::matrix(M::CorrelationSample, constant, 100, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    auto constant_rational = take(statistics::histogram(value("vector(1/3,1/3)", context), 2, 15, context));
    CHECK((constant_rational.counts == std::vector<std::size_t>{0,2}));
    auto samples = value("vector(0,1/3,2/3,1)", context);
    auto histogram = take(statistics::histogram(samples, 3, 15, context));
    CHECK((histogram.counts == std::vector<std::size_t>{1,1,2}));
    const char *edges[] = {"0", "1/3", "2/3", "1"};
    for (std::size_t i = 0; i < 4; ++i) CHECK(near(take(histogram.edges.child(i)), edges[i], 15, context));
    auto constant_histogram = take(statistics::histogram(value("vector(4,4,4)", context), 2, 100, context));
    CHECK((constant_histogram.counts == std::vector<std::size_t>{0,3}));
    CHECK(equal(take(constant_histogram.edges.child(0)), value("3.5", context), context));
    CHECK(equal(take(constant_histogram.edges.child(2)), value("4.5", context), context));
    return true;
}

bool distributions() {
    using D = probability::Distribution;
    using O = probability::Operation;
    // Elementary identities evaluated independently with mpmath at 120 digits.
    const char *normal = "0.39894228040143267793994605993438186847585863116493465766592582967065792589930183850125233390730693643030255886";
    const char *cauchy = "0.31830988618379067153776752674502872406891929148091289749533468811779359526845307018022760553250617191214568545";
    const char *exponential_pdf = "0.18393972058572116079776188508073043372290556551588391725391840084873074787244990167857363717295982187331366264";
    const char *exponential_cdf = "0.63212055882855767840447622983853913255418886896823216549216319830253850425510019664285272565408035625337267472";
    struct Case { D family; const char *parameters; const char *x; const char *pdf; const char *cdf; const char *p; const char *quantile; };
    const Case cases[] = {
        {D::Normal,"vector(0,1)","0",normal,"0.5","0.5","0"},
        {D::StudentT,"vector(1)","0",cauchy,"0.5","0.75","1"},
        {D::ChiSquared,"vector(2)","2",exponential_pdf,exponential_cdf,exponential_cdf,"2"},
        {D::F,"vector(2,2)","1","0.25","0.5","0.5","1"},
        {D::Gamma,"vector(1,2)","2",exponential_pdf,exponential_cdf,exponential_cdf,"2"},
        {D::Beta,"vector(2,3)","0.5","1.5","11/16","11/16","0.5"}
    };
    for (const auto precision : {15, 100}) {
        Context context(budget());
        for (const auto &item : cases) {
            auto params = value(item.parameters, context);
            std::vector<Expression> parameters;
            for (std::size_t i = 0; i < params.child_count(); ++i) parameters.push_back(take(params.child(i)));
            for (const auto op : {O::Density, O::Cumulative, O::Quantile}) {
                probability::Request request{item.family, op, value(op == O::Quantile ? item.p : item.x, context), parameters, 0, 0, 100000};
                auto result = take(probability::evaluate(request, precision, context));
                const auto *expected = op == O::Density ? item.pdf : op == O::Cumulative ? item.cdf : item.quantile;
                CHECK(result.precision() == precision && near(result, expected, precision, context));
            }
        }
        for (const auto op : {O::Density, O::Cumulative}) {
            probability::Request binomial{D::Binomial, op, {}, {value("1/2", context)}, 3, 10, 100000};
            CHECK(near(take(probability::evaluate(binomial, precision, context)), op == O::Density ? "15/128" : "11/64", precision, context));
            probability::Request poisson{D::Poisson, op, {}, {value("2", context)}, 3, 0, 100000};
            const auto *expected = op == O::Density ?
                "0.18044704431548358919199932662997920454350872787943450862421183020543116546865025324946416332087606500676971625" :
                "0.8571234604985470486619968014924012215816664574273139159650061934757980359760887029349547757741613087821561522";
            CHECK(near(take(probability::evaluate(poisson, precision, context)), expected, precision, context));
        }
        Context scaled;
        probability::Request tiny_tail{D::Gamma, O::Cumulative, value("1e-308", scaled),
            {value("1/2", scaled), value("1e308", scaled)}, 0, 0, 100000};
        auto tail = take(probability::evaluate(tiny_tail, precision, scaled));
        auto normalized = take(multiply(tail, value("1e308", scaled), scaled));
        CHECK(near(normalized,
            "1.128379167095512573896158903121545171688101258657997713688171443421284936882986828973487320404214726886056695812723",
            precision, scaled));
    }
    Context context(budget());
    const auto order = take(probability::uniform_order_mean(value("-3", context), value("7", context),
        value("4", context), value("2", context), context));
    CHECK(order.conditions().empty() && equal(order.expression(), value("1", context), context));
    CHECK(!probability::uniform_order_mean(value("0", context), value("1", context),
        value("3", context), value("4", context), context));
    CHECK(!probability::poisson_variance(value("-1", context), context));
    probability::Request normal_tail{D::Normal, O::Quantile, value("1-1/10^40", context),
        {value("0", context), value("1", context)}, 0, 0, 1000};
    for (const auto precision : {15, 30}) {
        const auto expected = precision == 15 ? "13.3109213714252" : "13.3109213714251708900295009567";
        const auto upper = take(probability::evaluate(normal_tail, precision, context));
        CHECK(upper.precision() == precision && equal(upper, value(expected, context), context));
    }
    normal_tail.argument = value("1/10^40", context);
    CHECK(equal(take(probability::evaluate(normal_tail, 15, context)), value("-13.3109213714252", context), context));
    normal_tail.parameters = {value("-3", context), value("2", context)};
    normal_tail.argument = value("1-3/10^60", context);
    CHECK(equal(take(probability::evaluate(normal_tail, 15, context)), value("29.6607791363649", context), context));
    const auto shifted = take(probability::evaluate(normal_tail, 100, context));
    CHECK(shifted.precision() == 100 && equal(shifted, value(
        "29.66077913636487526921672481875705791700255276210546418396216870911267931163963039737888694387661461", context), context));
    normal_tail.parameters = {value("0", context), value("1", context)};
    // Independent mpmath references, evaluated at 520 decimal digits.
    const std::pair<int, const char *> tails[] = {
        {60, "13.3109213714251708900295009567012249777463400146002321399356"},
        {80, "13.310921371425170890029500956701224977746340014600232139935569852791696386852689"},
        {100, "13.31092137142517089002950095670122497774634001460023213993556985279169638685268914025172033050140032"}
    };
    for (const auto &[precision, expected] : tails) {
        normal_tail.argument = value("1-1e-40", context);
        const auto upper = take(probability::evaluate(normal_tail, precision, context));
        CHECK(upper.precision() == precision && equal(upper, value(expected, context), context));
        normal_tail.argument = value("1e-40", context);
        // Evaluate the survival probability directly, not 1 - CDF(x).
        // At x = 13.3109... the density is below 1.4e-39; half an ulp
        // in the quantile is 5e(1-precision). Checked with mpmath 1.3.0 at 260 digits.
        probability::Request survival{D::Normal, O::Cumulative, take(negate(upper, context)),
            normal_tail.parameters, 0, 0, normal_tail.maximum_iterations};
        const auto tail = take(probability::evaluate(survival, 120, context));
        const auto residual = take(subtract(exact_value(tail, context), *normal_tail.argument, context));
        const auto tolerance = value(("7e-" + std::to_string(precision + 38)).c_str(), context);
        CHECK(tail.precision() == 120 && residual.number_properties());
        const auto error = residual.number_properties()->signbit ? take(negate(residual, context)) : residual;
        CHECK(take(numeric_compare(error, tolerance, context)) < 0);
        const auto lower = take(probability::evaluate(normal_tail, precision, context));
        CHECK(lower.precision() == precision && equal(lower, value(("-" + std::string(expected)).c_str(), context), context));
    }
    // Beta(a,1) has CDF x^a. An absolute tolerance on the quantile could accept zero.
    probability::Request beta{D::Beta, O::Quantile, value("0.1", context),
        {value("1/1000", context), value("1", context)}, 0, 0, 64};
    const auto quantile = take(probability::evaluate(beta, 100, context));
    CHECK(quantile.precision() == 100 && equal(quantile, value("1e-1000", context), context));
    beta.operation = O::Cumulative;
    beta.argument = quantile;
    const auto probability = take(probability::evaluate(beta, 120, context));
    CHECK(probability.precision() == 120 && equal(probability, value("0.1", context), context));
    normal_tail.argument = value("1/(1+10^80)", context);
    CHECK(equal(take(probability::evaluate(normal_tail, 100, context)), value(
        "-18.99163587882020711160220103906389190601250139595173668711469796020035735314515856356209380868673355", context), context));
    normal_tail.argument = value("1/2-1/10^120", context);
    CHECK(equal(take(probability::evaluate(normal_tail, 100, context)), value(
        "-2.506628274631000502415765284811045253006986740609938316629923576342293654607841974946595838378057266e-120", context), context));
    normal_tail.argument = value("3/4", context);
    normal_tail.parameters[0] = value("-0.674489750196081743202227014541307185386271799427", context);
    CHECK(equal(take(probability::evaluate(normal_tail, 100, context)), value(
        "6.326156228618956620937885948486792824430910954450447401677845735472134012931279911804620886253101274e-40", context), context));
    return true;
}

bool default_limits() {
    using D = probability::Distribution;
    using O = probability::Operation;
    for (const auto precision : {15, 100}) {
        Context context;
        probability::Request request{D::Gamma, O::Cumulative, value("1", context),
            {value("1", context), value("1", context)}};
        const auto result = take(probability::evaluate(request, precision, context));
        CHECK(result.precision() == precision);
        CHECK(near(result, "1-exp(-1)", precision, context));
        request.maximum_iterations = 0;
        const auto zero = probability::evaluate(request, precision, context);
        CHECK(!zero && zero.error().code == ErrorCode::InvalidArgument);
    }
    return true;
}

bool failures_and_ownership() {
    using S = statistics::Statistic;
    Context context(budget());
    auto samples = value("vector(1,2,3)", context);
    const statistics::Sample mean{S::Mean, samples, {}, {}};
    auto precision = statistics::summarize(mean, 0, context);
    CHECK(!precision && precision.error().code == ErrorCode::InvalidArgument);
    auto empty = statistics::summarize({S::Mean, value("vector()", context), {}, {}}, 15, context);
    CHECK(!empty && empty.error().code == ErrorCode::InvalidArgument);
    auto paired = statistics::summarize({S::CovarianceSample, samples, value("vector(1)", context), {}}, 15, context);
    CHECK(!paired && paired.error().code == ErrorCode::InvalidArgument);
    auto nonreal = value("vector(1/3,2/3,complex(0,1))", context);
    auto rejected = statistics::summarize({S::CovarianceSample, samples, nonreal, {}}, 15, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    CHECK(equal(statistic(S::Mean, samples, 15, context, nonreal), value("2", context), context));
    auto quantile = statistics::summarize({S::Quantile, samples, {}, value("2", context)}, 15, context);
    CHECK(!quantile && quantile.error().code == ErrorCode::InvalidArgument);
    auto histogram = statistics::histogram(samples, 0, 100, context);
    CHECK(!histogram && histogram.error().code == ErrorCode::InvalidArgument);
    probability::Request request{probability::Distribution::Normal, probability::Operation::Quantile,
        value("0", context), {value("0", context), value("1", context)}, 0, 0, 1000};
    auto endpoint = probability::evaluate(request, 100, context);
    CHECK(!endpoint && endpoint.error().code == ErrorCode::Domain);
    request.argument = value("1", context);
    auto upper_endpoint = probability::evaluate(request, 100, context);
    CHECK(!upper_endpoint && upper_endpoint.error().code == ErrorCode::Domain);
    request.argument = value("1e-40", context);
    request.maximum_iterations = 1;
    auto exhausted_tail = probability::evaluate(request, 100, context);
    CHECK(!exhausted_tail && exhausted_tail.error().code == ErrorCode::Nonconvergence);
    request.parameters[1] = value("0", context);
    auto zero_scale = probability::evaluate(request, 100, context);
    CHECK(!zero_scale && zero_scale.error().code == ErrorCode::Domain);
    request.argument = value("1/2", context); request.parameters.pop_back();
    auto parameters = probability::evaluate(request, 100, context);
    CHECK(!parameters && parameters.error().code == ErrorCode::InvalidArgument);
    Context cancelled; cancelled.cancel();
    auto stopped = statistics::summarize(mean, 15, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    auto limits = budget(); limits.max_steps = 1;
    Context limited(limits);
    auto exhausted = statistics::summarize(mean, 100, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    std::optional<Expression> retained;
    {
        Context temporary(budget());
        retained = statistic(S::Mean, samples, 100, temporary);
    }
    CHECK(equal(*retained, value("2", context), context) && retained->precision() == 100);
    CHECK(equal(statistic(S::Mean, samples, 15, context), value("2", context), context));
    return true;
}
bool shared_denominator_budget() {
    Context source;
    std::string input = "vector(";
    std::uint64_t denominator = 2;
    for (unsigned i = 1; i <= 63; ++i) {
        if (i > 1) input += ',';
        input += "1/" + std::to_string(denominator);
        if (i < 63) denominator *= 2;
    }
    input += ')';
    auto observations = value(input.c_str(), source);
    auto limits = budget();
    limits.max_integer_bits = 1024;
    Context context(limits);
    auto mean = statistic(statistics::Statistic::Mean, observations, 100, context);
    CHECK(near(mean, "(1-1/9223372036854775808)/63", 100, context));
    return true;
}

} // namespace

int unit_test_statistics(int, char **) {
    try { return moments() && matrix_and_histogram() && distributions() && default_limits() && failures_and_ownership() &&
        shared_denominator_budget() ? 0 : 1; }
    catch (const lmcas::Failure &error) { std::fprintf(stderr, "%s\n", error.message); return 1; }
}
