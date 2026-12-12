#include <lmcas/text.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/modular.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/sparse_iterative.hpp>
#include <lmcas/rational.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/factorization.hpp>
#include <lmcas/ideals.hpp>
#include <lmcas/multivariate.hpp>
#include <lmcas/algebraization.hpp>
#include <lmcas/algebraic.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/multivariate_factor.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/inequalities.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/units.hpp>
#include <lmcas/quantity.hpp>
#include <lmcas/geometry.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/ode_first_order.hpp>
#include <lmcas/ode.hpp>
#include <lmcas/numeric_ode.hpp>
#include <lmcas/ode_classification.hpp>
#include <lmcas/summation.hpp>
#include <lmcas/series.hpp>
#include <lmcas/transforms.hpp>
#include <lmcas/expansions.hpp>
#include <lmcas/affine_geometry.hpp>
#include <lmcas/differential_geometry.hpp>
#include <lmcas/surface_geometry.hpp>
#include <lmcas/complex_analysis.hpp>
#include <lmcas/geometric_calculus.hpp>
#include <lmcas/vector_integrals.hpp>
#include <lmcas/polynomial_system.hpp>
#include <lmcas/extrema.hpp>
#include <lmcas/numeric_quadrature.hpp>
#include <lmcas/numeric_root.hpp>
#include <lmcas/transcendental.hpp>
#include <lmcas/transcendental_factor.hpp>
#include <lmcas/fft.hpp>
#include <lmcas/interpolation.hpp>
#include <lmcas/numeric_optimization.hpp>
#include <lmcas/statistics.hpp>
#include <lmcas/random.hpp>
#include <lmcas/numeric_linear_algebra.hpp>
#include <lmcas/tensor.hpp>
#include <cstdio>
#include <string>
#include <utility>

#define REQUIRE(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

int main() {
    lmcas::Context context;
    auto one = lmcas::integer(1, context);
    auto sum = lmcas::parse("rational(1,3)+rational(2,3)", context);
    REQUIRE(one && sum && lmcas::same_structure(one.value(), sum.value()));
    auto cohort = lmcas::exact("1.00", context);
    REQUIRE(cohort && lmcas::same_structure(one.value(), cohort.value()));
    auto record = lmcas::encode(cohort.value(), context);
    REQUIRE(record);
    auto restored = lmcas::decode(record.value(), context);
    REQUIRE(restored && lmcas::same_structure(cohort.value(), restored.value()));
    auto record_again = lmcas::encode(restored.value(), context);
    REQUIRE(record_again && record.value() == record_again.value());

    auto imported = lmcas::import_binary64(0.1, context);
    auto decimal_tenth = lmcas::exact("0.1", context);
    REQUIRE(imported && decimal_tenth && imported.value().precision() == 15);
    auto comparison = lmcas::numeric_compare(imported.value(), decimal_tenth.value(), context);
    REQUIRE(comparison && comparison.value() > 0);
    auto exported = lmcas::export_binary64(imported.value(), context);
    REQUIRE(exported && exported.value() == 0.1);

    auto high_precision = lmcas::approximate(decimal_tenth.value(), 100, context);
    REQUIRE(high_precision && high_precision.value().precision() == 100);
    auto mixed = lmcas::add(imported.value(), high_precision.value(), context);
    REQUIRE(mixed && mixed.value().precision() == 100);
    auto quotient = lmcas::parse("x/x", context);
    REQUIRE(quotient && !lmcas::same_structure(quotient.value(), one.value()));
    auto text = lmcas::display(mixed.value(), context);
    REQUIRE(text);
    std::printf("exact sum=1; cohort roundtrip; binary64 payload retained; p100=%s\n", text.value().c_str());
    lmcas::Context functions;
    auto sine = lmcas::parse("approximate(sin(rational(1,3)),100)", functions);
    auto reference = lmcas::exact(
        "0.3271946967961522441733440852676206060643014068937597915900562770705763744817615233969107939075693610",
        functions);
    REQUIRE(sine && reference && sine.value().precision() == 100);
    auto order = lmcas::numeric_compare(sine.value(), reference.value(), functions);
    REQUIRE(order && order.value() == 0);
    auto product = lmcas::parse(
        "complex(1+rational(1,4503599627370496),approximate(1,15))*"
        "complex(1-rational(1,4503599627370496),1)", functions);
    REQUIRE(product && product.value().kind() == lmcas::ExpressionKind::Complex);
    auto real = product.value().child(0);
    auto expected = lmcas::exact("-4.93038065763132e-32", functions);
    REQUIRE(real && expected && real.value().precision() == 15);
    order = lmcas::numeric_compare(real.value(), expected.value(), functions);
    REQUIRE(order && order.value() == 0);

    auto x = lmcas::symbol("x", context);
    REQUIRE(x);
    auto assumptions = lmcas::Assumptions::create(
        {{x.value(), lmcas::semantics::Property::Real, true}}, context);
    REQUIRE(assumptions);
    lmcas::Context real_domain({}, {}, assumptions.value());
    auto root = lmcas::parse("sqrt(x^2)", real_domain);
    auto absolute = lmcas::apply(lmcas::Function::Abs, x.value(), real_domain);
    REQUIRE(root && absolute);
    auto simplified = lmcas::semantics::simplify(root.value(), real_domain);
    REQUIRE(simplified && simplified.value().kind() == lmcas::semantics::ResultKind::Value);
    REQUIRE(lmcas::same_structure(simplified.value().expression(), absolute.value()));
    lmcas::Context powers;
    auto negative_two = lmcas::integer(-2, powers);
    auto exponent = lmcas::import_binary64(0x1.0000000000001p0, powers);
    REQUIRE(negative_two && exponent);
    auto principal = lmcas::power(negative_two.value(), exponent.value(), powers);
    auto imaginary = lmcas::exact("-1.39514739920345e-15", powers);
    REQUIRE(principal && imaginary && principal.value().precision() == 15);
    auto expected_power = lmcas::complex(negative_two.value(), imaginary.value(), powers);
    REQUIRE(expected_power);
    auto same_value = lmcas::numeric_equal(principal.value(), expected_power.value(), powers);
    REQUIRE(same_value && same_value.value());
    auto rounded_exponent = lmcas::approximate(exponent.value(), 15, powers);
    REQUIRE(rounded_exponent && rounded_exponent.value().number_properties()->integer);
    auto integral_power = lmcas::power(negative_two.value(), rounded_exponent.value(), powers);
    REQUIRE(integral_power && integral_power.value().kind() == lmcas::ExpressionKind::Number);
    same_value = lmcas::numeric_equal(integral_power.value(), negative_two.value(), powers);
    REQUIRE(same_value && same_value.value());
    const std::string function_name("f\0", 2);
    auto declared = lmcas::symbolic_function(function_name, 2, context);
    auto declared_again = lmcas::symbolic_function(function_name, 2, context);
    REQUIRE(declared && declared_again && lmcas::same_structure(declared.value(), declared_again.value()));
    REQUIRE(lmcas::structural_hash(declared.value()) == lmcas::structural_hash(declared_again.value()));
    auto call = lmcas::apply(declared.value(), {one.value(), x.value()}, context);
    REQUIRE(call && call.value().symbolic_function()->name() == function_name);
    REQUIRE(call.value().symbolic_function()->arity() == 2);
    auto call_record = lmcas::encode(call.value(), context);
    REQUIRE(call_record);
    auto call_copy = lmcas::decode(call_record.value(), context);
    REQUIRE(call_copy && lmcas::same_structure(call.value(), call_copy.value()));
    auto defined = lmcas::semantics::query(call_copy.value(), lmcas::semantics::Property::Defined, context);
    REQUIRE(defined && defined.value().verdict() == lmcas::semantics::Verdict::Undetermined);
    auto replacement = lmcas::rule(x.value(), one.value(), context);
    REQUIRE(replacement);
    auto symbolic_sum = lmcas::add(x.value(), one.value(), context);
    REQUIRE(symbolic_sum);
    auto replaced = lmcas::substitute(symbolic_sum.value(), replacement.value(), context);
    REQUIRE(replaced && replaced.value().kind() == lmcas::ExpressionKind::Add);
    auto sum_value = lmcas::semantics::simplify(replaced.value(), context);
    auto two = lmcas::integer(2, context);
    REQUIRE(sum_value && two && lmcas::same_structure(sum_value.value().expression(), two.value()));
    auto pattern = lmcas::apply(declared.value(), {one.value(), x.value()}, context);
    REQUIRE(pattern);
    auto captures = lmcas::match_expr(call_copy.value(), pattern.value(), {x.value()}, context);
    REQUIRE(captures && captures.value() && captures.value()->size() == 1);
    REQUIRE(lmcas::same_structure(captures.value()->front().value, x.value()));
    auto reduction = lmcas::rule(pattern.value(), x.value(), context);
    REQUIRE(reduction);
    auto rewritten = lmcas::rewrite(call_copy.value(), reduction.value(), {x.value()}, context);
    REQUIRE(rewritten && lmcas::same_structure(rewritten.value(), x.value()));
    auto named_precision = lmcas::parse("approximate(precision=10+5,value=1)", context);
    REQUIRE(named_precision && named_precision.value().precision() == 15);
    auto omitted_precision = lmcas::parse("approximate(1)", context);
    REQUIRE(!omitted_precision && omitted_precision.error().code == lmcas::ErrorCode::InvalidArgument);
    auto negative_infinity = lmcas::infinity(lmcas::InfinitySign::Negative, context);
    REQUIRE(negative_infinity && !negative_infinity.value().number_properties()->finite);
    auto infinity_p100 = lmcas::approximate(negative_infinity.value(), 100, context);
    REQUIRE(infinity_p100 && infinity_p100.value().precision() == 100);
    auto infinity_record = lmcas::encode(infinity_p100.value(), context);
    REQUIRE(infinity_record);
    auto infinity_copy = lmcas::decode(infinity_record.value(), context);
    REQUIRE(infinity_copy && lmcas::same_structure(infinity_copy.value(), infinity_p100.value()));
    auto extended_real = lmcas::semantics::query(
        infinity_copy.value(), lmcas::semantics::Property::ExtendedReal, context);
    REQUIRE(extended_real && extended_real.value().verdict() == lmcas::semantics::Verdict::Proven);
    auto finite_real = lmcas::semantics::query(
        infinity_copy.value(), lmcas::semantics::Property::Real, context);
    REQUIRE(finite_real && finite_real.value().verdict() == lmcas::semantics::Verdict::Disproven);
    auto signed_zero = lmcas::divide(one.value(), infinity_copy.value(), context);
    REQUIRE(signed_zero && signed_zero.value().precision() == 100);
    REQUIRE(signed_zero.value().number_properties()->zero && signed_zero.value().number_properties()->signbit);
    auto indeterminate = lmcas::subtract(infinity_copy.value(), infinity_copy.value(), context);
    REQUIRE(!indeterminate && indeterminate.error().code == lmcas::ErrorCode::Domain);
    auto inverse_square = lmcas::parse("x^-2", context);
    REQUIRE(inverse_square);
    auto definite = lmcas::integral(inverse_square.value(), {x.value(), one.value(), two.value()}, context);
    REQUIRE(definite && definite.value().binding_scope()->variable == "x");
    auto integral_record = lmcas::encode(definite.value(), context);
    REQUIRE(integral_record);
    auto integral_copy = lmcas::decode(integral_record.value(), context);
    REQUIRE(integral_copy && lmcas::same_structure(definite.value(), integral_copy.value()));
    auto integrated = lmcas::calculus::integrate(integral_copy.value(), context);
    auto half = lmcas::parse("1/2", context);
    REQUIRE(integrated && half && integrated.value().kind() == lmcas::semantics::ResultKind::Value);
    auto integral_equal = lmcas::numeric_equal(integrated.value().expression(), half.value(), context);
    REQUIRE(integral_equal && integral_equal.value());
    auto free_endpoint = lmcas::integral(x.value(), {x.value(), one.value(), x.value()}, context);
    REQUIRE(free_endpoint);
    auto endpoint_names = lmcas::free_variables(free_endpoint.value(), context);
    REQUIRE(endpoint_names && endpoint_names.value().size() == 1);
    REQUIRE(lmcas::same_structure(endpoint_names.value().front(), x.value()));
    auto combination = lmcas::numbers::combinations(lmcas::integer(60, context).value(),
        lmcas::integer(30, context).value(), context);
    auto expected_combination = lmcas::exact("118264581564861424", context);
    REQUIRE(combination && expected_combination);
    auto combination_equal = lmcas::numeric_equal(combination.value(), expected_combination.value(), context);
    REQUIRE(combination_equal && combination_equal.value());
    auto polynomial = lmcas::parse("(x+1)*(x-1)", context);
    REQUIRE(polynomial);
    auto expanded = lmcas::algebra::expand(polynomial.value(), context);
    auto expected_polynomial = lmcas::parse("x^2-1", context);
    REQUIRE(expanded && expected_polynomial);
    auto polynomial_equal = lmcas::semantics::equivalent(
        expanded.value().expression(), expected_polynomial.value(), context);
    REQUIRE(polynomial_equal && polynomial_equal.value().verdict() == lmcas::semantics::Verdict::Proven);
    auto derivative = lmcas::parse("derivative(\"real\",x,-1,abs(x))", context);
    REQUIRE(derivative && derivative.value().binding_scope()->domain == lmcas::BindingDomain::Real);
    auto differentiated = lmcas::calculus::differentiate(derivative.value(), context);
    REQUIRE(differentiated && differentiated.value().kind() == lmcas::semantics::ResultKind::Value);
    auto minus_one = lmcas::integer(-1, context);
    REQUIRE(minus_one);
    auto derivative_equal = lmcas::numeric_equal(differentiated.value().expression(), minus_one.value(), context);
    REQUIRE(derivative_equal && derivative_equal.value());
    auto default_complex = lmcas::calculus::differentiate(absolute.value(), x.value(), context);
    REQUIRE(!default_complex && default_complex.error().code == lmcas::ErrorCode::Domain);
    auto modulus = lmcas::exact("2305843009213693951", context);
    auto bound = lmcas::integer(1073741823, context);
    REQUIRE(modulus && bound);
    auto residue = lmcas::algebra::residue(bound.value(), modulus.value(), context);
    REQUIRE(residue);
    auto reconstructed = lmcas::algebra::reconstruct_rational(residue.value(), context);
    REQUIRE(reconstructed && reconstructed.value());
    auto reconstruction_equal = lmcas::numeric_equal(*reconstructed.value(), bound.value(), context);
    REQUIRE(reconstruction_equal && reconstruction_equal.value());
    auto row = lmcas::parse("matrix(1,2,approximate(3,15),1)", context);
    REQUIRE(row);
    auto reduced = lmcas::linear_algebra::rref(row.value(), context);
    REQUIRE(reduced && reduced.value());
    auto component = reduced.value()->child(1);
    auto expected_component = lmcas::exact("0.333333333333333", context);
    REQUIRE(component && expected_component && component.value().precision() == 15);
    auto component_equal = lmcas::numeric_equal(component.value(), expected_component.value(), context);
    REQUIRE(component_equal && component_equal.value());
    auto coefficient = lmcas::parse("matrix(1,1,approximate(3,15))", context);
    auto rhs = lmcas::parse("matrix(1,2,approximate(1,20),2)", context);
    REQUIRE(coefficient && rhs);
    auto solved = lmcas::linear_algebra::solve_left(coefficient.value(), rhs.value(), context);
    REQUIRE(solved && solved.value());
    auto solution_component = solved.value()->child(0);
    auto expected_solution = lmcas::exact("0.33333333333333333333", context);
    REQUIRE(solution_component && expected_solution && solution_component.value().precision() == 20);
    auto solution_equal = lmcas::numeric_equal(solution_component.value(), expected_solution.value(), context);
    REQUIRE(solution_equal && solution_equal.value());
    auto deferred_rounding = lmcas::parse("round_result(x/3,15)", context);
    REQUIRE(deferred_rounding && deferred_rounding.value().kind() == lmcas::ExpressionKind::RoundResult);
    auto rounded_record = lmcas::encode(deferred_rounding.value(), context);
    REQUIRE(rounded_record);
    auto rounded_copy = lmcas::decode(rounded_record.value(), context);
    REQUIRE(rounded_copy && lmcas::same_structure(deferred_rounding.value(), rounded_copy.value()));
    auto recurring = lmcas::numbers::parse_rational("1.2(34)", context);
    REQUIRE(recurring);
    auto recurring_text = lmcas::numbers::decimal_expansion(recurring.value(), context);
    REQUIRE(recurring_text && recurring_text.value() == "1.2(34)");
    auto ratio = lmcas::numbers::rational_parts(recurring.value(), context);
    auto expected_numerator = lmcas::integer(611, context);
    auto expected_denominator = lmcas::integer(495, context);
    REQUIRE(ratio && expected_numerator && expected_denominator);
    auto numerator_equal = lmcas::numeric_equal(ratio.value().numerator, expected_numerator.value(), context);
    auto denominator_equal = lmcas::numeric_equal(ratio.value().denominator, expected_denominator.value(), context);
    REQUIRE(numerator_equal && numerator_equal.value() && denominator_equal && denominator_equal.value());
    auto product_check = lmcas::linear_algebra::check_product(coefficient.value(), *solved.value(), rhs.value(), context);
    REQUIRE(product_check && product_check.value());
    REQUIRE(product_check.value()->zero_residual.verdict() == lmcas::semantics::Verdict::Disproven);
    REQUIRE(product_check.value()->exact_residual.precision() == 0);
    auto residual_component = product_check.value()->exact_residual.child(0);
    auto expected_residual = lmcas::exact("-1e-20", context);
    REQUIRE(residual_component && expected_residual);
    auto residual_equal = lmcas::numeric_equal(residual_component.value(), expected_residual.value(), context);
    REQUIRE(residual_equal && residual_equal.value());
    auto left_polynomial = lmcas::parse("(x-1)^2*(x+2)", context);
    auto right_polynomial = lmcas::parse("(x-1)^3*(x+3)", context);
    auto expected_gcd = lmcas::parse("(x-1)^2", context);
    REQUIRE(left_polynomial && right_polynomial && expected_gcd);
    auto common_polynomial = lmcas::algebra::gcd(left_polynomial.value(), right_polynomial.value(), x.value(),
                                               lmcas::algebra::CoefficientDomain::Rational, context);
    REQUIRE(common_polynomial && common_polynomial.value() && common_polynomial.value()->conditions.empty());
    auto gcd_equal = lmcas::semantics::equivalent(common_polynomial.value()->expression, expected_gcd.value(), context);
    REQUIRE(gcd_equal && gcd_equal.value().verdict() == lmcas::semantics::Verdict::Proven);
    auto finite_input = lmcas::parse("x^2-1", context);
    REQUIRE(finite_input);
    auto finite_factors = lmcas::algebra::berlekamp_factor(finite_input.value(), x.value(), 3, context);
    REQUIRE(finite_factors && finite_factors.value() && finite_factors.value()->factors.size() == 2);
    auto lifted_factors = lmcas::algebra::hensel_lift(finite_input.value(), finite_factors.value()->factors,
                                                    x.value(), 3, std::nullopt, context);
    REQUIRE(lifted_factors && lifted_factors.value());
    auto recombined_factors = lmcas::algebra::zassenhaus_combine(finite_input.value(), *lifted_factors.value(), x.value(), context);
    REQUIRE(recombined_factors && recombined_factors.value());
    REQUIRE(recombined_factors.value()->completeness == lmcas::algebra::FactorizationCompleteness::Complete);
    REQUIRE(recombined_factors.value()->factorization.factors.size() == 2);
    auto reconstructed_product = lmcas::multiply(recombined_factors.value()->factorization.coefficient,
                                                 recombined_factors.value()->remaining_cofactor, context);
    REQUIRE(reconstructed_product);
    for (const auto &factor : recombined_factors.value()->factorization.factors) {
        auto exponent = lmcas::numbers::from_unsigned(factor.multiplicity, context);
        REQUIRE(exponent);
        auto powered = lmcas::power(factor.expression, exponent.value(), context);
        REQUIRE(powered);
        reconstructed_product = lmcas::multiply(reconstructed_product.value(), powered.value(), context);
        REQUIRE(reconstructed_product);
    }
    auto factor_difference = lmcas::subtract(reconstructed_product.value(), finite_input.value(), context);
    REQUIRE(factor_difference);
    auto factor_coefficients = lmcas::algebra::coefficients(factor_difference.value(), x.value(),
                                                           lmcas::algebra::CoefficientDomain::Rational, context);
    REQUIRE(factor_coefficients && factor_coefficients.value() && factor_coefficients.value()->coefficients.empty());
    auto ideal_y = lmcas::symbol("y", context);
    auto ideal_relation = lmcas::parse("y-x", context);
    REQUIRE(ideal_y && ideal_relation);
    auto ideal = lmcas::algebra::groebner_basis({finite_input.value(), ideal_relation.value()},
        {x.value(), ideal_y.value()}, lmcas::algebra::MonomialOrder::GradedReverseLex, context);
    REQUIRE(ideal && ideal.value());
    auto lex_basis = lmcas::algebra::fglm_convert(*ideal.value(), lmcas::algebra::MonomialOrder::Lex, context);
    REQUIRE(lex_basis && lex_basis.value().order() == lmcas::algebra::MonomialOrder::Lex);
    REQUIRE(lex_basis.value().variables().size() == 2 && !lex_basis.value().polynomials().empty());
    auto quotient_dimension = lmcas::algebra::quotient_dimension(lex_basis.value(), context);
    REQUIRE(quotient_dimension);
    const auto *finite_dimension = std::get_if<lmcas::algebra::FiniteQuotientDimension>(&quotient_dimension.value());
    auto dimension_two = lmcas::integer(2, context);
    REQUIRE(finite_dimension && dimension_two);
    auto dimension_equal = lmcas::numeric_equal(finite_dimension->value, dimension_two.value(), context);
    REQUIRE(dimension_equal && dimension_equal.value());
    auto ideal_member = lmcas::algebra::ideal_membership(ideal_relation.value(), lex_basis.value(), context);
    REQUIRE(ideal_member && ideal_member.value() && ideal_member.value()->verdict() == lmcas::semantics::Verdict::Proven);
    auto decomposition_input = lmcas::parse("matrix(2,2,0,3,4,0)", context);
    REQUIRE(decomposition_input);
    auto decomposition = lmcas::linear_algebra::lu(decomposition_input.value(), context);
    REQUIRE(decomposition && decomposition.value());
    auto permuted = lmcas::linear_algebra::multiply(decomposition.value()->permutation, decomposition_input.value(), context);
    REQUIRE(permuted && permuted.value());
    auto lu_certificate = lmcas::linear_algebra::check_product(decomposition.value()->lower, decomposition.value()->upper,
                                                             *permuted.value(), context);
    REQUIRE(lu_certificate && lu_certificate.value() && lu_certificate.value()->zero_residual.verdict() == lmcas::semantics::Verdict::Proven);
    auto matrix_norm = lmcas::linear_algebra::norm(decomposition_input.value(), lmcas::linear_algebra::Norm::Frobenius, context);
    auto norm_five = lmcas::integer(5, context);
    REQUIRE(matrix_norm && matrix_norm.value() && norm_five);
    auto norm_equal = lmcas::numeric_equal(*matrix_norm.value(), norm_five.value(), context);
    REQUIRE(norm_equal && norm_equal.value());
    const std::vector<lmcas::Expression> mv_variables{x.value(), ideal_y.value()};
    auto mv_input = lmcas::parse("-3/2*(x^2-y^2)", context);
    auto mv_divisor = lmcas::parse("x+y", context);
    REQUIRE(mv_input && mv_divisor);
    auto mv_canonical = lmcas::algebra::multivariate_polynomial(mv_input.value(), mv_variables,
        lmcas::algebra::MonomialOrder::Lex, context);
    REQUIRE(mv_canonical && mv_canonical.value());
    auto mv_quotient = lmcas::algebra::divide_exact(*mv_canonical.value(), mv_divisor.value(), mv_variables,
        lmcas::algebra::MonomialOrder::Lex, context);
    REQUIRE(mv_quotient && mv_quotient.value());
    auto mv_replacement = lmcas::rule(ideal_y.value(), dimension_two.value(), context);
    REQUIRE(mv_replacement);
    auto mv_evaluated = lmcas::algebra::multivariate_evaluate(*mv_quotient.value(), {mv_replacement.value()}, mv_variables,
        lmcas::algebra::MonomialOrder::Lex, context);
    REQUIRE(mv_evaluated && mv_evaluated.value());
    auto mv_projection = lmcas::algebra::to_univariate(mv_evaluated.value()->expression,
        mv_evaluated.value()->variables, context);
    REQUIRE(mv_projection && mv_projection.value() && mv_projection.value()->variable);
    REQUIRE(lmcas::same_structure(*mv_projection.value()->variable, x.value()));
    REQUIRE(mv_projection.value()->coefficients.size() == 2);
    const char *mv_expected[] = {"3", "-3/2"};
    for (std::size_t i = 0; i < 2; ++i) {
        auto mv_coefficient = lmcas::parse(mv_expected[i], context);
        REQUIRE(mv_coefficient);
        auto mv_equal = lmcas::numeric_equal(mv_projection.value()->coefficients[i], mv_coefficient.value(), context);
        REQUIRE(mv_equal && mv_equal.value());
    }
    auto orthogonal_input = lmcas::parse("matrix(3,2,1,1,1,0,0,1)", context);
    auto orthogonal_identity = lmcas::parse("matrix(2,2,1,0,0,1)", context);
    REQUIRE(orthogonal_input && orthogonal_identity);
    auto orthogonal_factors = lmcas::linear_algebra::qr(orthogonal_input.value(), context);
    REQUIRE(orthogonal_factors && orthogonal_factors.value());
    auto orthogonal_reconstruction = lmcas::linear_algebra::check_product(orthogonal_factors.value()->orthogonal,
        orthogonal_factors.value()->upper, orthogonal_input.value(), context);
    REQUIRE(orthogonal_reconstruction && orthogonal_reconstruction.value());
    REQUIRE(orthogonal_reconstruction.value()->zero_residual.verdict() == lmcas::semantics::Verdict::Proven);
    auto orthogonal_transpose = lmcas::linear_algebra::transpose(orthogonal_factors.value()->orthogonal, context);
    REQUIRE(orthogonal_transpose);
    auto orthogonal_certificate = lmcas::linear_algebra::check_product(orthogonal_transpose.value(),
        orthogonal_factors.value()->orthogonal, orthogonal_identity.value(), context);
    REQUIRE(orthogonal_certificate && orthogonal_certificate.value());
    REQUIRE(orthogonal_certificate.value()->zero_residual.verdict() == lmcas::semantics::Verdict::Proven);
    auto positive_input = lmcas::parse("matrix(2,2,2,1,1,2)", context);
    REQUIRE(positive_input);
    auto positive_factor = lmcas::linear_algebra::cholesky(positive_input.value(), context);
    REQUIRE(positive_factor && positive_factor.value());
    auto positive_transpose = lmcas::linear_algebra::transpose(*positive_factor.value(), context);
    REQUIRE(positive_transpose);
    auto positive_certificate = lmcas::linear_algebra::check_product(*positive_factor.value(),
        positive_transpose.value(), positive_input.value(), context);
    REQUIRE(positive_certificate && positive_certificate.value());
    REQUIRE(positive_certificate.value()->zero_residual.verdict() == lmcas::semantics::Verdict::Proven);
    auto recursive_left = lmcas::parse("6*(x+y)^2*(x+1)", context);
    auto recursive_right = lmcas::parse("9*(x+y)*(y+1)", context);
    auto recursive_expected = lmcas::parse("3*(x+y)", context);
    REQUIRE(recursive_left && recursive_right && recursive_expected);
    auto recursive_gcd = lmcas::algebra::multivariate_gcd(recursive_left.value(), recursive_right.value(),
        mv_variables, lmcas::algebra::MonomialOrder::Lex, context);
    REQUIRE(recursive_gcd && recursive_gcd.value());
    auto recursive_equal = lmcas::semantics::equivalent(*recursive_gcd.value(), recursive_expected.value(), context);
    REQUIRE(recursive_equal && recursive_equal.value().verdict() == lmcas::semantics::Verdict::Proven);
    auto repeated_input = lmcas::parse("-6*(y+1)*(x+1)^2", context);
    REQUIRE(repeated_input);
    auto square_free = lmcas::algebra::multivariate_square_free_decompose(repeated_input.value(), x.value(), mv_variables, context);
    REQUIRE(square_free && square_free.value());
    auto square_free_product = square_free.value()->coefficient;
    for (std::size_t i = 0; i < square_free.value()->components.size(); ++i) {
        auto exponent = lmcas::numbers::from_unsigned(i + 1, context);
        REQUIRE(exponent);
        auto component = lmcas::power(square_free.value()->components[i], exponent.value(), context);
        REQUIRE(component);
        auto product = lmcas::multiply(square_free_product, component.value(), context);
        REQUIRE(product);
        square_free_product = std::move(product).value();
    }
    auto square_free_equal = lmcas::semantics::equivalent(square_free_product, repeated_input.value(), context);
    REQUIRE(square_free_equal && square_free_equal.value().verdict() == lmcas::semantics::Verdict::Proven);
    auto atom_input = lmcas::parse("x+sin(x)", context);
    REQUIRE(atom_input);
    auto atoms = lmcas::algebra::algebraize({atom_input.value()}, {x.value()},
        lmcas::algebra::AlgebraizationPolicy::PolynomialAtoms, context);
    REQUIRE(atoms && atoms.value());
    auto atom_polynomial = lmcas::algebra::multivariate_polynomial(atoms.value()->expressions[0],
        atoms.value()->variables, lmcas::algebra::MonomialOrder::Lex, context);
    REQUIRE(atom_polynomial && atom_polynomial.value());
    auto atom_restored = lmcas::substitute(atoms.value()->expressions[0], atoms.value()->restoration, context);
    REQUIRE(atom_restored && lmcas::same_structure(atom_restored.value(), atom_input.value()));
    auto diagonal_input = lmcas::parse("matrix(3,2,-3,0,0,2,0,0)", context);
    REQUIRE(diagonal_input);
    auto singular_factors = lmcas::decomposition::svd(diagonal_input.value(), 100, 100, context);
    REQUIRE(singular_factors);
    const auto &values = singular_factors.value().singular_values;
    REQUIRE(values.child_count() == 2);
    auto first_singular = values.child(0);
    auto second_singular = values.child(1);
    auto padding = lmcas::integer(0, context);
    REQUIRE(first_singular && second_singular && padding);
    auto singular = lmcas::matrix(3, 2, {first_singular.value(), padding.value(),
        padding.value(), second_singular.value(), padding.value(), padding.value()}, context);
    REQUIRE(singular);
    auto singular_product = lmcas::linear_algebra::multiply(singular_factors.value().left, singular.value(), context);
    REQUIRE(singular_product && singular_product.value());
    auto singular_certificate = lmcas::linear_algebra::check_product(*singular_product.value(),
        singular_factors.value().right_transpose, diagonal_input.value(), context);
    REQUIRE(singular_certificate && singular_certificate.value());
    REQUIRE(singular_certificate.value()->zero_residual.verdict() == lmcas::semantics::Verdict::Proven);
    auto classification = lmcas::linear_algebra::classify_quadratic_form(positive_input.value(), context);
    REQUIRE(classification && classification.value() == lmcas::linear_algebra::QuadraticClassification::PositiveDefinite);
    {
        lmcas::Context certified;
        auto variable = lmcas::parse("x", certified), lifting_variable = lmcas::parse("y", certified);
        auto zero = lmcas::parse("0", certified), one = lmcas::parse("1", certified);
        auto polynomial = lmcas::parse("-3/2*(x-1)^2*(2*x+3)", certified);
        REQUIRE(variable && lifting_variable && zero && one && polynomial);
        auto factors = lmcas::algebra::factor_polynomial(polynomial.value(), variable.value(), certified);
        REQUIRE(factors && factors.value());
        REQUIRE(factors.value()->completeness == lmcas::algebra::FactorizationCompleteness::Complete);
        auto reconstruction = factors.value()->factorization.coefficient;
        for (const auto &factor : factors.value()->factorization.factors) {
            auto exponent = lmcas::numbers::from_unsigned(factor.multiplicity, certified);
            REQUIRE(exponent);
            auto term = lmcas::power(factor.expression, exponent.value(), certified);
            REQUIRE(term);
            auto product = lmcas::multiply(reconstruction, term.value(), certified);
            REQUIRE(product);
            reconstruction = std::move(product).value();
        }
        auto factored_identity = lmcas::semantics::equivalent(reconstruction, polynomial.value(), certified);
        REQUIRE(factored_identity && factored_identity.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto target = lmcas::parse("(x+y)*(x+1+y)", certified), seed = lmcas::parse("x+1", certified);
        REQUIRE(target && seed);
        const std::vector<lmcas::Expression> ring{variable.value(), lifting_variable.value()};
        auto lifted = lmcas::algebra::factor_multivariate(target.value(), ring,
            lmcas::algebra::MonomialOrder::Lex, certified);
        REQUIRE(lifted && lifted.value() &&
            lifted.value()->completeness == lmcas::algebra::FactorizationCompleteness::Complete);
        const auto &pair = lifted.value()->factors;
        REQUIRE(pair.size() == 2);
        auto lifted_product = lmcas::multiply(pair[0].expression, pair[1].expression, certified);
        REQUIRE(lifted_product);
        auto lifted_identity = lmcas::semantics::equivalent(lifted_product.value(), target.value(), certified);
        REQUIRE(lifted_identity && lifted_identity.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto specialize = lmcas::rule(lifting_variable.value(), zero.value(), certified);
        REQUIRE(specialize);
        auto first = lmcas::substitute(pair[0].expression, specialize.value(), certified);
        auto second = lmcas::substitute(pair[1].expression, specialize.value(), certified);
        REQUIRE(first && second);
        for (auto *factor : {&first, &second}) {
            auto reduced = lmcas::semantics::simplify(factor->value(), certified);
            REQUIRE(reduced && reduced.value().kind() == lmcas::semantics::ResultKind::Value);
            factor->value() = reduced.value().expression();
        }
        if (lmcas::same_structure(second.value(), variable.value())) std::swap(first, second);
        REQUIRE(lmcas::same_structure(first.value(), variable.value()));
        auto seed_identity = lmcas::semantics::equivalent(second.value(), seed.value(), certified);
        REQUIRE(seed_identity && seed_identity.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto basis = lmcas::algebra::groebner_basis({first.value(), second.value()}, ring,
            lmcas::algebra::MonomialOrder::Lex, certified);
        REQUIRE(basis && basis.value());
        auto unit = lmcas::algebra::ideal_membership(one.value(), *basis.value(), certified);
        REQUIRE(unit && unit.value() && unit.value()->verdict() == lmcas::semantics::Verdict::Proven);
        auto difference = lmcas::subtract(second.value(), first.value(), certified);
        REQUIRE(difference);
        auto combination_identity = lmcas::semantics::equivalent(difference.value(), one.value(), certified);
        REQUIRE(combination_identity && combination_identity.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto defining = lmcas::parse("x^2-2", certified);
        REQUIRE(defining);
        auto root = lmcas::algebra::algebraic_root(defining.value(), variable.value(), 1, certified);
        REQUIRE(root && root.value());
        auto rounded = lmcas::approximate(*root.value(), 100, certified);
        auto reference = lmcas::parse("approximate(sqrt(2),100)", certified);
        REQUIRE(rounded && reference && rounded.value().precision() == 100);
        auto numeric_identity = lmcas::numeric_equal(rounded.value(), reference.value(), certified);
        REQUIRE(numeric_identity && numeric_identity.value());
        auto encoded_root = lmcas::encode(*root.value(), certified);
        REQUIRE(encoded_root);
        auto decoded_root = lmcas::decode(encoded_root.value(), certified);
        REQUIRE(decoded_root && lmcas::same_structure(decoded_root.value(), *root.value()));
        auto complex_root = lmcas::parse("approximate(algebraic_root(x,1,x^3-1),15)", certified);
        auto complex_reference = lmcas::parse("complex(-0.5,-0.866025403784439)", certified);
        REQUIRE(complex_root && complex_reference);
        auto complex_identity = lmcas::numeric_equal(complex_root.value(), complex_reference.value(), certified);
        REQUIRE(complex_identity && complex_identity.value());
    }
    {
        lmcas::Context tasks;
        auto variable = lmcas::symbol("x", tasks), second = lmcas::symbol("y", tasks);
        auto input = lmcas::parse("(x^2+1)^2*(x-1/3)", tasks);
        REQUIRE(variable && second && input);
        auto solutions = lmcas::solve::polynomial(input.value(), variable.value(),
            lmcas::solve::RootDomain::Complex, tasks);
        REQUIRE(solutions && solutions.value());
        const auto *finite = std::get_if<lmcas::solve::FinitePolynomialSolutions>(&*solutions.value());
        REQUIRE(finite && finite->roots.size() == 3);
        std::vector<lmcas::Expression> values;
        std::size_t multiplicity = 0;
        for (const auto &root : finite->roots) {
            values.push_back(root.value);
            multiplicity += root.multiplicity;
        }
        REQUIRE(multiplicity == 5);
        auto collection = lmcas::collections::finite_set(std::move(values), tasks);
        auto expected = lmcas::parse("finite_set(1/3,complex(0,1),complex(0,-1))", tasks);
        REQUIRE(collection && expected && lmcas::same_structure(collection.value(), expected.value()));
        auto bytes = lmcas::encode(collection.value(), tasks);
        REQUIRE(bytes);
        auto decoded = lmcas::decode(bytes.value(), tasks);
        REQUIRE(decoded && lmcas::same_structure(collection.value(), decoded.value()));
        auto positive = lmcas::parse("complex(0,1)", tasks);
        REQUIRE(positive);
        auto member = lmcas::collections::contains(decoded.value(), positive.value(), tasks);
        REQUIRE(member && member.value());
        auto real_solutions = lmcas::solve::polynomial(input.value(), variable.value(),
            lmcas::solve::RootDomain::Real, tasks);
        REQUIRE(real_solutions && real_solutions.value());
        const auto *real = std::get_if<lmcas::solve::FinitePolynomialSolutions>(&*real_solutions.value());
        REQUIRE(real && real->roots.size() == 1 && real->roots.front().multiplicity == 1);
        auto polynomial = lmcas::parse("-7/9*(x+y+1)^2*(x-y+2)", tasks);
        REQUIRE(polynomial);
        const std::vector<lmcas::Expression> variables{variable.value(), second.value()};
        auto factors = lmcas::algebra::factor_multivariate(polynomial.value(), variables,
            lmcas::algebra::MonomialOrder::Lex, tasks);
        REQUIRE(factors && factors.value() &&
            factors.value()->completeness == lmcas::algebra::FactorizationCompleteness::Complete);
        auto reconstructed = lmcas::multiply(factors.value()->coefficient, factors.value()->remaining_cofactor, tasks);
        REQUIRE(reconstructed);
        for (const auto &factor : factors.value()->factors) {
            auto powered = lmcas::power(factor.expression, factor.multiplicity, tasks);
            REQUIRE(powered);
            reconstructed = lmcas::multiply(reconstructed.value(), powered.value(), tasks);
            REQUIRE(reconstructed);
        }
        auto difference = lmcas::subtract(reconstructed.value(), polynomial.value(), tasks);
        REQUIRE(difference);
        auto residual = lmcas::algebra::multivariate_terms(difference.value(), variables,
            lmcas::algebra::MonomialOrder::Lex, tasks);
        REQUIRE(residual && residual.value() && residual.value()->empty());
    }
    {
        lmcas::Context intervals;
        auto variable = lmcas::symbol("x", intervals);
        auto input = lmcas::parse("(x^2-2)/(x-1)^2", intervals);
        REQUIRE(variable && input);
        auto solution = lmcas::solve::rational_inequality(input.value(), variable.value(),
            lmcas::solve::InequalityRelation::LessEqual, intervals);
        REQUIRE(solution && solution.value() && solution.value()->intervals.child_count() == 2);
        auto encoded = lmcas::encode(solution.value()->intervals, intervals);
        REQUIRE(encoded);
        auto restored = lmcas::decode(encoded.value(), intervals);
        REQUIRE(restored && lmcas::same_structure(restored.value(), solution.value()->intervals));
        auto point = lmcas::parse("sqrt(2)", intervals), hole = lmcas::integer(1, intervals);
        REQUIRE(point && hole);
        auto included = lmcas::sets::contains(restored.value(), point.value(), intervals);
        auto excluded = lmcas::sets::contains(restored.value(), hole.value(), intervals);
        REQUIRE(included && included.value().verdict() == lmcas::semantics::Verdict::Proven);
        REQUIRE(excluded && excluded.value().verdict() == lmcas::semantics::Verdict::Disproven);
        auto complement = lmcas::sets::complement(restored.value(), intervals);
        REQUIRE(complement && complement.value());
        auto whole = lmcas::sets::unite(restored.value(), *complement.value(), intervals);
        REQUIRE(whole && whole.value());
        auto line = lmcas::sets::is_entire_line(*whole.value(), intervals);
        REQUIRE(line && line.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto disjoint = lmcas::sets::intersect(restored.value(), *complement.value(), intervals);
        REQUIRE(disjoint && disjoint.value());
        auto empty = lmcas::sets::is_empty(*disjoint.value(), intervals);
        REQUIRE(empty && empty.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto conjunction = lmcas::solve::inequalities({
            {input.value(), lmcas::solve::InequalityRelation::LessEqual},
            {variable.value(), lmcas::solve::InequalityRelation::Greater}}, variable.value(), intervals);
        REQUIRE(conjunction && conjunction.value());
        auto subset = lmcas::sets::subset(conjunction.value()->intervals, restored.value(), intervals);
        REQUIRE(subset && subset.value().verdict() == lmcas::semantics::Verdict::Proven);
    }
    {
        lmcas::Context domains;
        auto rational_domain = lmcas::sets::number_domain(lmcas::NumberDomain::Rationals, domains);
        auto complex_domain = lmcas::sets::number_domain(lmcas::NumberDomain::Complexes, domains);
        auto rational_root = lmcas::parse("algebraic_root(t,0,3*t-1)", domains);
        auto irrational_root = lmcas::parse("sqrt(2)", domains);
        REQUIRE(rational_domain && complex_domain && rational_root && irrational_root);
        auto rational = lmcas::sets::contains(rational_domain.value(), rational_root.value(), domains);
        auto irrational = lmcas::sets::contains(rational_domain.value(), irrational_root.value(), domains);
        REQUIRE(rational && rational.value().verdict() == lmcas::semantics::Verdict::Proven);
        REQUIRE(irrational && irrational.value().verdict() == lmcas::semantics::Verdict::Disproven);
        auto bytes = lmcas::encode(rational_domain.value(), domains);
        REQUIRE(bytes);
        auto restored = lmcas::decode(bytes.value(), domains);
        REQUIRE(restored && restored.value().number_domain() == lmcas::NumberDomain::Rationals);
        auto symbol = lmcas::symbol("a", domains), variable = lmcas::symbol("x", domains);
        REQUIRE(symbol && variable);
        auto symbol_domain = lmcas::sets::contains(complex_domain.value(), symbol.value(), domains);
        REQUIRE(symbol_domain && symbol_domain.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto expression = lmcas::parse("a*x^2", domains);
        REQUIRE(expression);
        auto cases = lmcas::solve::parametric_inequality(expression.value(), variable.value(), {symbol.value()},
            lmcas::solve::InequalityRelation::Greater, domains);
        REQUIRE(cases && cases.value());
        for (int coefficient : {-2, 0, 2}) {
            auto value = lmcas::integer(coefficient, domains);
            REQUIRE(value);
            auto replacement = lmcas::rule(symbol.value(), value.value(), domains);
            REQUIRE(replacement);
            unsigned active = 0;
            for (const auto &branch : *cases.value()) {
                bool matches = true;
                for (const auto &condition : branch.conditions) {
                    auto subject = lmcas::substitute(condition.subject, replacement.value(), domains);
                    REQUIRE(subject);
                    auto proof = lmcas::semantics::query(subject.value(), condition.property, domains);
                    REQUIRE(proof && proof.value().verdict() != lmcas::semantics::Verdict::Undetermined);
                    matches = matches && ((proof.value().verdict() == lmcas::semantics::Verdict::Proven) == condition.truth);
                }
                if (!matches) continue;
                ++active;
                auto specialized = lmcas::substitute(branch.intervals, replacement.value(), domains);
                REQUIRE(specialized);
                for (int x : {-1, 0, 1}) {
                    auto point = lmcas::integer(x, domains);
                    REQUIRE(point);
                    auto membership = lmcas::sets::contains(specialized.value(), point.value(), domains);
                    REQUIRE(membership && membership.value().verdict() ==
                        (coefficient * x * x > 0 ? lmcas::semantics::Verdict::Proven : lmcas::semantics::Verdict::Disproven));
                }
            }
            REQUIRE(active == 1);
        }
    }
    {
        lmcas::Context spectral_context;
        auto source = lmcas::parse("matrix(2,2,2,-3/2,0,2)", spectral_context);
        REQUIRE(source);
        auto spectrum = lmcas::linear_algebra::eigenvalues(source.value(), spectral_context);
        auto spaces = lmcas::linear_algebra::eigenspaces(source.value(), spectral_context);
        auto jordan = lmcas::linear_algebra::jordan(source.value(), spectral_context);
        REQUIRE(spectrum && spectrum.value() && spaces && spaces.value() && jordan && jordan.value());
        REQUIRE(spectrum.value()->child_count() == 2 && spaces.value()->size() == 1);
        REQUIRE(spaces.value()->front().algebraic_multiplicity == 2);
        REQUIRE(spaces.value()->front().basis.shape() &&
            spaces.value()->front().basis.shape()->rows == 2 && spaces.value()->front().basis.shape()->cols == 1);
        auto rank = lmcas::linear_algebra::rank(jordan.value()->basis, spectral_context);
        REQUIRE(rank && rank.value() && *rank.value() == 2);
        auto image = lmcas::linear_algebra::multiply(jordan.value()->basis, jordan.value()->form, spectral_context);
        REQUIRE(image && image.value());
        auto residual = lmcas::linear_algebra::check_product(
            source.value(), jordan.value()->basis, *image.value(), spectral_context);
        REQUIRE(residual && residual.value() &&
                residual.value()->zero_residual.verdict() == lmcas::semantics::Verdict::Proven);
        auto zero = lmcas::parse("matrix(2,2,0,0,0,0)", spectral_context);
        auto identity = lmcas::parse("matrix(2,2,1,0,0,1)", spectral_context);
        REQUIRE(zero && identity);
        auto exp_entries = lmcas::parse("vector(exp(0),exp(0))", spectral_context);
        auto log_entries = lmcas::parse("vector(ln(1),ln(1))", spectral_context);
        REQUIRE(exp_entries && log_entries);
        auto exponential = lmcas::linear_algebra::diagonal(exp_entries.value(), spectral_context);
        auto logarithm = lmcas::linear_algebra::diagonal(log_entries.value(), spectral_context);
        REQUIRE(exponential && logarithm);
        auto exp_value = lmcas::semantics::simplify(exponential.value(), spectral_context);
        auto log_value = lmcas::semantics::simplify(logarithm.value(), spectral_context);
        REQUIRE(exp_value && lmcas::same_structure(exp_value.value().expression(), identity.value()));
        REQUIRE(log_value && lmcas::same_structure(log_value.value().expression(), zero.value()));
    }
    {
        lmcas::Context differential_context;
        auto x = lmcas::symbol("x", differential_context), y = lmcas::symbol("y", differential_context);
        auto circle = lmcas::parse("x^2+y^2-25", differential_context);
        auto three = lmcas::integer(3, differential_context), four = lmcas::integer(4, differential_context);
        REQUIRE(x && y && circle && three && four);
        auto slope = lmcas::calculus::implicit_differentiate(circle.value(), x.value(), y.value(), differential_context);
        REQUIRE(slope && slope.value() && slope.value()->kind() == lmcas::semantics::ResultKind::Conditional);
        auto x_rule = lmcas::rule(x.value(), three.value(), differential_context);
        auto y_rule = lmcas::rule(y.value(), four.value(), differential_context);
        REQUIRE(x_rule && y_rule);
        const std::vector<lmcas::Rule> point{x_rule.value(), y_rule.value()};
        auto actual = lmcas::substitute(slope.value()->expression(), point, differential_context);
        auto expected = lmcas::parse("-3/4", differential_context);
        REQUIRE(actual && expected);
        auto agreement = lmcas::semantics::equivalent(actual.value(), expected.value(), differential_context);
        REQUIRE(agreement && agreement.value().verdict() == lmcas::semantics::Verdict::Proven);
        for (const auto &condition : slope.value()->conditions()) {
            auto subject = lmcas::substitute(condition.subject, point, differential_context);
            REQUIRE(subject);
            auto simplified = lmcas::semantics::simplify(subject.value(), differential_context);
            REQUIRE(simplified);
            auto proof = lmcas::semantics::query(simplified.value().expression(), condition.property, differential_context);
            REQUIRE(proof && proof.value().verdict() == (condition.truth ? lmcas::semantics::Verdict::Proven :
                                                                          lmcas::semantics::Verdict::Disproven));
        }
        auto total = lmcas::calculus::total_differential(circle.value(), {y.value(), x.value()}, differential_context);
        REQUIRE(total && total.value().kind() == lmcas::semantics::ResultKind::Value);
        REQUIRE(total.value().expression().child_count() == 2);
        for (std::size_t i = 0; i < 2; ++i) {
            auto coefficient = total.value().expression().child(i);
            REQUIRE(coefficient);
            auto specialized = lmcas::substitute(coefficient.value(), point, differential_context);
            auto expected_coefficient = lmcas::integer(i == 0 ? 8 : 6, differential_context);
            REQUIRE(specialized && expected_coefficient);
            auto equal = lmcas::semantics::equivalent(specialized.value(), expected_coefficient.value(), differential_context);
            REQUIRE(equal && equal.value().verdict() == lmcas::semantics::Verdict::Proven);
        }
    }
    {
        lmcas::Context inverse_context;
        auto x = lmcas::symbol("x", inverse_context);
        auto cube = lmcas::parse("x^3", inverse_context), eight = lmcas::integer(8, inverse_context);
        REQUIRE(x && cube && eight);
        auto preimages = lmcas::calculus::preimages(cube.value(), x.value(), eight.value(), lmcas::solve::RootDomain::Real, inverse_context);
        REQUIRE(preimages && preimages.value());
        const auto *roots = std::get_if<lmcas::solve::FinitePolynomialSolutions>(&*preimages.value());
        REQUIRE(roots && roots->roots.size() == 1 && roots->roots[0].multiplicity == 1);
        auto inverse = lmcas::calculus::inverse_derivative(cube.value(), x.value(), eight.value(), inverse_context);
        auto expected = lmcas::parse("1/12", inverse_context);
        REQUIRE(inverse && inverse.value() && expected);
        auto proof = lmcas::semantics::equivalent(inverse.value()->expression(), expected.value(), inverse_context);
        REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto cancellation = lmcas::parse("exp(1)-2.718281828459045", inverse_context);
        auto reference = lmcas::parse("0.0000000000000002353602874713526624977572470936999595749669676277240766303535475945713821785251664274274663919320030599218174135966290435729003343", inverse_context);
        REQUIRE(cancellation && reference);
        auto rounded = lmcas::round_result(cancellation.value(), 100, inverse_context);
        auto expected_rounding = lmcas::approximate(reference.value(), 100, inverse_context);
        REQUIRE(rounded && expected_rounding && rounded.value().precision() == 100);
        auto agreement = lmcas::numeric_equal(rounded.value(), expected_rounding.value(), inverse_context);
        REQUIRE(agreement && agreement.value());
    }
    {
        lmcas::Context limits;
        auto x = lmcas::symbol("x", limits), zero = lmcas::integer(0, limits);
        auto body = lmcas::parse("(sin(x)-x)/x^3", limits);
        REQUIRE(x && zero && body);
        auto request = lmcas::limit(body.value(),
            {x.value(), zero.value(), lmcas::BindingDomain::Real, lmcas::LimitDirection::Both}, limits);
        REQUIRE(request && request.value().limit_direction() == lmcas::LimitDirection::Both);
        auto encoded = lmcas::encode(request.value(), limits);
        REQUIRE(encoded);
        auto restored = lmcas::decode(encoded.value(), limits);
        REQUIRE(restored && lmcas::same_structure(request.value(), restored.value()));
        auto answer = lmcas::calculus::limit(restored.value(), limits);
        REQUIRE(answer);
        const auto *finite = std::get_if<lmcas::semantics::Result>(&answer.value());
        REQUIRE(finite && finite->kind() == lmcas::semantics::ResultKind::Value);
        auto expected = lmcas::parse("-1/6", limits);
        REQUIRE(expected);
        auto agreement = lmcas::numeric_equal(finite->expression(), expected.value(), limits);
        REQUIRE(agreement && agreement.value());
        auto oscillatory = lmcas::parse("limit(\"real\",\"both\",x,infinity(1),sin(x))", limits);
        REQUIRE(oscillatory);
        auto nonexistent = lmcas::calculus::limit(oscillatory.value(), limits);
        REQUIRE(nonexistent && std::holds_alternative<lmcas::calculus::LimitDoesNotExist>(nonexistent.value()));
        auto matrix = lmcas::parse("matrix(2,2,1,0,0,approximate(1e-200,15))", limits);
        REQUIRE(matrix);
        auto inverse = lmcas::linear_algebra::inverse(matrix.value(), limits);
        REQUIRE(inverse && inverse.value());
        auto norm = lmcas::linear_algebra::norm(matrix.value(), lmcas::linear_algebra::Norm::One, limits);
        auto inverse_norm = lmcas::linear_algebra::norm(*inverse.value(), lmcas::linear_algebra::Norm::One, limits);
        REQUIRE(norm && norm.value() && inverse_norm && inverse_norm.value());
        auto condition = lmcas::multiply(*norm.value(), *inverse_norm.value(), limits);
        auto rank = lmcas::linear_algebra::rank(matrix.value(), limits);
        REQUIRE(condition && rank && rank.value() && *rank.value() == 2);
        auto magnitude = lmcas::parse("1e200", limits);
        REQUIRE(magnitude && condition.value().precision() == 15);
        auto equal = lmcas::numeric_equal(condition.value(), magnitude.value(), limits);
        REQUIRE(equal && equal.value());
    }
    {
        lmcas::Context fields;
        auto x = lmcas::symbol("x", fields), y = lmcas::symbol("y", fields);
        auto source = lmcas::parse("vector(x^2+y,x*y,y^3)", fields);
        REQUIRE(x && y && source);
        auto jacobian = lmcas::calculus::jacobian(source.value(), {y.value(), x.value()}, fields);
        REQUIRE(jacobian && jacobian.value().kind() == lmcas::semantics::ResultKind::Value);
        const auto matrix = jacobian.value().expression();
        REQUIRE(matrix.shape() && matrix.shape()->kind == lmcas::ShapeKind::Matrix &&
            matrix.shape()->rows == 3 && matrix.shape()->cols == 2);
        auto three = lmcas::integer(3, fields), four = lmcas::integer(4, fields);
        REQUIRE(three && four);
        auto x_rule = lmcas::rule(x.value(), three.value(), fields);
        auto y_rule = lmcas::rule(y.value(), four.value(), fields);
        REQUIRE(x_rule && y_rule);
        const std::vector<lmcas::Rule> point{x_rule.value(), y_rule.value()};
        const int expected[]{1, 6, 3, 4, 48, 0};
        for (std::size_t i = 0; i < 6; ++i) {
            auto entry = matrix.child(i);
            REQUIRE(entry);
            auto specialized = lmcas::substitute(entry.value(), point, fields);
            auto reference = lmcas::integer(expected[i], fields);
            REQUIRE(specialized && reference);
            auto equality = lmcas::semantics::equivalent(specialized.value(), reference.value(), fields);
            REQUIRE(equality && equality.value().verdict() == lmcas::semantics::Verdict::Proven);
        }
        auto scalar = lmcas::parse("x^2*y+y^2*x", fields);
        REQUIRE(scalar);
        auto gradient = lmcas::calculus::total_differential(scalar.value(), {x.value(), y.value()}, fields);
        REQUIRE(gradient && gradient.value().kind() == lmcas::semantics::ResultKind::Value);
        auto curl = lmcas::calculus::curl(gradient.value().expression(), {x.value(), y.value()}, fields);
        REQUIRE(curl && curl.value().kind() == lmcas::semantics::ResultKind::Value);
        auto component = curl.value().expression().child(0), zero = lmcas::integer(0, fields);
        REQUIRE(component && zero);
        auto zero_curl = lmcas::semantics::equivalent(component.value(), zero.value(), fields);
        REQUIRE(zero_curl && zero_curl.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto quadratic = lmcas::parse("x^2+y^2", fields), direction = lmcas::parse("vector(3,4)", fields);
        REQUIRE(quadratic && direction);
        auto second = lmcas::calculus::directional_derivative(
            quadratic.value(), {x.value(), y.value()}, direction.value(), 2, fields);
        auto two = lmcas::integer(2, fields);
        REQUIRE(second && two && second.value().kind() == lmcas::semantics::ResultKind::Value);
        auto equality = lmcas::semantics::equivalent(second.value().expression(), two.value(), fields);
        REQUIRE(equality && equality.value().verdict() == lmcas::semantics::Verdict::Proven);
    }
    {
        lmcas::Context curves;
        auto x = lmcas::symbol("x", curves), one = lmcas::integer(1, curves);
        auto hole = lmcas::parse("(x^2-1)/(x-1)", curves);
        REQUIRE(x && one && hole);
        auto continuity = lmcas::calculus::continuity_at(hole.value(), x.value(), one.value(), curves);
        REQUIRE(continuity && continuity.value() == lmcas::calculus::Continuity::Removable);
        auto rational = lmcas::parse("1/(x^2-2)", curves), two = lmcas::integer(2, curves);
        REQUIRE(rational && two);
        auto lines = lmcas::calculus::asymptotes(rational.value(), x.value(), curves);
        REQUIRE(lines && lines.value() && lines.value()->vertical.size() == 2);
        REQUIRE(lines.value()->horizontal.size() == 1 && lines.value()->oblique.empty());
        for (const auto &pole : lines.value()->vertical) {
            auto square = lmcas::power(pole, two.value(), curves);
            REQUIRE(square);
            auto root = lmcas::semantics::equivalent(square.value(), two.value(), curves);
            REQUIRE(root && root.value().verdict() == lmcas::semantics::Verdict::Proven);
        }
        auto distinct = lmcas::numeric_equal(lines.value()->vertical[0], lines.value()->vertical[1], curves);
        REQUIRE(distinct && !distinct.value());
        auto zero = lmcas::integer(0, curves);
        REQUIRE(zero);
        auto height = lmcas::numeric_equal(lines.value()->horizontal[0], zero.value(), curves);
        REQUIRE(height && height.value());
    }
    {
        lmcas::Context predicates;
        auto x = lmcas::symbol("x", predicates), zero = lmcas::integer(0, predicates);
        auto two = lmcas::integer(2, predicates);
        REQUIRE(x && zero && two);
        auto positive = lmcas::relations::relation(lmcas::RelationOp::Greater, x.value(), zero.value(), predicates);
        REQUIRE(positive && positive.value().shape() && positive.value().shape()->kind == lmcas::ShapeKind::Proposition);
        auto truth = lmcas::relations::truth(positive.value(), predicates);
        REQUIRE(truth && truth.value().verdict() == lmcas::semantics::Verdict::Undetermined);
        auto bytes = lmcas::encode(positive.value(), predicates);
        REQUIRE(bytes);
        auto restored = lmcas::decode(bytes.value(), predicates);
        REQUIRE(restored && lmcas::same_structure(positive.value(), restored.value()));
        REQUIRE(restored.value().relation_op() == lmcas::RelationOp::Greater);
        auto replacement = lmcas::rule(x.value(), two.value(), predicates);
        REQUIRE(replacement);
        auto specialized = lmcas::substitute(restored.value(), {replacement.value()}, predicates);
        REQUIRE(specialized);
        truth = lmcas::relations::truth(specialized.value(), predicates);
        REQUIRE(truth && truth.value().verdict() == lmcas::semantics::Verdict::Proven);

        auto payload = lmcas::import_binary64(0.1, predicates), tenth = lmcas::exact("0.1", predicates);
        REQUIRE(payload && tenth);
        auto comparison = lmcas::relations::relation(
            lmcas::RelationOp::Greater, payload.value(), tenth.value(), predicates);
        REQUIRE(comparison);
        truth = lmcas::relations::truth(comparison.value(), predicates);
        REQUIRE(truth && truth.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto rounded = lmcas::approximate(payload.value(), 15, predicates);
        REQUIRE(rounded);
        auto key_set = lmcas::collections::finite_set({rounded.value()}, predicates);
        REQUIRE(key_set);
        auto membership = lmcas::relations::membership(tenth.value(), key_set.value(), predicates);
        REQUIRE(membership);
        truth = lmcas::relations::truth(membership.value(), predicates);
        REQUIRE(truth && truth.value().verdict() == lmcas::semantics::Verdict::Disproven);

        auto pole = lmcas::parse("relation(\"eq\",1/x,0)", predicates);
        auto no = lmcas::relations::relation(lmcas::RelationOp::NotEqual, zero.value(), zero.value(), predicates);
        REQUIRE(pole && no);
        auto assumptions = lmcas::Assumptions::create({
            {x.value(), lmcas::semantics::Property::Nonzero, false},
            {x.value(), lmcas::semantics::Property::Real, true}}, predicates);
        REQUIRE(assumptions);
        lmcas::Context at_zero({}, {}, assumptions.value());
        auto conjunction = lmcas::relations::logical_and(no.value(), pole.value(), at_zero);
        REQUIRE(conjunction);
        truth = lmcas::relations::truth(conjunction.value(), at_zero);
        REQUIRE(truth && truth.value().verdict() == lmcas::semantics::Verdict::Disproven);
    }
    {
        lmcas::Context dimensions;
        auto metre = lmcas::units::resolve("m", dimensions), second = lmcas::units::resolve("s", dimensions);
        auto kilometre = lmcas::units::resolve("km", dimensions), hour = lmcas::units::resolve("h", dimensions);
        REQUIRE(metre && second && kilometre && hour);
        auto speed = lmcas::units::divide(metre.value(), second.value(), dimensions);
        auto kmh = lmcas::units::divide(kilometre.value(), hour.value(), dimensions);
        REQUIRE(speed && kmh);
        auto factor = lmcas::units::conversion_factor(speed.value(), kmh.value(), dimensions);
        auto expected = lmcas::parse("18/5", dimensions);
        REQUIRE(factor && expected);
        auto equality = lmcas::numeric_equal(factor.value(), expected.value(), dimensions);
        REQUIRE(equality && equality.value());
        auto exponent = lmcas::parse("1/2", dimensions), two = lmcas::integer(2, dimensions);
        REQUIRE(exponent && two);
        auto root_dimension = lmcas::units::power(metre.value().dimension(), exponent.value(), dimensions);
        REQUIRE(root_dimension);
        auto restored_dimension = lmcas::units::power(root_dimension.value(), two.value(), dimensions);
        REQUIRE(restored_dimension &&
            lmcas::units::same_structure(restored_dimension.value(), metre.value().dimension()));
        auto huge = lmcas::parse("1e100/3", dimensions);
        REQUIRE(huge);
        auto stride = lmcas::units::definition(metre.value().dimension(), huge.value(), dimensions);
        REQUIRE(stride && lmcas::units::declare_derived("stride", stride.value(), dimensions));
        factor = lmcas::units::conversion_factor("stride", "m", dimensions);
        REQUIRE(factor);
        equality = lmcas::numeric_equal(factor.value(), huge.value(), dimensions);
        REQUIRE(equality && equality.value());
        auto mismatch = lmcas::units::conversion_factor("m", "s", dimensions);
        REQUIRE(!mismatch && mismatch.error().code == lmcas::ErrorCode::Domain);
        REQUIRE(lmcas::units::declare_derived("km", kilometre.value(), dimensions));
        auto repeated = lmcas::units::declare_derived("km", kilometre.value(), dimensions);
        REQUIRE(!repeated && repeated.error().code == lmcas::ErrorCode::InvalidArgument);
    }
    {
        lmcas::Context quantities;
        auto unit = lmcas::units::resolve("km", quantities);
        REQUIRE(unit);
        const std::string label("road\0unit", 9);
        auto distance = lmcas::units::quantity(one.value(), label, unit.value(), quantities);
        REQUIRE(distance && distance.value().quantity()->display_unit == label);
        auto converted = lmcas::units::convert(distance.value(), "m", quantities);
        REQUIRE(converted);
        auto coefficient = lmcas::units::strip_display(converted.value(), quantities);
        auto expected = lmcas::integer(1000, quantities);
        REQUIRE(coefficient && expected);
        auto equality = lmcas::numeric_equal(coefficient.value(), expected.value(), quantities);
        REQUIRE(equality && equality.value());
        auto predicate = lmcas::relations::relation(lmcas::RelationOp::Equal,
            distance.value(), converted.value(), quantities);
        REQUIRE(predicate);
        auto proof = lmcas::relations::truth(predicate.value(), quantities);
        REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto bytes = lmcas::encode(distance.value(), quantities);
        REQUIRE(bytes);
        lmcas::Context independent;
        auto decoded = lmcas::decode(bytes.value(), independent);
        REQUIRE(decoded && lmcas::same_structure(decoded.value(), distance.value()));
        REQUIRE(decoded.value().quantity()->display_unit == label);
    }
    {
        lmcas::Context vectors;
        auto a = lmcas::parse("vector(3,4,0)", vectors);
        auto b = lmcas::parse("vector(1,0,0)", vectors);
        auto c = lmcas::parse("vector(0,0,1)", vectors);
        REQUIRE(a && b && c);
        const auto verify = [&](lmcas::Outcome<std::optional<lmcas::semantics::Result>> result,
                                std::string_view text) {
            if (!result || !result.value() ||
                result.value()->kind() != lmcas::semantics::ResultKind::Value) return false;
            auto expected = lmcas::parse(text, vectors);
            if (!expected) return false;
            auto proof = lmcas::semantics::equivalent(result.value()->expression(), expected.value(), vectors);
            return proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven;
        };
        REQUIRE(verify(lmcas::geometry::dot(a.value(), b.value(), vectors), "3"));
        REQUIRE(verify(lmcas::geometry::cross(a.value(), b.value(), vectors), "vector(0,0,-4)"));
        REQUIRE(verify(lmcas::geometry::project(a.value(), b.value(), vectors), "vector(3,0,0)"));
        REQUIRE(verify(lmcas::geometry::scalar_project(a.value(), b.value(), vectors), "3"));
        REQUIRE(verify(lmcas::geometry::mixed(a.value(), b.value(), c.value(), vectors), "-4"));
    }
    {
        lmcas::Context branches;
        auto x = lmcas::symbol("x", branches), zero = lmcas::integer(0, branches), one = lmcas::integer(1, branches);
        REQUIRE(x && zero && one);
        auto condition = lmcas::relations::relation(lmcas::RelationOp::Equal, x.value(), zero.value(), branches);
        auto row = lmcas::vector({one.value(), zero.value()}, branches);
        REQUIRE(condition && row);
        auto mixed = lmcas::piecewise({{row.value(), condition.value()}}, one.value(), branches);
        REQUIRE(mixed && !mixed.value().shape());
        auto encoded = lmcas::encode(mixed.value(), branches);
        REQUIRE(encoded);
        auto decoded = lmcas::decode(encoded.value(), branches);
        REQUIRE(decoded && lmcas::same_structure(decoded.value(), mixed.value()));
        auto replacement = lmcas::rule(x.value(), zero.value(), branches);
        REQUIRE(replacement);
        auto chosen = lmcas::substitute(decoded.value(), replacement.value(), branches);
        REQUIRE(chosen);
        auto result = lmcas::semantics::simplify(chosen.value(), branches);
        REQUIRE(result && result.value().kind() == lmcas::semantics::ResultKind::Value);
        REQUIRE(lmcas::same_structure(result.value().expression(), row.value()));
        auto metres = lmcas::units::quantity(one.value(), "m", branches);
        auto seconds = lmcas::units::quantity(one.value(), "s", branches);
        REQUIRE(metres && seconds);
        auto quantity = lmcas::piecewise({{metres.value(), condition.value()}}, seconds.value(), branches);
        REQUIRE(quantity);
        auto dimension = lmcas::units::dimension_of(quantity.value(), branches);
        REQUIRE(dimension && !dimension.value());
        auto inverse = lmcas::apply(lmcas::Function::Acos, one.value(), branches);
        REQUIRE(inverse);
        auto rounded = lmcas::round_result(inverse.value(), 100, branches);
        REQUIRE(rounded && rounded.value().precision() == 100);
        auto equal = lmcas::numeric_equal(rounded.value(), zero.value(), branches);
        REQUIRE(equal && equal.value());
    }
    {
        lmcas::Context functions;
        auto input = lmcas::parse("asin(complex(rational(1,3),rational(2,5)))", functions);
        REQUIRE(input);
        auto result = lmcas::round_result(input.value(), 100, functions);
        REQUIRE(result && result.value().kind() == lmcas::ExpressionKind::Complex && result.value().precision() == 100);
        auto expected = lmcas::parse(
            "complex(0.3123442536361415014846607613775814863775026614894612291885002310714919745742634696982943485336040081,"
            "0.4088515379431701466089123997049278836085140532736976880045893370410760261450933404635340424478404095)", functions);
        REQUIRE(expected);
        auto equal = lmcas::numeric_equal(result.value(), expected.value(), functions);
        REQUIRE(equal && equal.value());
        auto negative_zero = lmcas::import_binary64(-0.0, functions);
        auto negative_one = lmcas::integer(-1, functions);
        REQUIRE(negative_zero && negative_one);
        auto cut = lmcas::complex(negative_one.value(), negative_zero.value(), functions);
        REQUIRE(cut);
        auto root = lmcas::apply(lmcas::Function::Sqrt, cut.value(), functions);
        auto negative_i = lmcas::parse("complex(0,-1)", functions);
        REQUIRE(root && negative_i && root.value().precision() == 15);
        equal = lmcas::numeric_equal(root.value(), negative_i.value(), functions);
        REQUIRE(equal && equal.value());
    }
    {
        lmcas::Context exact_component;
        auto input = lmcas::parse("abs(complex(rational(5,13),rational(12,13)))", exact_component);
        REQUIRE(input);
        auto magnitude = lmcas::round_result(input.value(), 200, exact_component);
        auto one = lmcas::integer(1, exact_component);
        REQUIRE(magnitude && one && magnitude.value().precision() == 200);
        auto equal = lmcas::numeric_equal(magnitude.value(), one.value(), exact_component);
        REQUIRE(equal && equal.value() && exact_component.numeric_status() == 0);
    }
    {
        lmcas::Context elementary;
        auto input = lmcas::parse("expm1(complex(rational(1,3),rational(2,5)))", elementary);
        REQUIRE(input);
        auto result = lmcas::round_result(input.value(), 100, elementary);
        auto expected = lmcas::parse(
            "complex(0.2854441674925706142122386175940446727914148351775361696433436557871981920353159097771939140687945938,"
            "0.5434770770823806526803613135739158204791780747500454430580913348491758976899520503361591849910432948)", elementary);
        REQUIRE(result && expected && result.value().precision() == 100);
        auto equal = lmcas::numeric_equal(result.value(), expected.value(), elementary);
        REQUIRE(equal && equal.value());
        auto pole = lmcas::parse("tan(atan(infinity(1)))", elementary);
        REQUIRE(!pole && pole.error().code == lmcas::ErrorCode::Domain);
        auto request = lmcas::parse("limit(\"real\",\"both\",x,0,(log1p(x)-x)/x^2)", elementary);
        REQUIRE(request);
        auto limit = lmcas::calculus::limit(request.value(), elementary);
        REQUIRE(limit);
        auto *answer = std::get_if<lmcas::semantics::Result>(&limit.value());
        REQUIRE(answer && answer->kind() == lmcas::semantics::ResultKind::Value);
        auto half = lmcas::parse("-1/2", elementary);
        REQUIRE(half);
        equal = lmcas::numeric_equal(answer->expression(), half.value(), elementary);
        REQUIRE(equal && equal.value());
    }
    {
        lmcas::Context ode_context;
        auto x = lmcas::symbol("x", ode_context), y = lmcas::symbol("y", ode_context);
        auto zero = lmcas::integer(0, ode_context), one = lmcas::integer(1, ode_context);
        auto quarter = lmcas::exact("0.25", ode_context), half = lmcas::exact("0.5", ode_context);
        REQUIRE(x && y && zero && one && quarter && half);
        auto symbolic = lmcas::ode::linear_equation({one.value(), zero.value()}, zero.value(), x.value(), ode_context);
        REQUIRE(symbolic && symbolic.value() && symbolic.value()->basis.size() == 1);
        auto symbolic_fitted = lmcas::ode::fit_initial_conditions(*symbolic.value(), x.value(), zero.value(),
            {one.value()}, ode_context);
        REQUIRE(symbolic_fitted && symbolic_fitted.value());
        const auto *fitted = std::get_if<lmcas::ode::LinearFamily>(&*symbolic_fitted.value());
        REQUIRE(fitted && fitted->basis.empty());
        auto symbolic_proof = lmcas::semantics::equivalent(fitted->particular, one.value(), ode_context);
        REQUIRE(symbolic_proof && symbolic_proof.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto cosine = lmcas::apply(lmcas::Function::Cos, x.value(), ode_context);
        REQUIRE(cosine);
        auto series = lmcas::analysis::series(cosine.value(), x.value(), 2, ode_context);
        REQUIRE(series && series.value());
        auto first = lmcas::calculus::differentiate(series.value()->value, x.value(), ode_context);
        REQUIRE(first && first.value().kind() == lmcas::semantics::ResultKind::Value);
        auto second = lmcas::calculus::differentiate(first.value().expression(), x.value(), ode_context);
        REQUIRE(second && second.value().kind() == lmcas::semantics::ResultKind::Value);
        auto residual = lmcas::add(second.value().expression(), series.value()->value, ode_context);
        auto expected = lmcas::parse("-x^2/2", ode_context);
        REQUIRE(residual && expected);
        auto proof = lmcas::semantics::equivalent(residual.value(), expected.value(), ode_context);
        REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto m = lmcas::parse("2*x+y", ode_context), n = lmcas::parse("x+2*y", ode_context);
        REQUIRE(m && n);
        auto integral = lmcas::ode::exact_equation(m.value(), n.value(), x.value(), y.value(), ode_context);
        expected = lmcas::parse("x^2+x*y+y^2", ode_context);
        REQUIRE(integral && integral.value() && expected);
        proof = lmcas::semantics::equivalent(integral.value()->value, expected.value(), ode_context);
        REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto factor_m = lmcas::parse("2*y", ode_context);
        REQUIRE(factor_m);
        auto factor = lmcas::ode::integrating_factor(factor_m.value(), x.value(), x.value(), y.value(), ode_context);
        REQUIRE(factor && factor.value());
        proof = lmcas::semantics::equivalent(factor.value()->value, x.value(), ode_context);
        REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto rhs = lmcas::parse("x+y", ode_context);
        REQUIRE(rhs);
        auto classified = lmcas::ode::classify_first_order(rhs.value(), x.value(), y.value(), ode_context);
        REQUIRE(classified && classified.value());
        const auto *linear = std::get_if<lmcas::ode::LinearCoefficients>(&classified.value()->form);
        REQUIRE(linear);
        proof = lmcas::semantics::equivalent(linear->q, x.value(), ode_context);
        REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven);
        auto bernoulli_rhs = lmcas::parse("x*y^4-y", ode_context);
        REQUIRE(bernoulli_rhs);
        auto recognized = lmcas::ode::recognize_first_order(lmcas::ode::FirstOrderKind::Bernoulli,
            bernoulli_rhs.value(), x.value(), y.value(), ode_context);
        REQUIRE(recognized && recognized.value() &&
            std::holds_alternative<lmcas::ode::BernoulliCoefficients>(recognized.value()->form));
        auto exact = lmcas::ode::recognize_exact(m.value(), n.value(), x.value(), y.value(), ode_context);
        REQUIRE(exact && exact.value());
        auto real_family = lmcas::ode::separable(zero.value(), x.value(), y.value(), ode_context);
        auto complex_family = lmcas::ode::separable(
            zero.value(), x.value(), y.value(), ode_context, lmcas::BindingDomain::Complex);
        REQUIRE(real_family && real_family.value() && complex_family && complex_family.value());
        auto real_facts = lmcas::Assumptions::create(real_family.value()->conditions, ode_context);
        auto complex_facts = lmcas::Assumptions::create(complex_family.value()->conditions, ode_context);
        REQUIRE(real_facts && complex_facts);
        lmcas::Context real_region({}, {}, real_facts.value()), complex_region({}, {}, complex_facts.value());
        for (const auto &coordinate : {x.value(), y.value()}) {
            auto real = lmcas::semantics::query(coordinate, lmcas::semantics::Property::Real, real_region);
            auto unrestricted = lmcas::semantics::query(coordinate, lmcas::semantics::Property::Real, complex_region);
            REQUIRE(real && real.value().verdict() == lmcas::semantics::Verdict::Proven);
            REQUIRE(unrestricted && unrestricted.value().verdict() == lmcas::semantics::Verdict::Undetermined);
        }
        auto imaginary = lmcas::parse("complex(0,1)", ode_context);
        REQUIRE(imaginary);
        for (const auto &point : {one.value(), imaginary.value()}) {
            auto replacement = lmcas::rule(y.value(), point, ode_context);
            REQUIRE(replacement);
            auto specialized = lmcas::substitute(complex_family.value()->value, replacement.value(), ode_context);
            REQUIRE(specialized);
            auto same = lmcas::semantics::equivalent(specialized.value(), point, ode_context);
            REQUIRE(same && same.value().verdict() == lmcas::semantics::Verdict::Proven);
        }
        auto invalid_domain = lmcas::ode::separable(
            zero.value(), x.value(), y.value(), ode_context, lmcas::BindingDomain::Integer);
        REQUIRE(!invalid_domain && invalid_domain.error().code == lmcas::ErrorCode::InvalidArgument);
        auto higher = lmcas::ode::classify_higher_order({zero.value(), one.value()}, x.value(), ode_context);
        REQUIRE(higher && higher.value() && higher.value()->kind == lmcas::ode::HigherOrderKind::ConstantCoefficient);
        higher = lmcas::ode::recognize_higher_order(lmcas::ode::HigherOrderKind::Euler,
            {x.value(), one.value()}, x.value(), ode_context);
        REQUIRE(higher && higher.value());
        auto leading = lmcas::numeric_equal(higher.value()->coefficients.front(), one.value(), ode_context);
        REQUIRE(leading && leading.value());
        lmcas::ode::IVP request{
            zero.value(), {one.value()}, {zero.value(), quarter.value(), half.value()},
            lmcas::ode::Method::Euler,
            {quarter.value(), zero.value(), zero.value(), zero.value(), 8, 0, std::nullopt, std::nullopt},
            [](const lmcas::Expression &, const std::vector<lmcas::Expression> &state, lmcas::Context &)
                -> lmcas::Outcome<std::vector<lmcas::Expression>> { return state; }, {}, {}
        };
        auto solution = lmcas::ode::solve_ivp(request, 15, ode_context);
        expected = lmcas::exact("1.5625", ode_context);
        REQUIRE(solution && expected && solution.value().stop == lmcas::ode::Stop::Complete);
        REQUIRE(solution.value().samples.size() == 3 && solution.value().last.state.front().precision() == 15);
        auto equal = lmcas::numeric_equal(solution.value().last.state.front(), expected.value(), ode_context);
        REQUIRE(equal && equal.value());
        request.controls.maximum_steps = 1;
        solution = lmcas::ode::solve_ivp(request, 15, ode_context);
        REQUIRE(solution && solution.value().stop == lmcas::ode::Stop::StepLimit);
        equal = lmcas::numeric_equal(solution.value().last.time, quarter.value(), ode_context);
        REQUIRE(equal && equal.value());
        std::puts("ODE actual residuals, exact potentials and sampled Decimal partial progress verified across the SDK");
    }
    {
        lmcas::Context analysis_context;
        const auto k = lmcas::symbol("k", analysis_context);
        const auto s = lmcas::symbol("s", analysis_context);
        const auto zero = lmcas::integer(0, analysis_context);
        const auto one = lmcas::integer(1, analysis_context);
        const auto two = lmcas::integer(2, analysis_context);
        REQUIRE(k && s && zero && one && two);
        const auto sum_call = lmcas::parse("sum(k,1,10,k)", analysis_context);
        const auto product_call = lmcas::parse("product(k,1,5,k)", analysis_context);
        REQUIRE(sum_call && product_call);
        const auto sum_value = lmcas::analysis::sum(sum_call.value(), analysis_context);
        const auto product_value = lmcas::analysis::product(product_call.value(), analysis_context);
        REQUIRE(sum_value && product_value);
        auto expected = lmcas::integer(55, analysis_context);
        REQUIRE(expected && lmcas::numeric_equal(sum_value.value().expression(), expected.value(), analysis_context).value());
        expected = lmcas::integer(120, analysis_context);
        REQUIRE(expected && lmcas::numeric_equal(product_value.value().expression(), expected.value(), analysis_context).value());
        const auto coefficients = lmcas::analysis::multiply_series(
            {one.value(), one.value()}, {one.value(), one.value()}, 3, analysis_context);
        REQUIRE(coefficients && coefficients.value().size() == 3);
        REQUIRE(lmcas::numeric_equal(coefficients.value()[1], two.value(), analysis_context).value());
        const auto geometric = lmcas::parse("2^k", analysis_context);
        const auto alternating = lmcas::parse("(-1)^k", analysis_context);
        REQUIRE(geometric && alternating);
        const auto radius = lmcas::analysis::convergence_radius(geometric.value(), k.value(), analysis_context);
        const auto supremum = lmcas::analysis::lim_sup(alternating.value(), k.value(), analysis_context);
        const auto half = lmcas::rational(one.value(), two.value(), analysis_context);
        REQUIRE(radius && radius.value() && supremum && supremum.value() && half);
        REQUIRE(lmcas::numeric_equal(radius.value()->value, half.value(), analysis_context).value());
        REQUIRE(lmcas::numeric_equal(supremum.value()->value, one.value(), analysis_context).value());
        const auto transformed = lmcas::analysis::laplace(k.value(), k.value(), s.value(), analysis_context);
        REQUIRE(transformed && transformed.value());
        const auto spectral_point = lmcas::rule(s.value(), two.value(), analysis_context);
        REQUIRE(spectral_point);
        const auto at_two = lmcas::substitute(transformed.value()->value, spectral_point.value(), analysis_context);
        REQUIRE(at_two);
        const auto evaluated = lmcas::semantics::simplify(at_two.value(), analysis_context);
        expected = lmcas::parse("1/4", analysis_context);
        REQUIRE(evaluated && expected && evaluated.value().conditions().empty());
        REQUIRE(lmcas::numeric_equal(evaluated.value().expression(), expected.value(), analysis_context).value());
        for (const auto &condition : transformed.value()->region) {
            const auto subject = lmcas::substitute(condition.subject, spectral_point.value(), analysis_context);
            REQUIRE(subject);
            const auto proof = lmcas::semantics::query(subject.value(), condition.property, analysis_context);
            REQUIRE(proof && proof.value().verdict() == (condition.truth ?
                lmcas::semantics::Verdict::Proven : lmcas::semantics::Verdict::Disproven));
        }
        const auto pole = lmcas::parse("1/(k*(k+1))", analysis_context);
        REQUIRE(pole);
        const auto local = lmcas::analysis::laurent_series(pole.value(), k.value(), zero.value(), 0, 2, analysis_context);
        REQUIRE(local && local.value() && local.value()->singularity == lmcas::analysis::LaurentSingularity::Pole);
        REQUIRE(local.value()->pole_order == 1 && lmcas::numeric_equal(local.value()->residue, one.value(), analysis_context).value());
        const auto tail = lmcas::parse("1/(k+1)", analysis_context);
        REQUIRE(tail);
        const auto asymptotic = lmcas::analysis::asymptotic_series(tail.value(), k.value(), 2, analysis_context);
        REQUIRE(asymptotic && asymptotic.value());
        const auto tail_point = lmcas::rule(k.value(), two.value(), analysis_context);
        REQUIRE(tail_point);
        const auto tail_sample = lmcas::substitute(asymptotic.value()->expression(), tail_point.value(), analysis_context);
        REQUIRE(tail_sample);
        const auto tail_value = lmcas::semantics::simplify(tail_sample.value(), analysis_context);
        REQUIRE(tail_value && tail_value.value().conditions().empty());
        REQUIRE(lmcas::numeric_equal(tail_value.value().expression(), expected.value(), analysis_context).value());
        const auto period = lmcas::parse("2*acos(-1)", analysis_context);
        const auto point = lmcas::parse("acos(-1)/2", analysis_context);
        REQUIRE(period && point);
        const auto fourier = lmcas::analysis::fourier_series(k.value(), k.value(), period.value(), 2, analysis_context);
        REQUIRE(fourier && fourier.value() && fourier.value()->conditions().empty());
        const auto point_rule = lmcas::rule(k.value(), point.value(), analysis_context);
        REQUIRE(point_rule);
        const auto sampled = lmcas::substitute(fourier.value()->expression(), point_rule.value(), analysis_context);
        REQUIRE(sampled);
        const auto proof = lmcas::semantics::equivalent(sampled.value(), two.value(), analysis_context);
        REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven && proof.value().conditions().empty());
        std::puts("integer ranges, coefficient identities, convergence, transform regions and complete Laurent germs verified across the SDK");
    }
    {
        lmcas::Context geometry_context;
        const auto origin = lmcas::parse("vector(0,0,0)", geometry_context);
        const auto point = lmcas::parse("vector(0,0,2)", geometry_context);
        const auto normal = lmcas::parse("vector(0,0,1)", geometry_context);
        const auto two = lmcas::integer(2, geometry_context);
        REQUIRE(origin && point && normal && two);
        const auto line = lmcas::geometry::line_from_points(origin.value(), point.value(), geometry_context);
        REQUIRE(line && line.value() && line.value()->conditions.empty());
        const lmcas::geometry::Plane plane{normal.value(), two.value(), {}};
        const auto intersection = lmcas::geometry::line_plane_intersection(*line.value(), plane, geometry_context);
        REQUIRE(intersection && intersection.value() && intersection.value()->conditions().empty());
        const auto incidence = lmcas::semantics::equivalent(intersection.value()->expression(), point.value(), geometry_context);
        REQUIRE(incidence && incidence.value().verdict() == lmcas::semantics::Verdict::Proven);
        const auto x = lmcas::symbol("x", geometry_context), y = lmcas::symbol("y", geometry_context),
            z = lmcas::symbol("z", geometry_context);
        const auto defining = lmcas::parse("x^2+y^2+z^2-1", geometry_context);
        REQUIRE(x && y && z && defining);
        const lmcas::geometry::Surface sphere{defining.value(), {x.value(), y.value(), z.value()}};
        const auto hessian = lmcas::calculus::hessian(sphere.value, sphere.coordinates, geometry_context);
        const auto isotropic = lmcas::parse("matrix(3,3,2,0,0,0,2,0,0,0,2)", geometry_context);
        REQUIRE(hessian && hessian.value().kind() == lmcas::semantics::ResultKind::Value && isotropic);
        REQUIRE(lmcas::same_structure(hessian.value().expression(), isotropic.value()));
        const auto surface_normal = lmcas::geometry::surface_normal(sphere, point.value(), geometry_context);
        const auto tangent = lmcas::geometry::tangent_plane(sphere, point.value(), geometry_context);
        REQUIRE(surface_normal && surface_normal.value() && tangent && tangent.value());
        const auto orientation = lmcas::semantics::equivalent(surface_normal.value()->expression(), normal.value(), geometry_context);
        REQUIRE(orientation && orientation.value().verdict() == lmcas::semantics::Verdict::Proven);
        const auto plane_dot = lmcas::geometry::dot(tangent.value()->normal, point.value(), geometry_context);
        REQUIRE(plane_dot && plane_dot.value());
        const auto tangent_incidence = lmcas::semantics::equivalent(plane_dot.value()->expression(), tangent.value()->constant, geometry_context);
        REQUIRE(tangent_incidence && tangent_incidence.value().verdict() == lmcas::semantics::Verdict::Proven);
        const auto one = lmcas::integer(1, geometry_context);
        const auto zero = lmcas::integer(0, geometry_context);
        REQUIRE(one && zero);
        for (const auto &row : {std::vector<lmcas::Expression>{one.value(), zero.value()},
                                std::vector<lmcas::Expression>{zero.value(), one.value()}}) {
            const auto derivative = lmcas::geometry::exterior_derivative(row, 1, {x.value(), y.value()}, geometry_context);
            REQUIRE(derivative && derivative.value() && derivative.value()->conditions().empty());
            const auto component = derivative.value()->expression().child(0);
            REQUIRE(component);
            const auto flat = lmcas::semantics::equivalent(component.value(), zero.value(), geometry_context);
            REQUIRE(flat && flat.value().verdict() == lmcas::semantics::Verdict::Proven);
        }
        const auto germ = lmcas::parse("1/sin(z)", geometry_context);
        REQUIRE(germ);
        const auto residue = lmcas::analysis::residue(germ.value(), z.value(), zero.value(), geometry_context);
        REQUIRE(residue && residue.value());
        const auto residue_certificate = lmcas::semantics::equivalent(residue.value()->expression(), one.value(), geometry_context);
        REQUIRE(residue_certificate && residue_certificate.value().verdict() == lmcas::semantics::Verdict::Proven);
        const auto roots = lmcas::analysis::quadratic_roots(one.value(), zero.value(), one.value(), geometry_context);
        REQUIRE(roots && roots.value().values.size() == 2 && roots.value().conditions.empty());
        for (const auto &root : roots.value().values) {
            const auto square = lmcas::multiply(root, root, geometry_context);
            REQUIRE(square);
            const auto residual = lmcas::add(square.value(), one.value(), geometry_context);
            REQUIRE(residual);
            const auto certificate = lmcas::semantics::equivalent(residual.value(), zero.value(), geometry_context);
            REQUIRE(certificate && certificate.value().verdict() == lmcas::semantics::Verdict::Proven);
        }
        std::puts("affine incidence, level-set tangency, sphere Hessian, closed coordinate forms and complex root/residue certificates verified across the SDK");
    }
    {
        lmcas::Context calculus_context;
        const auto x = lmcas::symbol("x", calculus_context), y = lmcas::symbol("y", calculus_context),
            z = lmcas::symbol("z", calculus_context), t = lmcas::symbol("t", calculus_context),
            u = lmcas::symbol("u", calculus_context), v = lmcas::symbol("v", calculus_context);
        const auto zero = lmcas::integer(0, calculus_context), one = lmcas::integer(1, calculus_context),
            two = lmcas::integer(2, calculus_context), three = lmcas::integer(3, calculus_context);
        const auto half = lmcas::parse("1/2", calculus_context), pi = lmcas::parse("acos(-1)", calculus_context),
            root_two = lmcas::parse("sqrt(2)", calculus_context);
        REQUIRE(x && y && z && t && u && v && zero && one && two && three && half && pi && root_two);
        const auto equal = [&](const lmcas::Expression &left, const lmcas::Expression &right) {
            const auto proof = lmcas::semantics::equivalent(left, right, calculus_context);
            return proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven &&
                proof.value().conditions().empty();
        };
        const auto certified = [&](const lmcas::Outcome<std::optional<lmcas::semantics::Result>> &result,
                                   const lmcas::Expression &expected) {
            return result && result.value() && result.value()->conditions().empty() &&
                result.value()->kind() != lmcas::semantics::ResultKind::Unevaluated &&
                equal(result.value()->expression(), expected);
        };
        const lmcas::IntegrationDomain unit_x{x.value(), zero.value(), one.value()},
            unit_y{y.value(), zero.value(), one.value()}, unit_z{z.value(), zero.value(), one.value()},
            unit_t{t.value(), zero.value(), one.value()}, unit_u{u.value(), zero.value(), one.value()},
            triangle_v{v.value(), zero.value(), u.value()};
        const auto square = lmcas::parse("x^2", calculus_context), cube = lmcas::parse("x^3", calculus_context);
        const auto cosine = lmcas::parse("cos(t)", calculus_context), sine = lmcas::parse("sin(t)", calculus_context);
        REQUIRE(square && cube && cosine && sine);
        const auto curvature = lmcas::calculus::curvature(square.value(), x.value(), calculus_context);
        REQUIRE(curvature && curvature.value());
        const auto origin = lmcas::rule(x.value(), zero.value(), calculus_context);
        REQUIRE(origin);
        const auto sampled = lmcas::substitute(curvature.value()->expression(), origin.value(), calculus_context);
        REQUIRE(sampled && equal(sampled.value(), two.value()));
        REQUIRE(certified(lmcas::calculus::curvature_parametric(cosine.value(), sine.value(), t.value(),
            calculus_context), one.value()));
        const auto inflections = lmcas::calculus::inflection_candidates(cube.value(), x.value(), calculus_context);
        REQUIRE(inflections && inflections.value() && inflections.value()->conditions.empty());
        REQUIRE(inflections.value()->values.size() == 1 && equal(inflections.value()->values[0], zero.value()));
        REQUIRE(certified(lmcas::calculus::arc_length(x.value(), unit_x, calculus_context), root_two.value()));
        const auto third_pi = lmcas::parse("acos(-1)/3", calculus_context);
        const auto twice_pi = lmcas::parse("2*acos(-1)", calculus_context);
        REQUIRE(third_pi && twice_pi);
        REQUIRE(certified(lmcas::calculus::volume_of_revolution(x.value(), unit_x, calculus_context), third_pi.value()));
        REQUIRE(certified(lmcas::calculus::surface_area_of_revolution(one.value(), unit_x,
            lmcas::calculus::RevolutionAxis::Independent, calculus_context), twice_pi.value()));
        REQUIRE(certified(lmcas::calculus::surface_area_of_revolution(one.value(), unit_x,
            lmcas::calculus::RevolutionAxis::Dependent, calculus_context), pi.value()));
        const auto iterated = lmcas::calculus::integrate_multiple(one.value(),
            {{x.value(), zero.value(), y.value()}, unit_y}, calculus_context);
        REQUIRE(iterated && iterated.value().conditions().empty() && equal(iterated.value().expression(), half.value()));
        const std::vector<lmcas::Expression> xy{x.value(), y.value()}, xyz{x.value(), y.value(), z.value()};
        const auto path = lmcas::parse("vector(t,t)", calculus_context);
        const auto planar_field = lmcas::parse("vector(x,y)", calculus_context);
        const auto surface = lmcas::parse("vector(u,v,0)", calculus_context);
        const auto flux_field = lmcas::parse("vector(0,0,2)", calculus_context);
        const auto green_field = lmcas::parse("vector(0,x)", calculus_context);
        const auto circle = lmcas::parse("vector(cos(t),sin(t))", calculus_context);
        const auto spatial_field = lmcas::parse("vector(x,y,z)", calculus_context);
        const auto stokes_field = lmcas::parse("vector(-y/2,x/2,0)", calculus_context);
        REQUIRE(path && planar_field && surface && flux_field && green_field && circle && spatial_field && stokes_field);
        REQUIRE(certified(lmcas::calculus::curve_integral_scalar(one.value(), xy, path.value(), unit_t,
            calculus_context), root_two.value()));
        REQUIRE(certified(lmcas::calculus::curve_integral_vector(planar_field.value(), xy, path.value(), unit_t,
            calculus_context), one.value()));
        REQUIRE(certified(lmcas::calculus::surface_integral_scalar(one.value(), xyz, surface.value(), unit_u,
            triangle_v, calculus_context), half.value()));
        REQUIRE(certified(lmcas::calculus::surface_integral_vector(flux_field.value(), xyz, surface.value(), unit_u,
            triangle_v, calculus_context), one.value()));
        REQUIRE(certified(lmcas::calculus::greens_theorem(green_field.value(), xy, unit_x,
            {y.value(), zero.value(), x.value()}, calculus_context), half.value()));
        REQUIRE(certified(lmcas::calculus::greens_theorem_area(circle.value(),
            {t.value(), zero.value(), twice_pi.value()}, calculus_context), pi.value()));
        REQUIRE(certified(lmcas::calculus::divergence_theorem(spatial_field.value(), xyz,
            {unit_x, unit_y, unit_z}, calculus_context), three.value()));
        REQUIRE(certified(lmcas::calculus::stokes_theorem(stokes_field.value(), xyz, surface.value(),
            unit_u, triangle_v, calculus_context), half.value()));
        const auto first_equation = lmcas::parse("y^3-2", calculus_context);
        const auto second_equation = lmcas::parse("x^2-y", calculus_context);
        REQUIRE(first_equation && second_equation);
        const auto solutions = lmcas::solve::polynomial_system({first_equation.value(), second_equation.value()},
            xy, lmcas::solve::RootDomain::Real, calculus_context);
        REQUIRE(solutions && solutions.value() && solutions.value()->conditions.empty() && solutions.value()->values.size() == 2);
        for (const auto &point : solutions.value()->values) {
            REQUIRE(point.size() == 2);
            const auto x_rule = lmcas::rule(x.value(), point[0], calculus_context);
            const auto y_rule = lmcas::rule(y.value(), point[1], calculus_context);
            REQUIRE(x_rule && y_rule);
            for (const auto &equation : {first_equation.value(), second_equation.value()}) {
                const auto residual = lmcas::substitute(equation, {x_rule.value(), y_rule.value()}, calculus_context);
                REQUIRE(residual && equal(residual.value(), zero.value()));
            }
        }
        const auto saddle = lmcas::parse("x^2-y^2", calculus_context);
        REQUIRE(saddle);
        const auto extrema = lmcas::calculus::find_extrema(saddle.value(), xy, calculus_context);
        REQUIRE(extrema && extrema.value() && extrema.value()->conditions.empty() && extrema.value()->points.size() == 1);
        const auto &critical = extrema.value()->points[0];
        REQUIRE(critical.classification == lmcas::calculus::ExtremumClassification::Saddle && critical.parameters.empty());
        REQUIRE(critical.coordinates.size() == 2 && equal(critical.coordinates[0], zero.value()) &&
            equal(critical.coordinates[1], zero.value()));
        const auto objective = lmcas::parse("x+y", calculus_context);
        const auto constraint = lmcas::parse("x^2+y^2-1", calculus_context);
        REQUIRE(objective && constraint);
        const auto constrained = lmcas::calculus::lagrange_candidates(objective.value(), {constraint.value()}, xy, calculus_context);
        REQUIRE(constrained && constrained.value() && constrained.value()->conditions.empty() && constrained.value()->values.size() == 2);
        for (const auto &point : constrained.value()->values) {
            REQUIRE(point.size() == 2 && equal(point[0], point[1]));
            const auto square = lmcas::multiply(point[0], point[0], calculus_context);
            REQUIRE(square && equal(square.value(), half.value()));
        }
        std::puts("oriented integral theorems, geometric measures, finite algebraic systems and stationary certificates verified across the SDK");
    }
    {
        lmcas::Context numerical_context;
        const auto x = lmcas::symbol("x", numerical_context);
        const auto zero = lmcas::integer(0, numerical_context);
        const auto one = lmcas::integer(1, numerical_context);
        const auto two = lmcas::integer(2, numerical_context);
        const auto cubic = lmcas::parse("x^3", numerical_context);
        const auto linear = lmcas::parse("x-1", numerical_context);
        REQUIRE(x && zero && one && two && cubic && linear);
        const auto function = lmcas::numeric::scalar_function(cubic.value(), x.value(), numerical_context);
        const auto root_function = lmcas::numeric::scalar_function(linear.value(), x.value(), numerical_context);
        REQUIRE(function && root_function);
        const lmcas::numeric::QuadratureProblem integral{
            lmcas::numeric::QuadratureMethod::Simpson, {2, 0, std::nullopt, std::nullopt, 0, 0, 3},
            function.value(), zero.value(), one.value()};
        const auto estimate = lmcas::numeric::quadrature(integral, 15, numerical_context);
        const auto quarter = lmcas::exact("0.25", numerical_context);
        REQUIRE(estimate && estimate.value().value && quarter);
        REQUIRE(estimate.value().stop == lmcas::numeric::QuadratureStop::Complete);
        const auto integral_equal = lmcas::numeric_equal(*estimate.value().value, quarter.value(), numerical_context);
        REQUIRE(integral_equal && integral_equal.value());
        const lmcas::numeric::RootControls controls{
            zero.value(), zero.value(), zero.value(), zero.value(), std::nullopt, 8};
        const lmcas::numeric::RootProblem root{
            lmcas::numeric::RootMethod::Bisection, controls, root_function.value(), {},
            std::nullopt, std::nullopt, zero.value(), two.value()};
        const auto found = lmcas::numeric::root(root, 15, numerical_context);
        REQUIRE(found && found.value().point && found.value().stop == lmcas::numeric::RootStop::ResidualTolerance);
        const auto root_equal = lmcas::numeric_equal(found.value().point->value, one.value(), numerical_context);
        REQUIRE(root_equal && root_equal.value());
        const auto polynomial = lmcas::parse("(x-1)^2*(x+1)", numerical_context);
        REQUIRE(polynomial);
        const auto complete = lmcas::numeric::roots(polynomial.value(), x.value(), controls,
            std::nullopt, std::nullopt, 30, numerical_context);
        REQUIRE(complete && std::holds_alternative<lmcas::numeric::FiniteRootApproximations>(complete.value()));
        const auto &roots = std::get<lmcas::numeric::FiniteRootApproximations>(complete.value());
        REQUIRE(roots.complete && roots.roots.size() == 2);
        REQUIRE(roots.roots[0].multiplicity + roots.roots[1].multiplicity == 3);
        std::puts("Decimal quadrature, scalar root diagnostics and complete polynomial approximations verified across the SDK");
    }
    {
        lmcas::Context special_context;
        const auto x = lmcas::symbol("x", special_context);
        REQUIRE(x);
        const auto facts = lmcas::Assumptions::create({{x.value(), lmcas::semantics::Property::Real}}, special_context);
        REQUIRE(facts);
        lmcas::Context real_context({}, {}, facts.value());
        const auto gaussian = lmcas::parse("exp(-2*x^2)", real_context);
        REQUIRE(gaussian);
        const auto primitive = lmcas::calculus::antiderivative(gaussian.value(), x.value(), real_context);
        REQUIRE(primitive && primitive.value().kind() == lmcas::semantics::ResultKind::Value);
        const auto derivative = lmcas::calculus::differentiate(primitive.value().expression(), x.value(), real_context);
        REQUIRE(derivative && derivative.value().kind() == lmcas::semantics::ResultKind::Value);
        const auto residual = lmcas::semantics::equivalent(derivative.value().expression(), gaussian.value(), real_context);
        REQUIRE(residual && residual.value().verdict() == lmcas::semantics::Verdict::Proven &&
            residual.value().conditions().empty());
        const auto symbolic = lmcas::parse("approximate(beta(x,y),100)", special_context);
        REQUIRE(symbolic);
        const auto encoded = lmcas::encode(symbolic.value(), special_context);
        REQUIRE(encoded);
        const auto restored = lmcas::decode(encoded.value(), special_context);
        REQUIRE(restored && lmcas::same_structure(symbolic.value(), restored.value()));
        for (const auto &sample : {
            std::pair{"approximate(beta(2,1/3),15)", "2.25"},
            std::pair{"approximate(lambert_w_minus_one(-1/10),15)", "-3.57715206395730"},
            std::pair{"approximate(log(8,2),100)", "3"}}) {
            const auto value = lmcas::parse(sample.first, special_context);
            const auto expected = lmcas::exact(sample.second, special_context);
            REQUIRE(value && expected);
            const auto matches = lmcas::numeric_equal(value.value(), expected.value(), special_context);
            REQUIRE(matches && matches.value());
        }
        std::puts("special-function primitives, multiargument encoding and certified branch values verified across the SDK");
    }
    {
        lmcas::Context setup;
        const auto x = lmcas::symbol("x", setup), y = lmcas::symbol("y", setup);
        REQUIRE(x && y);
        const auto facts = lmcas::Assumptions::create(
            {{x.value(), lmcas::semantics::Property::Real}, {y.value(), lmcas::semantics::Property::Real}}, setup);
        REQUIRE(facts);
        lmcas::Context context({}, {}, facts.value());
        const auto source = lmcas::parse("x+sin(x^3)", context);
        REQUIRE(source);
        const auto partial = lmcas::calculus::antiderivative(source.value(), x.value(), context);
        REQUIRE(partial && partial.value().kind() == lmcas::semantics::ResultKind::Unevaluated);
        const auto derivative = lmcas::calculus::differentiate(partial.value().expression(), x.value(), context);
        REQUIRE(derivative && derivative.value().kind() == lmcas::semantics::ResultKind::Value);
        const auto residual = lmcas::semantics::equivalent(derivative.value().expression(), source.value(), context);
        REQUIRE(residual && residual.value().verdict() == lmcas::semantics::Verdict::Proven &&
            residual.value().conditions().empty());
        const auto coefficient = lmcas::import_binary64(0.30000000000000004, context);
        const auto cube = lmcas::parse("x^3", context);
        REQUIRE(coefficient && cube);
        const auto phase = lmcas::multiply(coefficient.value(), cube.value(), context);
        REQUIRE(phase);
        const auto unresolved = lmcas::apply(lmcas::Function::Sin, phase.value(), context);
        REQUIRE(unresolved);
        const auto task = lmcas::primitive(unresolved.value(), {x.value(), y.value(), lmcas::BindingDomain::Real}, context);
        REQUIRE(task);
        const auto held = lmcas::calculus::antiderivative(task.value(), context);
        REQUIRE(held && held.value().kind() == lmcas::semantics::ResultKind::Unevaluated &&
            lmcas::same_structure(held.value().expression(), task.value()));
        const auto encoded = lmcas::encode(held.value().expression(), context);
        REQUIRE(encoded);
        const auto restored = lmcas::decode(encoded.value(), context);
        REQUIRE(restored && lmcas::same_structure(restored.value(), task.value()));
        const auto free = lmcas::free_variables(restored.value(), context);
        REQUIRE(free && free.value().size() == 1 && lmcas::same_structure(free.value().front(), y.value()));
        std::puts("partial primitive residuals, lexical scope and native payload encoding verified across the SDK");
    }
    {
        lmcas::Context context;
        const auto x = lmcas::symbol("x", context);
        const auto source = lmcas::parse("sin(2*x)-1/2", context);
        REQUIRE(x && source);
        const auto solutions = lmcas::solve::transcendental(source.value(), x.value(), context);
        REQUIRE(solutions);
        const auto *families = std::get_if<lmcas::solve::RealSolutionFamilies>(&solutions.value());
        REQUIRE(families && families->values.size() == 2);
        const auto zero = lmcas::integer(0, context);
        REQUIRE(zero);
        for (const auto &family : families->values) {
            REQUIRE(family.integer_parameters.size() == 1 && family.conditions.empty());
            const auto parameter = lmcas::rule(family.integer_parameters[0], zero.value(), context);
            REQUIRE(parameter);
            const auto point = lmcas::substitute(family.value, parameter.value(), context);
            REQUIRE(point);
            const auto bind = lmcas::rule(x.value(), point.value(), context);
            REQUIRE(bind);
            const auto residual = lmcas::substitute(source.value(), bind.value(), context);
            REQUIRE(residual);
            const auto proof = lmcas::semantics::equivalent(residual.value(), zero.value(), context);
            REQUIRE(proof && proof.value().verdict() == lmcas::semantics::Verdict::Proven &&
                proof.value().conditions().empty());
        }
        const auto exponential = lmcas::parse("exp(2*x)+exp(x)+1", context);
        REQUIRE(exponential);
        const auto substitution = lmcas::algebra::substitution_polynomial(exponential.value(), x.value(), context);
        REQUIRE(substitution && substitution.value());
        const auto coefficients = lmcas::algebra::coefficients(substitution.value()->polynomial,
            substitution.value()->variable, lmcas::algebra::CoefficientDomain::Rational, context);
        REQUIRE(coefficients && coefficients.value() && coefficients.value()->coefficients.size() == 3);
        const auto one = lmcas::integer(1, context);
        REQUIRE(one);
        for (const auto &coefficient : coefficients.value()->coefficients) {
            const auto matches = lmcas::numeric_equal(coefficient, one.value(), context);
            REQUIRE(matches && matches.value());
        }
        const auto factored = lmcas::algebra::factor_transcendental(exponential.value(), x.value(), context);
        REQUIRE(factored && factored.value());
        const auto empty = lmcas::solve::transcendental(exponential.value(), x.value(), context);
        REQUIRE(empty && std::holds_alternative<lmcas::solve::NoRealSolutions>(empty.value()));
        std::puts("real periodic solutions, exponential substitution and exact factor tasks verified across the SDK");
        const auto polynomial = lmcas::parse("x^3-x", context);
        const auto lower = lmcas::integer(-2, context), upper = lmcas::integer(2, context);
        const auto width = lmcas::exact("0.01", context), tolerance = lmcas::exact("1e-20", context);
        REQUIRE(polynomial && lower && upper && width && tolerance);
        const lmcas::numeric::IsolationControls isolation{width.value(), 16, std::nullopt};
        const auto intervals = lmcas::numeric::isolate_roots(polynomial.value(), x.value(), lower.value(),
            upper.value(), isolation, 30, context);
        REQUIRE(intervals && intervals.value().complete && intervals.value().intervals.size() == 3);
        const lmcas::numeric::RootControls refinement{tolerance.value(), tolerance.value(), zero.value(),
            zero.value(), std::nullopt, 100};
        const auto roots = lmcas::numeric::search_roots(polynomial.value(), x.value(), lower.value(),
            upper.value(), isolation, refinement, std::nullopt, 30, context);
        REQUIRE(roots && roots.value().complete && roots.value().unresolved.empty() && roots.value().roots.size() == 3);
        for (const auto &root : roots.value().roots) {
            const auto is_zero = lmcas::numeric_equal(root.absolute_residual, zero.value(), context);
            REQUIRE(is_zero && is_zero.value());
        }
        const auto capped = lmcas::numeric::search_roots(polynomial.value(), x.value(), lower.value(),
            upper.value(), isolation, refinement, 1, 30, context);
        REQUIRE(capped && !capped.value().complete && capped.value().roots.size() == 1 &&
            !capped.value().unresolved.empty());
        std::puts("bounded root isolation, residuals and retained capped intervals verified across the SDK");
    }
    {
        lmcas::Context sampling;
        const auto pulse = lmcas::parse("vector(0,1,0,0)", sampling);
        REQUIRE(pulse);
        const auto spectrum = lmcas::fft::transform(pulse.value(), lmcas::fft::Direction::Forward,
            60, sampling, lmcas::fft::Algorithm::Radix4);
        REQUIRE(spectrum && spectrum.value().child_count() == 4);
        const int real[] = {1, 0, -1, 0}, imaginary[] = {0, -1, 0, 1};
        for (std::size_t i = 0; i < 4; ++i) {
            const auto value = spectrum.value().child(i);
            REQUIRE(value && value.value().kind() == lmcas::ExpressionKind::Complex);
            for (std::size_t component = 0; component < 2; ++component) {
                const auto actual = value.value().child(component);
                const auto expected = lmcas::integer(component ? imaginary[i] : real[i], sampling);
                REQUIRE(actual && expected && actual.value().precision() == 60);
                const auto equal = lmcas::numeric_equal(actual.value(), expected.value(), sampling);
                REQUIRE(equal && equal.value());
            }
        }
        const auto restored = lmcas::fft::transform(spectrum.value(), lmcas::fft::Direction::Inverse, 60, sampling);
        REQUIRE(restored && restored.value().child_count() == 4);
        for (std::size_t i = 0; i < 4; ++i) {
            const auto actual = restored.value().child(i), expected = pulse.value().child(i);
            REQUIRE(actual && expected);
            const auto equal = lmcas::numeric_equal(actual.value(), expected.value(), sampling);
            REQUIRE(equal && equal.value());
        }
        const auto size = lmcas::fft::next_radix4_size(17, sampling);
        REQUIRE(size && size.value() == 64);
        const auto short_input = lmcas::parse("vector(1,2,3)", sampling);
        REQUIRE(short_input);
        const auto padded = lmcas::fft::pad_radix4(short_input.value(), 60, sampling);
        REQUIRE(padded && padded.value().child_count() == 4);
        for (std::size_t i = 0; i < 4; ++i) {
            const auto actual = padded.value().child(i);
            const auto expected = lmcas::integer(i == 3 ? 0 : static_cast<std::int64_t>(i + 1), sampling);
            REQUIRE(actual && expected);
            const auto equal = lmcas::numeric_equal(actual.value(), expected.value(), sampling);
            REQUIRE(equal && equal.value());
        }
        const auto nodes = lmcas::parse("vector(2,0,1)", sampling);
        const auto samples = lmcas::parse("vector(4,0,1)", sampling);
        const auto queries = lmcas::parse("vector(1/2,3/2)", sampling);
        const auto expected = lmcas::parse("vector(1/4,9/4)", sampling);
        REQUIRE(nodes && samples && queries && expected);
        const lmcas::interpolation::Controls controls{lmcas::interpolation::Boundary::Natural,
            std::nullopt, std::nullopt, std::nullopt, std::nullopt};
        const lmcas::interpolation::Problem request{lmcas::interpolation::Method::Lagrange, controls,
            nodes.value(), samples.value(), queries.value()};
        const auto interpolated = lmcas::interpolation::evaluate(request, 60, sampling);
        REQUIRE(interpolated && interpolated.value().child_count() == 2);
        for (std::size_t i = 0; i < 2; ++i) {
            const auto actual = interpolated.value().child(i), target = expected.value().child(i);
            REQUIRE(actual && target && actual.value().precision() == 60);
            const auto equal = lmcas::numeric_equal(actual.value(), target.value(), sampling);
            REQUIRE(equal && equal.value());
        }
        const auto x_axis = lmcas::parse("vector(0,1,3,4)", sampling);
        const auto y_axis = lmcas::parse("vector(-1,0,2,5)", sampling);
        const auto grid = lmcas::parse("matrix(4,4,2,0,8,50,3,1,9,51,29,27,35,77,66,64,72,114)", sampling);
        const auto query_x = lmcas::parse("vector(1/2,2)", sampling), query_y = lmcas::parse("vector(1,3)", sampling);
        const auto grid_expected = lmcas::parse("vector(17/8,26)", sampling);
        REQUIRE(x_axis && y_axis && grid && query_x && query_y && grid_expected);
        const lmcas::interpolation::GridProblem grid_request{lmcas::interpolation::GridMethod::Bicubic,
            x_axis.value(), y_axis.value(), grid.value(), query_x.value(), query_y.value()};
        const auto grid_result = lmcas::interpolation::evaluate_grid(grid_request, 60, sampling);
        REQUIRE(grid_result && grid_result.value().child_count() == 2);
        for (std::size_t i = 0; i < 2; ++i) {
            const auto actual = grid_result.value().child(i), target = grid_expected.value().child(i);
            REQUIRE(actual && target && actual.value().precision() == 60);
            const auto equal = lmcas::numeric_equal(actual.value(), target.value(), sampling);
            REQUIRE(equal && equal.value());
        }
        std::puts("FFT phase/normalization and nonuniform interpolation reproduced independent values across the SDK");
    }
    {
        lmcas::Context optimizer;
        const auto zero = lmcas::integer(0, optimizer), three = lmcas::integer(3, optimizer);
        const auto tolerance = lmcas::parse("1e-50", optimizer);
        REQUIRE(zero && three && tolerance);
        const lmcas::optimization::Controls controls{
            tolerance.value(), zero.value(), 1, 50, 4, std::nullopt};
        lmcas::optimization::Problem problem{
            {zero.value()}, lmcas::optimization::Method::LBFGS, controls, {}, {}, {}, {}};
        std::vector<lmcas::Expression> initial_frame;
        problem.objective = [](const std::vector<lmcas::Expression> &state, lmcas::Context &owner)
            -> lmcas::Outcome<lmcas::Expression> {
            if (state.size() != 1) return lmcas::Failure{lmcas::ErrorCode::InvalidArgument, "objective dimension"};
            auto target = lmcas::integer(3, owner);
            if (!target) return target.error();
            auto difference = lmcas::subtract(state.front(), target.value(), owner);
            if (!difference) return difference.error();
            return lmcas::multiply(difference.value(), difference.value(), owner);
        };
        problem.gradient = [&initial_frame](const std::vector<lmcas::Expression> &state, lmcas::Context &owner)
            -> lmcas::Outcome<std::vector<lmcas::Expression>> {
            if (state.size() != 1) return lmcas::Failure{lmcas::ErrorCode::InvalidArgument, "gradient dimension"};
            if (initial_frame.empty()) initial_frame = state;
            auto target = lmcas::integer(3, owner), two = lmcas::integer(2, owner);
            if (!target) return target.error();
            if (!two) return two.error();
            auto difference = lmcas::subtract(state.front(), target.value(), owner);
            if (!difference) return difference.error();
            auto gradient = lmcas::multiply(two.value(), difference.value(), owner);
            if (!gradient) return gradient.error();
            return std::vector<lmcas::Expression>{std::move(gradient).value()};
        };
        for (const auto method : {lmcas::optimization::Method::LBFGS, lmcas::optimization::Method::GradientDescent}) {
            problem.method = method;
            const auto result = lmcas::optimization::solve(problem, 60, optimizer);
            REQUIRE(result && result.value().stop == lmcas::optimization::Stop::Converged);
            REQUIRE(result.value().iterations == 1 && result.value().state.size() == 1);
            REQUIRE(result.value().residual && result.value().objective);
            REQUIRE(result.value().state.front().precision() == 60);
            const auto state_equal = lmcas::numeric_equal(result.value().state.front(), three.value(), optimizer);
            const auto residual_equal = lmcas::numeric_equal(*result.value().residual, zero.value(), optimizer);
            const auto objective_equal = lmcas::numeric_equal(*result.value().objective, zero.value(), optimizer);
            REQUIRE(state_equal && state_equal.value() && residual_equal && residual_equal.value() &&
                objective_equal && objective_equal.value());
        }
        REQUIRE(initial_frame.size() == 1);
        const auto retained = lmcas::numeric_equal(initial_frame.front(), zero.value(), optimizer);
        REQUIRE(retained && retained.value());
        std::puts("Decimal optimization final-point diagnostics and immutable callback frames verified across the SDK");
    }
    {
        lmcas::Context statistics;
        const auto samples = lmcas::parse("vector(1/3,2/3,2)", statistics);
        const auto one = lmcas::integer(1, statistics);
        REQUIRE(samples && one);
        const auto mean = lmcas::statistics::summarize(
            {lmcas::statistics::Statistic::Mean, samples.value(), {}, {}}, 100, statistics);
        REQUIRE(mean && mean.value().precision() == 100);
        const auto mean_equal = lmcas::numeric_equal(mean.value(), one.value(), statistics);
        REQUIRE(mean_equal && mean_equal.value());
        const auto bin_values = lmcas::parse("vector(0,1/3,2/3,1)", statistics);
        REQUIRE(bin_values);
        const auto histogram = lmcas::statistics::histogram(bin_values.value(), 3, 15, statistics);
        REQUIRE(histogram && histogram.value().counts == (std::vector<std::size_t>{1,1,2}));
        const auto half = lmcas::exact("0.5", statistics), two = lmcas::integer(2, statistics);
        const auto three = lmcas::integer(3, statistics), target = lmcas::exact("0.6875", statistics);
        REQUIRE(half && two && three && target);
        lmcas::probability::Request request{lmcas::probability::Distribution::Beta,
            lmcas::probability::Operation::Cumulative, half.value(), {two.value(), three.value()}, 0, 0, 10000};
        const auto probability = lmcas::probability::evaluate(request, 100, statistics);
        REQUIRE(probability && probability.value().precision() == 100);
        const auto probability_equal = lmcas::numeric_equal(probability.value(), target.value(), statistics);
        REQUIRE(probability_equal && probability_equal.value());
        std::puts("Exact-ratio statistics, integer histogram counts and Beta probability verified across the SDK");
    }
    {
        lmcas::Context random_context;
        auto generator = lmcas::random::Generator::create(UINT64_C(0x0123456789abcdef), random_context);
        REQUIRE(generator);
        auto cloned = generator.value().clone(random_context);
        REQUIRE(cloned);
        auto word = cloned.value().next(random_context);
        REQUIRE(word && word.value() == UINT64_C(0xa2c2a42038d4ec3d));
        auto rate = lmcas::integer(2, random_context);
        REQUIRE(rate);
        auto sample = generator.value().sample({lmcas::random::Distribution::Exponential, {rate.value()}},
            100, random_context);
        REQUIRE(sample && sample.value().precision() == 100);
        auto expected = lmcas::exact(
            "0.8777764051788378450974435580627949538247740334073828540077365646215736123452040438204468973594981480",
            random_context);
        REQUIRE(expected);
        auto agreement = lmcas::numeric_equal(sample.value(), expected.value(), random_context);
        REQUIRE(agreement && agreement.value());
        REQUIRE(generator.value().seed(UINT64_C(0x0123456789abcdef), random_context));
        auto input = lmcas::parse("vector(0,1,2,3,4)", random_context);
        REQUIRE(input);
        auto shuffled = generator.value().shuffled(input.value(), random_context);
        auto order = lmcas::parse("vector(1,0,4,3,2)", random_context);
        REQUIRE(shuffled && order && lmcas::same_structure(shuffled.value(), order.value()));
        std::puts("Owned random SDK: independent stream, p100 exponential sample and immutable shuffle verified");
    }
    {
        namespace la = lmcas::linear_algebra;
        namespace decomp = lmcas::decomposition;
        auto diagonal = lmcas::parse("matrix(2,2,2,0,0,4)", context);
        auto tolerance = lmcas::integer(3, context);
        REQUIRE(diagonal && tolerance);
        auto svd = decomp::svd(diagonal.value(), 100, 100, context);
        auto eigen = decomp::eigen(diagonal.value(), decomp::EigenKind::Symmetric, true, 100, 100, context);
        auto rank = decomp::effective_rank(diagonal.value(), tolerance.value(), 100, 100, context);
        auto zero = lmcas::integer(0, context);
        REQUIRE(svd && eigen && eigen.value().vectors && rank && rank.value() == 1 && zero);
        auto inverse = decomp::pseudoinverse(diagonal.value(), zero.value(), 100, 100, context);
        auto exact_inverse = la::integer_power(diagonal.value(), -1, context);
        REQUIRE(inverse && exact_inverse && exact_inverse.value());
        for (std::size_t i = 0; i < 4; ++i) {
            auto actual = inverse.value().child(i), expected = exact_inverse.value()->child(i);
            REQUIRE(actual && expected);
            auto equal = lmcas::numeric_equal(actual.value(), expected.value(), context);
            REQUIRE(equal && equal.value());
        }
        for (std::size_t i = 0; i < 2; ++i) {
            auto singular = svd.value().singular_values.child(i), expected = diagonal.value().child(3 * (1 - i));
            REQUIRE(singular && expected && singular.value().precision() == 100);
            auto equal = lmcas::numeric_equal(singular.value(), expected.value(), context);
            REQUIRE(equal && equal.value());
            auto eigenvalue = eigen.value().values.child(1 - i);
            REQUIRE(eigenvalue);
            equal = lmcas::numeric_equal(eigenvalue.value(), expected.value(), context);
            REQUIRE(equal && equal.value());
        }
        auto retained = [&]() -> lmcas::Outcome<lmcas::Expression> {
            auto source = lmcas::parse("tensor(vector(2,2),1,2,3,4)", context);
            if (!source) return source.error();
            return lmcas::tensor::slice(source.value(), {0,1}, {2,2}, context);
        }();
        REQUIRE(retained && *retained.value().shape()->dimensions == std::vector<std::size_t>({2,1}));
        auto flat = lmcas::tensor::elements(retained.value(), context);
        auto expected = lmcas::parse("vector(2,4)", context);
        REQUIRE(flat && expected && lmcas::same_structure(flat.value(), expected.value()));
        auto record = lmcas::encode(retained.value(), context);
        REQUIRE(record);
        auto restored = lmcas::decode(record.value(), context);
        REQUIRE(restored && lmcas::same_structure(restored.value(), retained.value()));
        auto contracted = lmcas::tensor::contract(retained.value(), retained.value(), {0,1}, {0,1}, context);
        auto square_sum = lmcas::parse("tensor(vector(1),20)", context);
        REQUIRE(contracted && contracted.value() && square_sum &&
            lmcas::same_structure(*contracted.value(), square_sum.value()));
        std::puts("Structured-array SDK: p100 decompositions, exact inverse and retained strided tensor ownership verified");
    }
    {
        namespace sp = lmcas::sparse;
        auto zero = lmcas::integer(0, context), one = lmcas::integer(1, context), four = lmcas::integer(4, context);
        REQUIRE(zero && one && four);
        auto source = sp::from_triplets(2, 2, {{0,0,one.value()}, {0,0,one.value()},
            {1,0,zero.value()}, {1,1,four.value()}}, context);
        REQUIRE(source && source.value() && source.value()->stored_entries() == 3);
        auto rhs = lmcas::parse("vector(2,8)", context), expected = lmcas::parse("vector(1,2)", context);
        REQUIRE(rhs && expected);
        auto exact = sp::solve(*source.value(), rhs.value(), sp::DirectMethod::Cholesky, context);
        REQUIRE(exact && exact.value() && lmcas::same_structure(*exact.value(), expected.value()));
        auto settings = sp::default_options(2, context);
        REQUIRE(settings);
        settings.value().preconditioner = sp::Preconditioner::Jacobi;
        sp::IterativeProblem problem{sp::IterativeMethod::CG, rhs.value(), std::move(settings).value()};
        auto result = sp::iterative_solve(*source.value(), problem, 100, context);
        REQUIRE(result && result.value().converged && result.value().solution.precision() == 100);
        for (std::size_t i = 0; i < 2; ++i) {
            auto actual = result.value().solution.child(i), wanted = expected.value().child(i);
            REQUIRE(actual && wanted);
            auto equal = lmcas::numeric_equal(actual.value(), wanted.value(), context);
            REQUIRE(equal && equal.value());
        }
        auto residual = lmcas::numeric_equal(result.value().final_residual_norm, zero.value(), context);
        REQUIRE(residual && residual.value());
        std::puts("Sparse SDK: duplicate coalescing, retained zeros, exact LDLT and p100 preconditioned CG verified");
    }
    std::puts("p100 sin(1/3), fused complex cancellation and real-assumption sqrt verified");
    std::puts("p15 principal power retains the FFI exponent; explicit rounding selects the integer branch");
    std::puts("symbolic declarations retain byte names, fixed arity and domain uncertainty across the SDK");
    std::puts("structural rules and explicit named precision verified across the SDK");
    std::puts("signed infinity preserves precision and encoding; extended-real properties and indeterminate forms verified");
    std::puts("scoped integral encoding, exact endpoint integration and free same-name bounds verified");
    std::puts("exact combinatorics, polynomial expansion and real/complex derivatives verified across the SDK");
    std::puts("integer reconstruction bounds, exact matrix elimination and final precision boundaries verified");
    std::puts("repeating rational literals, polynomial gcd and exact stored-value residual certificates verified");
    std::puts("finite-field reconstruction, quotient-space FGLM, exact LU certificates and matrix norms verified");
    std::puts("multivariate exact division, simultaneous evaluation, coefficient projection and exact QR/Cholesky certificates verified");
    std::puts("recursive polynomial gcd, square-free reconstruction, atom restoration, diagonal SVD and exact inertia verified");
    std::puts("rational factor reconstruction, specialized factors, unit ideal witnesses and certified algebraic roots verified");
    std::puts("complete polynomial solutions, structural finite collections and multivariate factor certificates verified");
    std::puts("exact interval boundaries, Boolean set operations and rational inequality holes verified across the SDK");
    std::puts("number-domain rationality certificates and specialized parameter inequality cases verified across the SDK");
    std::puts("spectral multiplicities, exact Jordan residuals and specialized implicit/total differentials verified across the SDK");
    std::puts("typed preimages, unique real inverse derivatives and certified whole-expression final rounding verified across the SDK");
    std::puts("scoped finite/oscillatory limits and condition diagnostics independent of exact rank verified across the SDK");
    std::puts("ordered field derivatives, curl-gradient identity, real continuity and algebraic asymptotes verified across the SDK");
    std::puts("pointwise relation truth, stored payload comparisons, structural membership and logical domains verified across the SDK");
    std::puts("exact rational dimensions, arbitrary-precision unit scales and context-local declarations verified across the SDK");
    std::puts("quantity metadata, exact conversion and independent registry-free decoding verified across the SDK");
    std::puts("bilinear dot, cross, projection and mixed products verified across the SDK");
    std::puts("ordered mixed-shape branches, optional dimensions and inverse circular functions verified across the SDK");
    std::puts("complex principal functions retain high precision, exact component status and signed-zero cut sides across the SDK");
    return 0;
}
