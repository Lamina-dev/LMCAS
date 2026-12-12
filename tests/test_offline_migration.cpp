#include "../tools/offline_migration.hpp"

#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <string>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;

std::string old(std::initializer_list<std::string_view> fields) {
    std::string source = "LMCAS_EXPR/1\n";
    for (auto field : fields) source += std::to_string(field.size()) + ":" + std::string(field) + ",";
    return source;
}
Outcome<Expression> converted(std::string_view source, Context &context, const migration::Options &options = {}) {
    auto envelope = migration::migrate(source, "fixture", context, options);
    if (!envelope) return envelope.error();
    auto payload = migration::extract(envelope.value(), context);
    if (!payload) return payload.error();
    return decode(payload.value(), context);
}
Outcome<std::shared_ptr<const Assumptions>> converted_assumptions(
    std::string_view source, Context &context, const migration::Options &options) {
    auto envelope = migration::migrate(source, "fixture", context, options);
    if (!envelope) return envelope.error();
    auto payload = migration::extract(envelope.value(), context);
    if (!payload) return payload.error();
    return Assumptions::decode(payload.value(), context);
}
std::string fixture(const char *directory, const char *name) {
    std::ifstream input(std::string(directory) + "/" + name, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

int main(int argc, char **argv) {
    CHECK(argc == 2);
    Context context;
    const auto exact_source = fixture(argv[1], "exact.expr");
    auto value = converted(exact_source, context);
    auto numerator_value = exact("123456789012345678901234567891", context);
    auto denominator_value = exact("37", context);
    CHECK(numerator_value && denominator_value);
    auto expected = rational(numerator_value.value(), denominator_value.value(), context);
    CHECK(value && expected && same_structure(value.value(), expected.value()));
    auto ordinary_decoder = decode(exact_source, context);
    CHECK(!ordinary_decoder && ordinary_decoder.error().code == ErrorCode::CorruptEncoding);

    const auto stored_source = fixture(argv[1], "stored.expr");
    auto stored = converted(stored_source, context);
    CHECK(stored && stored.value().precision() == 15);
    auto real = export_binary64(stored.value(), context);
    CHECK(real);
    std::uint64_t bits = 0;
    std::memcpy(&bits, &real.value(), sizeof(bits));
    CHECK(bits == UINT64_C(0x3fb999999999999a));
    auto ratio = numbers::rational_parts(stored.value(), context);
    auto numerator = exact("3602879701896397", context), denominator = exact("36028797018963968", context);
    CHECK(ratio && numerator && denominator);
    CHECK(same_structure(ratio.value().numerator, numerator.value()));
    CHECK(same_structure(ratio.value().denominator, denominator.value()));

    for (const auto precision : {"1", "3", "15"}) {
        for (const auto hex : {"3fb999999999999a", "8000000000000000", "0000000000000001", "7fefffffffffffff"}) {
            auto cohort = converted(old({"approx_binary64", hex, precision}), context);
            CHECK(cohort && cohort.value().precision() == std::stoi(precision));
            auto exported = export_binary64(cohort.value(), context);
            CHECK(exported);
            std::memcpy(&bits, &exported.value(), sizeof(bits));
            CHECK(bits == std::stoull(hex, nullptr, 16));
        }
    }
    auto p3 = converted(old({"approx_binary64", "3fb999999999999a", "3"}), context);
    CHECK(p3 && !same_structure(p3.value(), stored.value()));
    auto equal = numeric_equal(p3.value(), stored.value(), context);
    CHECK(equal && equal.value());

    auto binary = converted(old({"add", "2", "approx_binary64", "3ff3c083126e978d", "3", "integer", "2"}), context);
    CHECK(binary && binary.value().kind() == ExpressionKind::NaryAdd);
    auto operand = binary.value().child(0);
    CHECK(operand && operand.value().precision() == 3);
    auto request = converted(old({"function", "approximate", "2", "symbol", "x", "integer", "3"}), context);
    CHECK(request && request.value().kind() == ExpressionKind::Approximate && request.value().precision() == 3);
    auto joint = converted(old({"add", "3",
        "approx_binary64", "412e848000000000", "3",
        "approx_binary64", "3ff0000000000000", "3",
        "approx_binary64", "3ff0000000000000", "15"}), context);
    CHECK(joint && joint.value().child_count() == 3);
    auto joint_value = export_binary64(joint.value(), context);
    CHECK(joint_value && joint_value.value() == 1000002.0);
    auto single = converted(old({"add", "1", "approx_binary64", "3ff3c083126e978d", "3"}), context);
    CHECK(single && single.value().child_count() == 1);
    auto single_value = export_binary64(single.value(), context);
    CHECK(single_value && single_value.value() == 1.2345);

    const std::string binary_name("x\0,\ny", 5);
    auto named = converted(old({"symbol", binary_name}), context);
    CHECK(named && named.value().symbol_name() == binary_name);
    auto projection = converted(old({"function", "real", "1", "symbol", "z"}), context);
    CHECK(projection && projection.value().kind() == ExpressionKind::Call);

    auto binding = converted(fixture(argv[1], "binder.expr"), context);
    CHECK(binding && binding.value().binding_scope());
    CHECK(binding.value().binding_scope()->variable == "x");
    auto free = free_variables(binding.value(), context);
    CHECK(free && free.value().size() == 2);
    CHECK(std::any_of(free.value().begin(), free.value().end(), [](const Expression &x) { return x.symbol_name() == "x"; }));
    CHECK(std::any_of(free.value().begin(), free.value().end(), [](const Expression &x) { return x.symbol_name() == "y"; }));
    auto x = symbol("x", context), y = symbol("y", context);
    CHECK(x && y);
    const auto indefinite_source = old({"integral", "x", "0", "symbol", "x"});
    auto unresolved = converted(indefinite_source, context);
    CHECK(!unresolved && unresolved.error().code == ErrorCode::InvalidArgument);
    CHECK(std::strstr(unresolved.error().message, "needs-disambiguation"));
    const migration::Options real_options{migration::IntegralDomain::Real, "caller selected real calculus"};
    for (const auto domain : {migration::IntegralDomain::Real, migration::IntegralDomain::Complex}) {
        const migration::Options options{domain, "explicit caller choice for fixture"};
        auto indefinite = converted(indefinite_source, context, options);
        auto expected_primitive = primitive(x.value(), {x.value(), x.value(),
            domain == migration::IntegralDomain::Real ? BindingDomain::Real : BindingDomain::Complex}, context);
        CHECK(indefinite && expected_primitive && same_structure(indefinite.value(), expected_primitive.value()));
        CHECK(indefinite.value().kind() == ExpressionKind::Primitive && indefinite.value().child_count() == 2);
        auto indefinite_free = free_variables(indefinite.value(), context);
        CHECK(indefinite_free && indefinite_free.value().size() == 1 && indefinite_free.value()[0].symbol_name() == "x");
        auto replace_point = rule(x.value(), y.value(), context);
        CHECK(replace_point);
        auto substituted = substitute(indefinite.value(), replace_point.value(), context);
        CHECK(substituted);
        auto point = substituted.value().child(1), body = substituted.value().child(0);
        CHECK(point && body && point.value().symbol_name() == "y" && body.value().symbol_name() == "x");
        auto provenance = migration::migrate(indefinite_source, "indefinite", context, options);
        CHECK(provenance && provenance.value().find(options.basis) != std::string::npos);
    }
    auto missing_basis = converted(indefinite_source, context, {migration::IntegralDomain::Real, {}});
    CHECK(!missing_basis && missing_basis.error().code == ErrorCode::InvalidArgument);
    auto replacement = rule(y.value(), x.value(), context);
    CHECK(replacement);
    auto captured = substitute(binding.value(), replacement.value(), context);
    CHECK(captured);
    auto remaining = free_variables(captured.value(), context);
    CHECK(remaining && remaining.value().size() == 1 && remaining.value()[0].symbol_name() == "x");
    CHECK(captured.value().binding_scope()->variable != "x");
    for (const auto type : {"laplace", "inverse_laplace", "fourier", "inverse_fourier", "z"}) {
        auto held = converted(old({"transform", type, "x", "symbol", "x", "symbol", "x"}), context);
        CHECK(held && held.value().kind() == ExpressionKind::Transform);
        auto variables = free_variables(held.value(), context);
        CHECK(variables && variables.value().size() == 1 && variables.value()[0].symbol_name() == "x");
    }
    auto quantified = converted(old({"quantifier", "forall", "x", "set", "1", "symbol", "x",
        "relation", "eq", "symbol", "x", "symbol", "y"}), context);
    CHECK(quantified && quantified.value().kind() == ExpressionKind::Quantifier);
    CHECK(quantified.value().binding_scope()->domain == BindingDomain::Value);
    auto quantified_free = free_variables(quantified.value(), context);
    CHECK(quantified_free && quantified_free.value().size() == 2);
    auto predicate = quantified.value().child(0);
    CHECK(predicate);
    auto local = predicate.value().child(0);
    CHECK(local && local.value().symbol_domain() == SymbolDomain::Value);
    auto builder = converted(old({"set_builder", "x", "set", "1", "symbol", "y",
        "relation", "gt", "symbol", "x", "integer", "0"}), context);
    CHECK(builder && builder.value().kind() == ExpressionKind::SetBuilder);
    auto builder_free = free_variables(builder.value(), context);
    CHECK(builder_free && builder_free.value().size() == 1 && builder_free.value()[0].symbol_name() == "y");
    const migration::Options declaration_options{migration::IntegralDomain::Real,
        "caller declared D and P general values", {"D", "P"}};
    auto symbolic_domains = converted(old({"call", "f", "3", "symbol", "D",
        "quantifier", "forall", "x", "symbol", "D", "symbol", "P",
        "integral", "D", "0", "symbol", "D"}), context, declaration_options);
    CHECK(symbolic_domains);
    auto shared_name = symbolic_domains.value().child(0);
    CHECK(shared_name && shared_name.value().symbol_domain() == SymbolDomain::Value);
    auto symbolic_free = free_variables(symbolic_domains.value(), context);
    CHECK(symbolic_free && symbolic_free.value().size() == 2);
    auto scalar_binding = symbolic_domains.value().child(2);
    CHECK(scalar_binding);
    auto scalar_body = scalar_binding.value().child(0);
    CHECK(scalar_body && scalar_body.value().symbol_domain() == SymbolDomain::Complex);
    const auto opaque_source = old({"call", "f", "2", "call", "P", "0",
        "quantifier", "forall", "x", "set", "1", "integer", "1", "call", "P", "0"});
    auto opaque = converted(opaque_source, context);
    CHECK(opaque);
    auto outside_call = opaque.value().child(0), quantifier_call = opaque.value().child(1);
    CHECK(outside_call && quantifier_call);
    auto inside_call = quantifier_call.value().child(0);
    CHECK(inside_call && outside_call.value().symbolic_function() && inside_call.value().symbolic_function());
    CHECK(same_structure(*outside_call.value().symbolic_function(), *inside_call.value().symbolic_function()));
    CHECK(outside_call.value().symbolic_function()->result_domain() == SymbolDomain::Complex);
    const migration::Options value_call_options{migration::IntegralDomain::Unspecified,
        "caller declared P/0 general-valued", {}, {{"P", 0}}};
    auto value_calls = converted(opaque_source, context, value_call_options);
    CHECK(value_calls);
    auto declared_call = value_calls.value().child(0);
    CHECK(declared_call && declared_call.value().symbolic_function()->result_domain() == SymbolDomain::Value);
    auto unmapped_domain = converted(old({"set_builder", "x", "symbol", "D",
        "relation", "eq", "symbol", "x", "integer", "1"}), context);
    CHECK(!unmapped_domain && unmapped_domain.error().code == ErrorCode::InvalidArgument);
    CHECK(std::strstr(unmapped_domain.error().message, "needs-disambiguation"));
    auto capture_integral = converted(old({"integral", "x", "0", "add", "2",
        "symbol", "x", "symbol", "y"}), context, real_options);
    CHECK(capture_integral);
    auto capture_safe = substitute(capture_integral.value(), replacement.value(), context);
    CHECK(capture_safe && capture_safe.value().binding_scope()->variable != "x");
    auto captured_free = free_variables(capture_safe.value(), context);
    CHECK(captured_free && captured_free.value().size() == 1 && captured_free.value()[0].symbol_name() == "x");

    auto matrix = converted(old({"matrix", "1", "2", "integer", "1", "rational", "1", "3"}), context);
    CHECK(matrix && matrix.value().shape()->rows == 1 && matrix.value().shape()->cols == 2);
    auto quantity = converted(old({"quantity", "1", "length", "1", "1", "rational", "1", "100"}), context);
    CHECK(quantity && quantity.value().kind() == ExpressionKind::Quantity && quantity.value().quantity());
    auto root = converted(old({"root_of", "t", "1", "3", "-2", "1", "0", "1", "1", "1"}), context);
    CHECK(root && root.value().kind() == ExpressionKind::AlgebraicRoot);
    auto root_free = free_variables(root.value(), context);
    CHECK(root_free && root_free.value().empty());
    auto set = converted(old({"set", "2", "integer", "1", "rational", "1", "2"}), context);
    CHECK(set && set.value().kind() == ExpressionKind::FiniteSet && set.value().child_count() == 2);
    auto conditional = converted(old({"piecewise", "1", "integer", "1", "relation", "gt", "symbol", "x", "integer", "0", "1", "integer", "-1"}), context);
    CHECK(conditional && conditional.value().kind() == ExpressionKind::Piecewise);
    auto empty_piecewise = converted(old({"piecewise", "0", "0"}), context);
    CHECK(!empty_piecewise && empty_piecewise.error().code == ErrorCode::CorruptEncoding);
    auto fallback_piecewise = converted(old({"piecewise", "0", "1", "integer", "7"}), context);
    CHECK(!fallback_piecewise && fallback_piecewise.error().code == ErrorCode::CorruptEncoding);
    auto matrix_sum = converted(old({"add", "2", "matrix", "1", "1", "integer", "2",
        "matrix", "1", "1", "integer", "3"}), context);
    CHECK(matrix_sum && matrix_sum.value().shape()->kind == ShapeKind::Matrix);
    CHECK(matrix_sum.value().shape()->rows == 1 && matrix_sum.value().shape()->cols == 1);

    const auto scope_source = fixture(argv[1], "scopes.assumptions");
    auto unresolved_scopes = migration::migrate(scope_source, "scopes.assumptions", context);
    CHECK(!unresolved_scopes && unresolved_scopes.error().code == ErrorCode::InvalidArgument);
    migration::Options declared;
    declared.property_origin = migration::Origin::Declared;
    declared.basis = "caller attests these serialized flags are declared roots";
    auto scopes = migration::migrate(scope_source, "scopes.assumptions", context, declared);
    CHECK(scopes && scopes.value().find(scope_source) != std::string::npos);
    auto scope_payload = migration::extract(scopes.value(), context);
    CHECK(scope_payload);
    auto snapshot = Assumptions::decode(scope_payload.value(), context);
    CHECK(snapshot && snapshot.value()->depth() == 2);
    Context inner({}, {}, snapshot.value());
    auto negative = semantics::query(x.value(), semantics::Property::Negative, inner);
    CHECK(negative && negative.value().verdict() == semantics::Verdict::Proven);
    auto popped = snapshot.value()->pop_scope(context);
    CHECK(popped);
    Context outer({}, {}, popped.value());
    auto positive = semantics::query(x.value(), semantics::Property::Positive, outer);
    CHECK(positive && positive.value().verdict() == semantics::Verdict::Proven);
    CHECK(!Assumptions::decode(scope_source, context));
    for (const auto source : {
        "SCOPE 0\nPARITY x Even\nEND\n",
        "SCOPE 0\nPARITY x Odd\nEND\n",
        "SCOPE 0\nBOUNDED x Bounded\nEND\n",
        "SCOPE 0\nBOUNDED x Unbounded\nEND\n",
        "SCOPE 0\nDEFINITENESS x NegativeDefinite\nEND\n",
        "SCOPE 0\nDEFINITENESS x NegativeSemiDefinite\nEND\n",
        "SCOPE 0\nDEFINITENESS x Indefinite\nEND\n"}) {
        auto selected = declared;
        if (std::strstr(source, "DEFINITENESS")) selected.value_symbols = {"x"};
        auto migrated = migration::migrate(source, "property", context, selected);
        if (!migrated) std::fprintf(stderr, "%s%s\n", source, migrated.error().message);
        CHECK(migrated);
        auto payload = migration::extract(migrated.value(), context);
        CHECK(payload);
        auto facts = Assumptions::decode(payload.value(), context);
        CHECK(facts && !facts.value()->facts().empty());
    }
    const auto bounded_source = fixture(argv[1], "bounded.assumptions");
    auto unresolved_bound = migration::migrate(bounded_source, "bounded", context);
    CHECK(!unresolved_bound && unresolved_bound.error().code == ErrorCode::InvalidArgument);
    CHECK(std::strstr(unresolved_bound.error().message, "needs-disambiguation") != nullptr);
    for (const auto origin : {migration::Origin::Declared, migration::Origin::FiniteDerived}) {
        auto selected = declared;
        selected.bounded_origin = origin;
        selected.basis = origin == migration::Origin::Declared
            ? "source author declared uniform Bounded"
            : "source audit attributes Bounded solely to the retired Finite implication";
        auto migrated = migration::migrate(bounded_source, "bounded", context, selected);
        CHECK(migrated && migrated.value().find(bounded_source) != std::string::npos);
        CHECK(migrated.value().find(selected.basis) != std::string::npos);
        auto facts = converted_assumptions(bounded_source, context, selected);
        CHECK(facts);
        Context chosen({}, {}, facts.value());
        auto bounded = semantics::query(x.value(), semantics::Property::Bounded, chosen);
        auto finite = semantics::query(x.value(), semantics::Property::Finite, chosen);
        CHECK(bounded && finite && finite.value().verdict() == semantics::Verdict::Proven);
        CHECK(bounded.value().verdict() == (origin == migration::Origin::Declared
            ? semantics::Verdict::Proven : semantics::Verdict::Undetermined));
    }
    auto selected = declared;
    selected.bounded_origin = migration::Origin::Derived;
    auto unproved_bound = migration::migrate(bounded_source, "bounded", context, selected);
    CHECK(!unproved_bound && unproved_bound.error().code == ErrorCode::InvalidArgument);
    selected.bounded_origin = migration::Origin::FiniteDerived;
    selected.basis = "historical trace: Finite set Bounded, then Unknown cleared Finite";
    auto stale = converted_assumptions("SCOPE 0\nBOUNDED x Bounded\nEND\n", context, selected);
    CHECK(stale && stale.value()->facts().empty());
    selected.fact_origins.push_back({0, "x", semantics::Property::Bounded, migration::Origin::Declared});
    auto override_bound = converted_assumptions(bounded_source, context, selected);
    CHECK(override_bound);
    Context overridden({}, {}, override_bound.value());
    auto bounded = semantics::query(x.value(), semantics::Property::Bounded, overridden);
    CHECK(bounded && bounded.value().verdict() == semantics::Verdict::Proven);
    selected.fact_origins.push_back(selected.fact_origins.front());
    CHECK(!migration::migrate(bounded_source, "duplicate", context, selected));
    selected = declared;
    selected.basis = {};
    CHECK(!migration::migrate(bounded_source, "missing-basis", context, selected));
    selected = declared;
    selected.property_origin = migration::Origin::Derived;
    selected.fact_origins = {{0, "x", semantics::Property::Positive, migration::Origin::Declared}};
    auto implied_signs = converted_assumptions(
        "SCOPE 0\nSIGN x NonNegative\nSIGN x NonZero\nSIGN x Positive\nEND\n", context, selected);
    CHECK(implied_signs);
    Context sign_context({}, {}, implied_signs.value());
    auto nonnegative = semantics::query(x.value(), semantics::Property::Nonnegative, sign_context);
    CHECK(nonnegative && nonnegative.value().verdict() == semantics::Verdict::Proven);
    auto inherited = migration::migrate(
        "SCOPE 0\nSIGN x Positive\nSCOPE 1\nSIGN x NonNegative\nEND\n", "inherited", context, selected);
    CHECK(!inherited && inherited.error().code == ErrorCode::InvalidArgument);
    selected.fact_origins = {{0, "x", semantics::Property::Even, migration::Origin::Declared}};
    CHECK(converted_assumptions("SCOPE 0\nDOMAIN x Integer\nPARITY x Even\nEND\n", context, selected));
    selected.fact_origins = {{0, "x", semantics::Property::Transcendental, migration::Origin::Declared}};
    auto real_transcendental = converted_assumptions(
        "SCOPE 0\nDOMAIN x Real\nTRANSCENDENTAL x\nEND\n", context, selected);
    CHECK(real_transcendental);
    Context real_context({}, {}, real_transcendental.value());
    auto real_domain = semantics::query(x.value(), semantics::Property::Real, real_context);
    CHECK(real_domain && real_domain.value().verdict() == semantics::Verdict::Proven);

    auto lossy = migration::migrate(fixture(argv[1], "conditional.assumptions"), "conditional", context);
    CHECK(!lossy && lossy.error().code == ErrorCode::InvalidArgument);
    CHECK(std::strstr(lossy.error().message, "precision") != nullptr);
    for (const auto source : {"SCOPE 0\nRELATION x GT 1\nEND\n", "SCOPE 0\nPERIODIC f x approx(0.10000000000000001,3)\nEND\n"}) {
        auto rejected = migration::migrate(source, "lossy", context);
        CHECK(!rejected && rejected.error().code == ErrorCode::InvalidArgument);
    }
    for (const auto source : {"SCOPE 0\n", "SCOPE 1\nEND\n", "SCOPE 0\nEND\nSIGN x Positive\n", "SCOPE 0\nSIGN x Positive extra\nEND\n"}) {
        auto rejected = migration::migrate(source, "malformed", context);
        CHECK(!rejected && rejected.error().code == ErrorCode::CorruptEncoding);
    }
    for (const auto &source : {
        old({"integer", "01"}), old({"integer", "-0"}), old({"rational", "1", "0"}),
        old({"approx_binary64", "7ff0000000000000", "15"}), old({"approx_binary64", "3ff0000000000000", "0"}),
        old({"matrix", "2", "2", "integer", "1"}), old({"function", "not_a_function", "0"}),
        exact_source.substr(0, exact_source.size() - 1), exact_source + "\n"}) {
        auto rejected = migration::migrate(source, "malformed", context);
        CHECK(!rejected && rejected.error().code == ErrorCode::CorruptEncoding);
    }
    auto envelope = migration::migrate(exact_source, "original-path", context);
    CHECK(envelope && envelope.value().find(exact_source) != std::string::npos);
    auto tampered = envelope.value();
    tampered.back() = tampered.back() == '.' ? '!' : '.';
    auto rejected = migration::extract(tampered, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::CorruptEncoding);
    Budget small;
    small.max_input_bytes = 8;
    Context limited(small);
    auto limited_result = migration::migrate(exact_source, "limit", limited);
    CHECK(!limited_result && limited_result.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto stopped = migration::migrate(exact_source, "cancelled", cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return 0;
}
