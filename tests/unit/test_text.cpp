#include <lmcas/text.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/calculus.hpp>

#include <cmath>
#include <initializer_list>
#include <string>

#include "support/check_status.hpp"

namespace {
using namespace lmcas;

std::string framed(std::initializer_list<std::string_view> fields) {
    std::string result;
    for (auto field : fields) result += std::to_string(field.size()) + ":" + std::string(field);
    return result;
}

std::string graph(std::initializer_list<std::string_view> records) {
    return "LMCAS-GRAPH/1;" + framed({std::to_string(records.size())}) +
        framed(records) + framed({std::to_string(records.size() - 1)});
}

} // namespace

int unit_test_text(int, char **) {
    Context context;
    auto decimal = parse("0.10000000000000000000000000000000001", context);
    auto lexical = exact("0.10000000000000000000000000000000001", context);
    CHECK(decimal && lexical && same_structure(decimal.value(), lexical.value()));
    auto arithmetic = parse("-2^2+2^3^2/128", context), zero = integer(0, context);
    CHECK(arithmetic && zero && same_structure(arithmetic.value(), zero.value()));
    auto unknown = parse("undeclared_function(1)", context);
    CHECK(!unknown && unknown.error().code == ErrorCode::UnknownName);
    for (const auto name : {"pi", "e", "phi", "I"}) {
        const auto constant = parse(name, context);
        const auto ordinary = symbol(name, context);
        CHECK(constant && ordinary && !same_structure(constant.value(), ordinary.value()));
        const auto shown = display(ordinary.value(), context);
        CHECK(shown);
        const auto parsed = parse(shown.value(), context);
        CHECK(parsed && same_structure(parsed.value(), ordinary.value()));
        const auto stored = decode(graph({framed({"S", name})}), context);
        CHECK(stored && same_structure(stored.value(), ordinary.value()));
    }
    const auto lower_i = parse("i", context);
    CHECK(lower_i && lower_i.value().symbol_name() == "i");
    const struct { const char *source; const char *expected; } names[] = {
        {"pi", "acos(-1)"}, {"e", "exp(1)"}, {"phi", "(1+sqrt(5))/2"}, {"I", "complex(0,1)"},
        {"sin(pi/6)", "1/2"}, {"cos(pi)", "-1"}, {"exp(log(x))", "exp(ln(x))"},
        {"log2(x)", "log(x,2)"}, {"log(x,-2)", "ln(x)/ln(-2)"}, {"log(x,y)", "ln(x)/ln(y)"},
        {"exp2(x)", "2^x"}, {"pow(x,y)", "x^y"}, {"lgamma(x)", "log_gamma(x)"},
        {"Si(x)", "si(x)"}, {"Ci(x)", "ci(x)"}, {"Ei(x)", "ei(x)"},
        {"E1(x)", "e1(x)"},
        {"re(z)", "real_part(z)"}, {"im(z)", "imag_part(z)"}, {"conj(z)", "conjugate(z)"},
        {"sum(k,1,4,log(k,-2))", "sum(k,1,4,ln(k)/ln(-2))"},
        {"sum(k,1,4,log(k,2))", "sum(k,1,4,log2(k))"},
        {R"(transform("laplace",e,s,e))", R"(transform("laplace",symbol("e"),s,symbol("e")))"},
        {R"(set_builder(pi,finite_set(pi),relation("gt",pi,0)))",
         R"(set_builder(symbol("pi"),finite_set(acos(-1)),relation("gt",symbol("pi"),0)))"},
        {"lambert_w_negative_one(x)", "lambert_w_minus_one(x)"},
        {"integral(pi,0,pi,pi)", R"(integral(symbol("pi"),0,acos(-1),symbol("pi")))"},
        {"sum(e,1,3,(-1)^e)", R"(sum(symbol("e"),1,3,(-1)^symbol("e")))"},
        {R"(derivative("real",phi,phi,phi^2))", R"(derivative("real",symbol("phi"),(1+sqrt(5))/2,symbol("phi")^2))"},
        {"integral(pi,0,1,integral(e,0,pi,e+pi))+pi",
         R"(integral(symbol("pi"),0,1,integral(symbol("e"),0,symbol("pi"),symbol("e")+symbol("pi")))+acos(-1))"},
    };
    for (const auto &test : names) {
        const auto parsed = parse(test.source, context), expected = parse(test.expected, context);
        CHECK(parsed && expected && same_structure(parsed.value(), expected.value()));
    }
    for (const auto source : {"log()", "log(1,2,3)", "ln(2,3)", "log2(x,y)", "exp2()", "pow(x)",
                              "Si(x,y)", "im()", "conj(x,y)", "lgamma()", "sum(k,1,2,log())"}) {
        const auto invalid = parse(source, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    }
    for (const auto source : {"x^(2/3)", "x^(-8/3)", "(-1)^n", "(-2.5)^n", "(3/4)^n", "(-2/3)^n",
                              "x/(2/3)", "x*(-2/3)", "sum(k,1,3,(-1)^k)"}) {
        const auto parsed = parse(source, context);
        CHECK(parsed);
        const auto shown = display(parsed.value(), context);
        CHECK(shown);
        const auto restored = parse(shown.value(), context);
        CHECK(restored && same_structure(restored.value(), parsed.value()));
    }
    for (auto source : {"matrix_exp(x)", "matrix_exponential(x)", "MatrixExp(x)"}) {
        const auto retired = parse(source, context);
        CHECK(!retired && retired.error().code == ErrorCode::UnknownName);
    }
    for (auto invalid : {"", ".", "1e", "1e+", "1 2", "x(", "(x", "1+", "complex(1)",
                         "approximate(x,0)", "matrix(2,2,1,2)", "rational(1.5,2)"}) {
        CHECK(!parse(invalid, context));
    }

    for (auto sign : {InfinitySign::Negative, InfinitySign::Positive}) {
        auto expected = infinity(sign, context);
        CHECK(expected);
        const auto source = sign == InfinitySign::Negative ? "infinity(-1)" : "infinity(1)";
        auto parsed = parse(source, context);
        CHECK(parsed && same_structure(parsed.value(), expected.value()));
        auto shown = display(expected.value(), context);
        CHECK(shown && shown.value() == source);
    }
    auto infinity_name = parse("infinity", context);
    CHECK(infinity_name && infinity_name.value().symbol_name() == "infinity");
    auto selected_sign = parse("infinity(2-3)", context);
    auto negative_infinity = infinity(InfinitySign::Negative, context);
    CHECK(selected_sign && negative_infinity &&
          same_structure(selected_sign.value(), negative_infinity.value()));
    for (auto source : {"infinity()", "infinity(0)", "infinity(2)", "infinity(1/2)",
                        "infinity(x)", "infinity(1,1)", "infinity(infinity(1))",
                        "approximate(x,infinity(1))"}) {
        auto rejected = parse(source, context);
        CHECK(!rejected && rejected.error().code == ErrorCode::InvalidArgument);
    }

    auto rounded = parse("approximate(1.2345,3)", context);
    CHECK(rounded && rounded.value().precision() == 3);
    auto mixed = parse("matrix(1,3,1,approximate(1,6),approximate(1,35))", context);
    CHECK(mixed);
    auto marked = display(mixed.value(), context, DisplayStyle::WithPrecision);
    CHECK(marked && marked.value() == "matrix(1,3,1,1[p=6],1[p=35])");
    auto plain = display(mixed.value(), context);
    CHECK(plain && plain.value() == "matrix(1,3,1,1,1)");
    for (auto source : {
             "approximate(1.2345,precision=3)",
             "approximate(value=1.2345,precision=3)",
             "approximate(precision=3,value=1.2345)",
             "approximate( precision = 1+2, value = 1.2345 )",
             "approximate(1.2345,6/2)", "approximate(1.2345,3.00)",
             "approximate(1.2345,+3)", "approximate(1.2345,2^2-1)",
             "approximate(1.2345,approximate(3,15))",
             "approximate(1.2345,complex(3,0))",
             "approximate(1.2345,complex(approximate(3,15),approximate(-0.0,15)))",
             "approximate(value=1.2345,precision=complex(complex(3,0),complex(0,0)))"}) {
        auto result = parse(source, context);
        CHECK(result && same_structure(result.value(), rounded.value()));
    }
    auto named_symbol = parse("approximate(value,precision=3)", context);
    CHECK(named_symbol && named_symbol.value().precision() == 3);
    auto symbol_child = named_symbol.value().child(0);
    CHECK(symbol_child && symbol_child.value().symbol_name() == "value");
    for (auto source : {"approximate(x,9007199254740993)",
                        "approximate(precision=9007199254740992+1,value=x)",
                        "approximate(x,approximate(9007199254740993,20))"}) {
        auto result = parse(source, context);
        CHECK(result && result.value().precision() == INT64_C(9007199254740993));
    }
    for (auto source : {
             "approximate()", "approximate(x)", "approximate(value=x)", "approximate(precision=3)",
             "approximate(x,3,4)", "approximate(x,precision=3,precision=4)",
             "approximate(x,value=x)", "approximate(value=x,value=x)",
             "approximate(precision=3,precision=4)", "approximate(x,digits=3)",
             "approximate(digits=3,value=x)", "approximate(value=x,3)",
             "approximate(precision=3,x)", "approximate(x,0)", "approximate(x,-1)",
             "approximate(x,-9223372036854775808)", "approximate(x,-0.0)",
             "approximate(x,1/2)", "approximate(x,3.0000000000000000001)",
             "approximate(x,approximate(3.1,15))", "approximate(x,p)",
             "approximate(x,complex(3,1))", "approximate(x,vector(3))",
             "approximate(x,complex(3,approximate(0.1,15)))",
             "approximate(x,)", "approximate(value=,precision=3)"}) {
        auto result = parse(source, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    for (auto source : {"approximate(x,9223372036854775808)",
                        "approximate(x,-9223372036854775809)",
                        "approximate(x,approximate(9223372036854775808,20))"}) {
        auto result = parse(source, context);
        CHECK(!result && result.error().code == ErrorCode::NumericalRange);
    }
    const struct {
        const char *source;
        ErrorCode code;
    } evaluation_errors[] = {
        {"approximate(precision=1/0,value=undeclared_function(1))", ErrorCode::Domain},
        {"approximate(value=undeclared_function(1),precision=1/0)", ErrorCode::UnknownName},
        {"approximate(precision=0,value=1/0)", ErrorCode::Domain},
        {"approximate(precision=1/2,value=1/0)", ErrorCode::Domain},
        {"approximate(precision=9223372036854775808,value=1/0)", ErrorCode::Domain},
        {"approximate(digits=3,value=1/0)", ErrorCode::Domain},
        {"approximate(value=x,value=1/0)", ErrorCode::Domain},
        {"approximate(value=x,1/0)", ErrorCode::Domain},
        {"approximate(x,3,1/0)", ErrorCode::Domain},
        {"approximate(x,3,4,1/0)", ErrorCode::Domain},
        {"approximate(1/0)", ErrorCode::Domain},
    };
    for (const auto &test : evaluation_errors) {
        auto result = parse(test.source, context);
        CHECK(!result && result.error().code == test.code);
    }
    const std::string_view first_argument = "3^257", second_argument = "1+2";
    Context argument_work;
    CHECK(parse(first_argument, argument_work));
    CHECK(parse(second_argument, argument_work));
    const std::string_view duplicate_call = "approximate(value=3^257,value=1+2)";
    Budget once_budget;
    // The budget covers one expensive argument evaluation and binding overhead.
    once_budget.max_steps = argument_work.steps_used() + argument_work.steps_used() / 2 + duplicate_call.size();
    Context once(once_budget);
    auto duplicate = parse(duplicate_call, once);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);

    for (auto input : {"round_result(x/3,15)", "round_result(-sin(x),3)"}) {
        auto value = parse(input, context);
        CHECK(value && value.value().kind() == ExpressionKind::RoundResult);
        auto bytes = encode(value.value(), context);
        CHECK(bytes);
        auto restored = decode(bytes.value(), context);
        CHECK(restored && same_structure(restored.value(), value.value()));
        auto shown_boundary = display(restored.value(), context);
        CHECK(shown_boundary);
        auto parsed_boundary = parse(shown_boundary.value(), context);
        CHECK(parsed_boundary && same_structure(parsed_boundary.value(), value.value()));
    }
    auto final_boundary = parse("round_result(x/3,15)", context);
    auto working_boundary = parse("approximate(x/3,15)", context);
    CHECK(final_boundary && working_boundary && !same_structure(final_boundary.value(), working_boundary.value()));
    for (const auto source : {"evalf(x/3,15)", R"(evalf(x/3,15,"final"))",
                              R"(evalf(mode="final",precision=15,value=x/3))"}) {
        const auto parsed = parse(source, context);
        CHECK(parsed && same_structure(parsed.value(), final_boundary.value()));
    }
    const auto stepped = parse(R"(evalf(x/3,15,mode="step"))", context);
    CHECK(stepped && same_structure(stepped.value(), working_boundary.value()));
    for (const auto source : {"evalf(x)", R"(evalf(x,15,"other"))", R"(evalf(x,15,"step",mode="final"))"}) {
        const auto result = parse(source, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    for (auto invalid : {"round_result(x)", "round_result(x,0)", "round_result(x,3,4)"})
        CHECK(!parse(invalid, context));

    auto cohort = exact("1.00", context), one = integer(1, context);
    CHECK(cohort && one);
    auto wire = encode(cohort.value(), context), canonical = encode(one.value(), context);
    CHECK(wire && canonical && wire.value() != canonical.value());
    CHECK(wire.value().find("LMCAS-GRAPH/1;") == 0);
    auto decoded = decode(wire.value(), context);
    CHECK(decoded && same_structure(decoded.value(), one.value()));
    auto reencoded = encode(decoded.value(), context);
    CHECK(reencoded && reencoded.value() == wire.value());
    auto shown = display(cohort.value(), context);
    CHECK(shown && shown.value() != wire.value());
    CHECK(!decode(shown.value(), context));
    CHECK(!parse(wire.value(), context));

    for (auto input : {"-0.00", "1.2300", "1e-20"}) {
        auto value = exact(input, context);
        CHECK(value);
        auto bytes = encode(value.value(), context);
        CHECK(bytes);
        auto restored = decode(bytes.value(), context);
        CHECK(restored && same_structure(value.value(), restored.value()));
        auto bytes_again = encode(restored.value(), context);
        CHECK(bytes_again && bytes_again.value() == bytes.value());
    }
    for (double input : {0.1, -0.0, 1.2345678901234567}) {
        auto value = import_binary64(input, context);
        CHECK(value);
        auto bytes = encode(value.value(), context);
        CHECK(bytes);
        auto restored = decode(bytes.value(), context);
        CHECK(restored && same_structure(value.value(), restored.value()));
        auto output = export_binary64(restored.value(), context);
        CHECK(output && output.value() == input && std::signbit(output.value()) == std::signbit(input));
        auto bytes_again = encode(restored.value(), context);
        CHECK(bytes_again && bytes_again.value() == bytes.value());
    }

    auto x = symbol("x", context);
    CHECK(x);
    std::string all_bytes;
    for (unsigned int byte = 0; byte < 256; ++byte) all_bytes.push_back(static_cast<char>(byte));
    for (const auto &name : {std::string(), std::string("a b"), std::string("a\"\\"),
                            std::string("a\0b", 3), all_bytes, std::string("_a1")}) {
        auto value = symbol(name, context);
        CHECK(value && value.value().symbol_name() == name);
        auto text = display(value.value(), context);
        CHECK(text);
        auto parsed = parse(text.value(), context);
        CHECK(parsed && parsed.value().symbol_name() == name);
        auto bytes = encode(value.value(), context);
        CHECK(bytes);
        auto copy = decode(bytes.value(), context);
        CHECK(copy && copy.value().symbol_name() == name);
        auto again = encode(copy.value(), context);
        CHECK(again && again.value() == bytes.value());
        for (std::size_t arity : {std::size_t(0), std::size_t(2)}) {
            auto function = symbolic_function(name, arity, context);
            CHECK(function);
            std::vector<Expression> arguments;
            if (arity) arguments = {x.value(), cohort.value()};
            auto call = apply(function.value(), std::move(arguments), context);
            CHECK(call);
            text = display(call.value(), context);
            CHECK(text);
            parsed = parse(text.value(), context);
            CHECK(parsed && same_structure(parsed.value(), call.value()));
            CHECK(parsed.value().symbolic_function() && !parsed.value().function());
            CHECK(parsed.value().symbolic_function()->name() == name);
            CHECK(parsed.value().symbolic_function()->arity() == arity);
            bytes = encode(call.value(), context);
            CHECK(bytes);
            copy = decode(bytes.value(), context);
            CHECK(copy && same_structure(copy.value(), call.value()));
            again = encode(copy.value(), context);
            CHECK(again && again.value() == bytes.value());
        }
    }
    auto escaped = symbol(std::string("\0\"\\\n\xff", 5), context);
    CHECK(escaped);
    shown = display(escaped.value(), context);
    CHECK(shown && shown.value() == R"(symbol("\x00\"\\\x0A\xFF"))");
    auto hex = parse(R"(symbol("\x0a\xFF0"))", context);
    CHECK(hex && hex.value().symbol_name() == std::string("\n\xff" "0", 3));
    shown = display(x.value(), context);
    CHECK(shown && shown.value() == "x");
    auto quoted_identifier = parse(R"(symbol("x"))", context);
    CHECK(quoted_identifier && same_structure(quoted_identifier.value(), x.value()));
    for (auto invalid : {R"(symbol("\q"))", R"(symbol("\x"))", R"(symbol("\x1"))",
                         R"(symbol("\xGG"))", "symbol(\"abc\\", "symbol(\"abc",
                         R"(symbol(x))", R"(symbol("x",1))", R"(call("f"))",
                         R"(call("f",-1))", R"(call("f",1.0,x))", R"(call("f",1))",
                         R"(call("f",0,x))", R"(call("f",1,vector(x)))",
                         R"(call("f",1,))", R"(call("f",0,))", R"(call("\q",0))",
                         R"(call("f",999999999999999999999999999999999999))"}) {
        auto result = parse(invalid, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    for (auto invalid : {R"(symbol("\q"))", R"(symbol("\x"))", R"(symbol("\x1"))",
                         "symbol(\"abc\\", "symbol(\"abc"}) {
        auto result = parse(invalid, context);
        const std::size_t expected = std::string_view(invalid).find('q') != std::string_view::npos ? 9 :
            std::string_view(invalid).find(')') != std::string_view::npos ?
                std::string_view(invalid).rfind('"') : std::string_view(invalid).size();
        CHECK(!result && result.error().offset == expected);
    }
    auto builtin = parse("sin(x)", context);
    auto symbolic = parse(R"(call("sin",1,x))", context);
    CHECK(builtin && symbolic && !same_structure(builtin.value(), symbolic.value()));
    auto builtin_wire = encode(builtin.value(), context);
    auto symbolic_wire = encode(symbolic.value(), context);
    CHECK(builtin_wire && builtin_wire.value() == graph({framed({"S", "x"}), framed({"F", "sin", "1", "0"})}));
    CHECK(symbolic_wire && symbolic_wire.value() == graph({framed({"S", "x"}), framed({"U", "sin", "1", "1", "0"})}));
    auto nullary = parse(R"(call("",0))", context);
    CHECK(nullary && nullary.value().child_count() == 0);
    shown = display(nullary.value(), context);
    CHECK(shown && shown.value() == R"(call("",0))");
    auto many_source = std::string(R"(call("many",300)");
    for (int i = 0; i < 300; ++i) many_source += ",x";
    many_source += ")";
    auto many = parse(many_source, context);
    CHECK(many && many.value().child_count() == 300);
    auto many_wire = encode(many.value(), context);
    CHECK(many_wire);
    auto many_copy = decode(many_wire.value(), context);
    CHECK(many_copy && same_structure(many.value(), many_copy.value()));
    auto raw_wire = graph({framed({"S", "x"}), framed({"+", "2", "0", "0"}),
                           framed({"U", "f", "2", "2", "1", "0"})});
    auto raw = decode(raw_wire, context);
    CHECK(raw);
    auto raw_child = raw.value().child(0);
    CHECK(raw_child && raw_child.value().child_count() == 2);
    reencoded = encode(raw.value(), context);
    CHECK(reencoded && reencoded.value() == raw_wire);
    auto precise = parse(R"(call("f",2,approximate(1.2345,3),approximate(1,15)))", context);
    CHECK(precise);
    auto precise_wire = encode(precise.value(), context);
    CHECK(precise_wire);
    auto precise_copy = decode(precise_wire.value(), context);
    CHECK(precise_copy);
    auto first = precise_copy.value().child(0), second = precise_copy.value().child(1);
    CHECK(first && second && first.value().precision() == 3 && second.value().precision() == 15);
    reencoded = encode(precise_copy.value(), context);
    CHECK(reencoded && reencoded.value() == precise_wire.value());
    for (auto malformed : {
             graph({framed({"U"})}), graph({framed({"U", "f"})}),
             graph({framed({"U", "f", "0"})}), graph({framed({"U", "f", "-1", "0"})}),
             graph({framed({"U", "f", "00", "0"})}),
             graph({framed({"U", "f", "999999999999999999999999999999999999", "0"})}),
             graph({framed({"U", "f", "1", "0"})}), graph({framed({"U", "f", "0", "0", "extra"})}),
             graph({framed({"U", "f", "0", "1", "0"})}), graph({framed({"F", "f", "0"})}),
             graph({framed({"S", "x"}), framed({"U", "f", "0", "1", "0"})}),
             graph({framed({"S", "x"}), framed({"V", "1", "0"}), framed({"U", "f", "1", "1", "1"})})}) {
        auto corrupt = decode(malformed, context);
        CHECK(!corrupt && corrupt.error().code == ErrorCode::CorruptEncoding);
    }
    const auto binary_log = graph({framed({"S", "x"}), framed({"S", "y"}), framed({"F", "log", "2", "0", "1"})});
    const auto saved_log = decode(binary_log, context);
    CHECK(saved_log && saved_log.value().function() == Function::Log);
    const auto saved_log_wire = encode(saved_log.value(), context);
    CHECK(saved_log_wire && saved_log_wire.value() == binary_log);
    for (const auto &record : {framed({"MatrixExp", "0"}), framed({"Z", "0"}),
                               framed({"45", "0"}), framed({"F", "45", "0"}),
                               framed({"F", "log", "1", "0"}), framed({"F", "Si", "1", "0"}),
                               framed({"F", "matrix_exp", "1", "0"}),
                               framed({"F", "matrix_exponential", "1", "0"}),
                               framed({"F", "MatrixExp", "1", "0"})}) {
        const auto corrupt = decode(graph({framed({"S", "x"}), record}), context);
        CHECK(!corrupt && corrupt.error().code == ErrorCode::CorruptEncoding);
    }
    for (auto reference : {"1", "2", "00", "-1", "999999999999999999999999999999999999"}) {
        const auto corrupt = decode(graph({framed({"S", "x"}), framed({"~", "1", reference})}), context);
        CHECK(!corrupt && corrupt.error().code == ErrorCode::CorruptEncoding);
    }
    const auto declared_retired_name = parse(R"(call("matrix_exp",1,x))", context);
    CHECK(declared_retired_name && declared_retired_name.value().symbolic_function());
    const auto declared_wire = encode(declared_retired_name.value(), context);
    CHECK(declared_wire);
    const auto declared_copy = decode(declared_wire.value(), context);
    CHECK(declared_copy && same_structure(declared_copy.value(), declared_retired_name.value()));
    const auto real_complex = decode(graph({framed({"N", "N1I1:1"}), framed({"N", "N1I1:0"}),
                                           framed({"C", "2", "0", "1"})}), context);
    CHECK(real_complex && real_complex.value().kind() == ExpressionKind::Complex);
    const auto same_value = numeric_equal(real_complex.value(), one.value(), context);
    CHECK(same_value && same_value.value());
    const auto duplicate_set = decode(graph({framed({"S", "x"}), framed({"E", "2", "0", "0"})}), context);
    CHECK(duplicate_set && duplicate_set.value().kind() == ExpressionKind::FiniteSet &&
        duplicate_set.value().child_count() == 1);
    const auto ordered_set = parse("finite_set(x,y)", context);
    CHECK(ordered_set);
    const auto first_key = ordered_set.value().child(0), second_key = ordered_set.value().child(1);
    CHECK(first_key && second_key);
    const auto reversed_set = decode(graph({framed({"S", first_key.value().symbol_name()}),
        framed({"S", second_key.value().symbol_name()}), framed({"E", "2", "1", "0"})}), context);
    CHECK(reversed_set && same_structure(reversed_set.value(), ordered_set.value()));
    for (std::size_t size = 0; size < symbolic_wire.value().size(); ++size) {
        auto truncated = decode(std::string_view(symbolic_wire.value()).substr(0, size), context);
        CHECK(!truncated && truncated.error().code == ErrorCode::CorruptEncoding);
    }
    auto pair = add(x.value(), x.value(), context);
    CHECK(pair);
    auto dag = multiply(pair.value(), pair.value(), context);
    CHECK(dag);
    auto dag_wire = encode(dag.value(), context);
    CHECK(dag_wire && dag_wire.value().find("LMCAS-GRAPH/1;1:3") == 0);
    auto dag_copy = decode(dag_wire.value(), context);
    CHECK(dag_copy && same_structure(dag.value(), dag_copy.value()));
    reencoded = encode(dag_copy.value(), context);
    CHECK(reencoded && reencoded.value() == dag_wire.value());
    for (auto source : {"complex(x,approximate(1.25,3))", "vector(x,1/3,-0.00)",
                        "matrix(2,2,x,1,2,approximate(3,8))", "approximate(x/x,15)", "x^(1/3)",
                        "matrix(0,0)", "matrix(0,3)", "matrix(3,0)",
                        "sin(1/x)", "sqrt(x^2)", "ln(x)", "log10(100)", "exp(cos(x))", "abs(x)"}) {
        auto value = parse(source, context);
        CHECK(value);
        auto bytes = encode(value.value(), context);
        CHECK(bytes);
        auto copy = decode(bytes.value(), context);
        CHECK(copy && same_structure(value.value(), copy.value()));
    }
    for (auto source : {"matrix(0,0)", "matrix(0,3)", "matrix(3,0)"}) {
        auto value = parse(source, context);
        CHECK(value);
        auto shown = display(value.value(), context);
        CHECK(shown && shown.value() == source);
        auto roundtrip = parse(shown.value(), context);
        CHECK(roundtrip && same_structure(value.value(), roundtrip.value()));
    }

    for (auto source : {"integral(x,0,x,x)", "integral(x,0,1,integral(x,x,2,x))",
                        R"(integral(symbol(""),0,1,symbol("")))",
                        R"(integral(symbol("a\x00\xff"),0,1,symbol("a\x00\xff")))"}) {
        auto value = parse(source, context);
        CHECK(value && value.value().kind() == ExpressionKind::Integral);
        CHECK(value.value().child_count() == 3 && value.value().binding_scope()->body_child == 0);
        auto bytes = encode(value.value(), context);
        CHECK(bytes);
        auto copy = decode(bytes.value(), context);
        CHECK(copy && same_structure(value.value(), copy.value()));
        auto shown = display(copy.value(), context);
        CHECK(shown);
        auto restored = parse(shown.value(), context);
        CHECK(restored && same_structure(value.value(), restored.value()));
    }
    for (auto source : {"integral(1,0,1,x)", "integral(x,0,1)", "integral(x,0,1,vector(x))",
                        "integral(x,vector(0),1,x)"}) {
        auto invalid = parse(source, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    }
    auto bound_x = symbol("x", context);
    CHECK(bound_x);
    auto outer_facts = Assumptions::create({{bound_x.value(), semantics::Property::Nonzero, false}}, context);
    CHECK(outer_facts);
    Context outer({}, {}, outer_facts.value());
    auto scoped_text = parse("integral(x,0,1,1/x)", outer);
    CHECK(scoped_text);
    auto free_text = parse("1/x", outer);
    CHECK(!free_text && free_text.error().code == ErrorCode::Domain);
    for (const auto &record : {framed({"I", "x", "2", "0", "1"}),
                               framed({"I", "x", "3", "0", "0", "1", "trailing"})}) {
        auto corrupt = decode(graph({framed({"N", "N1I1:0"}), framed({"N", "N1I1:1"}), record}), context);
        CHECK(!corrupt && corrupt.error().code == ErrorCode::CorruptEncoding);
    }

    for (std::size_t size = 0; size < dag_wire.value().size(); ++size) {
        auto truncated = decode(std::string_view(dag_wire.value()).substr(0, size), context);
        CHECK(!truncated && truncated.error().code == ErrorCode::CorruptEncoding);
    }
    for (auto malformed : {"old:1", "LMCAS-GRAPH/0;1:0", "LMCAS-GRAPH/1;01:1", "LMCAS-GRAPH/1;1:0",
                           "LMCAS-GRAPH/1;1:19:1:+1:11:01:0", // self-reference
                           "LMCAS-GRAPH/1;1:26:1:S1:x6:1:S1:y1:1", // unreachable leaf
                           "LMCAS-GRAPH/1;1:16:1:Q1:x1:0"}) {
        auto corrupt = decode(malformed, context);
        CHECK(!corrupt && corrupt.error().code == ErrorCode::CorruptEncoding);
    }
    CHECK(!decode(dag_wire.value() + "x", context));

    Budget budget;
    budget.max_output_nodes = 2;
    Context small_call(budget);
    auto limited_call = parse(R"(call("f",2,x,y))", small_call);
    CHECK(!limited_call && limited_call.error().code == ErrorCode::ResourceLimit);
    limited_call = decode(raw_wire, small_call);
    CHECK(!limited_call && limited_call.error().code == ErrorCode::ResourceLimit);
    budget.max_steps = 10;
    Context short_output(budget);
    auto limited_text = display(escaped.value(), short_output);
    CHECK(!limited_text && limited_text.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_output_nodes = 6;
    Context fewer_nodes(budget);
    auto excessive = decode(dag_wire.value(), fewer_nodes);
    CHECK(!excessive && excessive.error().code == ErrorCode::ResourceLimit);
    budget.max_output_nodes = 100;
    budget.max_depth = 2;
    Context shallow(budget);
    excessive = decode(dag_wire.value(), shallow);
    CHECK(!excessive && excessive.error().code == ErrorCode::ResourceLimit);
    budget.max_depth = 256;
    budget.max_input_bytes = 1;
    Context short_input(budget);
    CHECK(!decode(dag_wire.value(), short_input));
    CHECK(!parse("123", short_input));
    // Output size is not governed by the input byte bound.
    CHECK(display(dag.value(), short_input));
    CHECK(encode(dag.value(), short_input));
    Context cancelled;
    cancelled.cancel();
    auto cancelled_result = decode(dag_wire.value(), cancelled);
    CHECK(!cancelled_result && cancelled_result.error().code == ErrorCode::Cancelled);
    return 0;
}
