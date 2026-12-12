#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <limits>
#include <string>
#include <thread>
#include <type_traits>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
static_assert(!std::is_default_constructible_v<SymbolicFunction>);
static_assert(std::is_nothrow_copy_constructible_v<SymbolicFunction>);

int main() {
    Context context;
    const std::string name{'f', '\0', static_cast<char>(0xff), '"', '\\'};
    auto declaration = [&] {
        Context local;
        return symbolic_function(name, 2, local);
    }();
    auto duplicate = symbolic_function(name, 2, context);
    auto different_arity = symbolic_function(name, 1, context);
    auto different_name = symbolic_function(std::string_view(name.data(), 1), 2, context);
    CHECK(declaration && duplicate && different_arity && different_name);
    CHECK(declaration.value().name() == name && declaration.value().arity() == 2);
    CHECK(same_structure(declaration.value(), duplicate.value()));
    CHECK(structural_hash(declaration.value()) == structural_hash(duplicate.value()));
    CHECK(!same_structure(declaration.value(), different_arity.value()));
    CHECK(!same_structure(declaration.value(), different_name.value()));

    auto one = integer(1, context), zero = integer(0, context), x = symbol("x", context);
    CHECK(one && zero && x);
    auto first = apply(declaration.value(), {one.value(), x.value()}, context);
    auto second = apply(duplicate.value(), {one.value(), x.value()}, context);
    auto reversed = apply(duplicate.value(), {x.value(), one.value()}, context);
    CHECK(first && second && reversed);
    CHECK(same_structure(first.value(), second.value()));
    CHECK(structural_hash(first.value()) == structural_hash(second.value()));
    CHECK(!same_structure(first.value(), reversed.value()));
    CHECK(first.value().kind() == ExpressionKind::Call && first.value().child_count() == 2);
    CHECK(first.value().shape() == Shape{} && !first.value().function());
    CHECK(first.value().symbolic_function() &&
          same_structure(*first.value().symbolic_function(), declaration.value()));

    auto nullary = symbolic_function("", 0, context);
    CHECK(nullary);
    auto leaf = apply(nullary.value(), {}, context);
    CHECK(leaf && leaf.value().child_count() == 0 && leaf.value().symbolic_function()->name().empty());
    auto wrong = apply(nullary.value(), {one.value()}, context);
    CHECK(!wrong && wrong.error().code == ErrorCode::InvalidArgument);
    wrong = apply(declaration.value(), {one.value()}, context);
    CHECK(!wrong && wrong.error().code == ErrorCode::InvalidArgument);
    auto huge = symbolic_function("huge", std::numeric_limits<std::size_t>::max(), context);
    CHECK(huge);
    wrong = apply(huge.value(), {}, context);
    CHECK(!wrong && wrong.error().code == ErrorCode::InvalidArgument);

    auto symbol_bytes = symbol(name, context), empty_symbol = symbol("", context);
    CHECK(symbol_bytes && empty_symbol);
    CHECK(symbol_bytes.value().symbol_name() == name && empty_symbol.value().symbol_name().empty());
    CHECK(!same_structure(symbol_bytes.value(), x.value()));
    auto aggregate = vector({one.value()}, context);
    CHECK(aggregate);
    wrong = apply(different_arity.value(), {aggregate.value()}, context);
    CHECK(!wrong && wrong.error().code == ErrorCode::InvalidArgument);
    auto imaginary = complex(zero.value(), one.value(), context);
    CHECK(imaginary);
    auto complex_argument = apply(different_arity.value(), {imaginary.value()}, context);
    CHECK(complex_argument);
    CHECK(same_structure(complex_argument.value().child(0).value(), imaginary.value()));

    auto sin_declaration = symbolic_function("sin", 1, context);
    CHECK(sin_declaration);
    auto uninterpreted_sin = apply(sin_declaration.value(), {zero.value()}, context);
    auto builtin_sin = apply(Function::Sin, zero.value(), context);
    CHECK(uninterpreted_sin && builtin_sin);
    CHECK(!same_structure(uninterpreted_sin.value(), builtin_sin.value()));
    auto evaluated_sin = approximate(builtin_sin.value(), 15, context);
    auto retained_sin = approximate(uninterpreted_sin.value(), 15, context);
    CHECK(evaluated_sin && retained_sin);
    CHECK(evaluated_sin.value().kind() == ExpressionKind::Number);
    CHECK(retained_sin.value().kind() == ExpressionKind::Approximate);
    CHECK(same_structure(retained_sin.value().child(0).value(), uninterpreted_sin.value()));

    auto numeric_sin = apply(Function::Sin, one.value(), context);
    CHECK(numeric_sin);
    auto with_numeric = apply(declaration.value(), {x.value(), numeric_sin.value()}, context);
    CHECK(with_numeric);
    auto approximated = approximate(with_numeric.value(), 15, context);
    CHECK(approximated && approximated.value().kind() == ExpressionKind::Approximate);
    auto inner = approximated.value().child(0);
    CHECK(inner && inner.value().symbolic_function());
    CHECK(same_structure(*inner.value().symbolic_function(), declaration.value()));
    CHECK(same_structure(inner.value().child(0).value(), x.value()));
    auto numeric_child = inner.value().child(1);
    CHECK(numeric_child && numeric_child.value().precision() == 15);
    auto expected_sin = rational(integer(841470984807897LL, context).value(),
        integer(1000000000000000LL, context).value(), context);
    CHECK(expected_sin);
    auto matches_sin = numeric_equal(numeric_child.value(), expected_sin.value(), context);
    CHECK(matches_sin && matches_sin.value());
    auto approximate_one = approximate(one.value(), 100, context);
    CHECK(approximate_one);
    auto mixed = apply(declaration.value(), {numeric_child.value(), approximate_one.value()}, context);
    CHECK(mixed && mixed.value().precision() == 100);
    CHECK(mixed.value().child(0).value().precision() == 15);
    CHECK(mixed.value().child(1).value().precision() == 100);

    auto wide_declaration = symbolic_function("wide", 300, context);
    CHECK(wide_declaration);
    std::vector<Expression> arguments(300, one.value());
    auto wide = apply(wide_declaration.value(), arguments, context);
    CHECK(wide && wide.value().child_count() == 300);
    Budget budget;
    budget.max_output_nodes = 300;
    Context limited_nodes(budget);
    wrong = apply(wide_declaration.value(), arguments, limited_nodes);
    CHECK(!wrong && wrong.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_steps = 12;
    Context limited_steps(budget);
    wrong = approximate(wide.value(), 15, limited_steps);
    CHECK(!wrong && wrong.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_input_bytes = name.size() - 1;
    Context limited_bytes(budget);
    auto too_long = symbolic_function(name, 2, limited_bytes);
    CHECK(!too_long && too_long.error().code == ErrorCode::ResourceLimit);

    SymbolicFunction moved = std::move(different_name).value();
    CHECK(moved && !different_name.value());
    wrong = apply(different_name.value(), {one.value(), x.value()}, context);
    CHECK(!wrong && wrong.error().code == ErrorCode::InvalidArgument);
    auto movable = symbol("moved", context);
    CHECK(movable);
    Expression saved = std::move(movable).value();
    wrong = apply(different_arity.value(), {movable.value()}, context);
    CHECK(!wrong && wrong.error().code == ErrorCode::InvalidArgument);
    CHECK(saved.symbol_name() == "moved");

    Context cancelled;
    cancelled.cancel();
    auto cancelled_declaration = symbolic_function("f", 0, cancelled);
    CHECK(!cancelled_declaration && cancelled_declaration.error().code == ErrorCode::Cancelled);
    wrong = apply(nullary.value(), {}, cancelled);
    CHECK(!wrong && wrong.error().code == ErrorCode::Cancelled);
    bool shared_identity = false, wrong_thread = false;
    std::thread worker([&] {
        Context local;
        auto other = symbolic_function(name, 2, local);
        auto call = apply(declaration.value(), {one.value(), x.value()}, local);
        shared_identity = other && call && same_structure(declaration.value(), other.value()) &&
                          same_structure(first.value(), call.value());
        auto invalid_context = symbolic_function("f", 0, context);
        wrong_thread = !invalid_context && invalid_context.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(shared_identity && wrong_thread);
    return 0;
}
