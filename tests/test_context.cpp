#include "core/execution.hpp"

#include <cstdio>
#include <limits>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

int main() {
    using namespace lmcas;
    using namespace lmcas::detail;
    Budget budget;
    budget.max_steps = 4;
    budget.max_depth = 2;
    budget.max_output_nodes = 3;
    budget.max_integer_bits = 8;
    budget.max_input_bytes = 5;
    budget.max_expansion_terms = 7;
    Context context(budget);
    Execution execution(context);
    CHECK(execution.step(2));
    {
        Recursion outer(execution);
        CHECK(outer);
        Recursion inner(execution);
        CHECK(inner);
        auto exhausted = execution.step();
        CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    }
    CHECK(context.steps_used() == 4);
    CHECK(execution.step(0));
    CHECK(!execution.step(std::numeric_limits<std::size_t>::max()));
    CHECK(context.steps_used() == 4);
    CHECK(execution.nodes(3));
    CHECK(execution.nodes(3));
    CHECK(!execution.nodes(4));
    CHECK(execution.integer_bits(8));
    CHECK(!execution.integer_bits(9));
    CHECK(execution.input_bytes(5));
    CHECK(!execution.input_bytes(6));
    CHECK(execution.terms(7));
    CHECK(!execution.terms(8));
    execution.status(LMMC_DECIMAL_ROUNDED);
    execution.status(LMMC_DECIMAL_INEXACT);
    CHECK(context.numeric_status() == (LMMC_DECIMAL_ROUNDED | LMMC_DECIMAL_INEXACT));

    Context depth_context(budget);
    Execution depth(depth_context);
    {
        Recursion first(depth);
        CHECK(first);
        Recursion second(depth);
        CHECK(second);
        Recursion third(depth);
        CHECK(!third && third.error().code == ErrorCode::ResourceLimit);
    }
    Recursion recovered(depth);
    CHECK(recovered);
    CHECK(depth_context.steps_used() == 4);

    Context cancelled;
    Execution stop(cancelled);
    cancelled.cancel();
    auto cancellation = stop.step();
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    CHECK(cancelled.steps_used() == 0);

    NumericalPolicy invalid;
    invalid.precision = 0;
    Context invalid_context({}, invalid);
    Execution bad(invalid_context);
    auto invalid_result = bad.step();
    CHECK(!invalid_result && invalid_result.error().code == ErrorCode::InvalidArgument);
    CHECK(invalid_context.steps_used() == 0);

    NumericalPolicy narrow;
    narrow.precision = 100;
    narrow.rounding = Rounding::Ceiling;
    narrow.emax = 10;
    narrow.emin = -7;
    narrow.clamp = true;
    Context narrow_context({}, narrow);
    Execution narrow_execution(narrow_context);
    auto decimal = narrow_execution.decimal_context(15);
    CHECK(decimal && decimal.value().precision == 15);
    CHECK(decimal.value().emax == 10 && decimal.value().emin == -7);
    CHECK(decimal.value().round == LMMC_DECIMAL_ROUND_CEILING);
    CHECK(decimal.value().clamp == 1);
    CHECK(narrow_context.numerical().precision == 100);

    Context unlimited;
    Execution unbounded(unlimited);
    CHECK(unbounded.step(10'000'001));
    CHECK(unbounded.nodes(1'000'001));
    CHECK(unbounded.integer_bits(1'000'001));
    CHECK(unbounded.input_bytes(1'048'577));
    CHECK(unbounded.terms(100'001));
    for (std::size_t i = 0; i < 300; ++i) CHECK(unbounded.enter());
    for (std::size_t i = 0; i < 300; ++i) unbounded.leave();
    CHECK(unbounded.step(Budget::unlimited));
    CHECK(unlimited.steps_used() == Budget::unlimited);
    CHECK(unbounded.step());
    CHECK(unbounded.step(Budget::unlimited));
    CHECK(unlimited.steps_used() == Budget::unlimited);
    Outcome<void> wrong_thread;
    std::thread other([&] { wrong_thread = unbounded.step(); });
    other.join();
    CHECK(!wrong_thread && wrong_thread.error().code == ErrorCode::WrongThread);
    unlimited.cancel();
    const auto saturated_cancel = unbounded.step();
    CHECK(!saturated_cancel && saturated_cancel.error().code == ErrorCode::Cancelled);
    CHECK(unlimited.steps_used() == Budget::unlimited);

    Budget finite;
    finite.max_steps = Budget::unlimited - 1;
    Context finite_context(finite);
    Execution edge(finite_context);
    CHECK(edge.step(Budget::unlimited - 2));
    CHECK(!edge.step(2));
    CHECK(edge.step());
    CHECK(finite_context.steps_used() == Budget::unlimited - 1);
    CHECK(!edge.step());
    CHECK(edge.step(0));

    Budget zero;
    zero.max_steps = zero.max_depth = zero.max_output_nodes = zero.max_integer_bits =
        zero.max_input_bytes = zero.max_expansion_terms = 0;
    Context zero_context(zero);
    Execution empty(zero_context);
    CHECK(empty.step(0) && empty.nodes(0) && empty.integer_bits(0) &&
        empty.input_bytes(0) && empty.terms(0));
    CHECK(!empty.step() && !empty.enter() && !empty.nodes(1) && !empty.integer_bits(1) &&
        !empty.input_bytes(1) && !empty.terms(1));
    return 0;
}
