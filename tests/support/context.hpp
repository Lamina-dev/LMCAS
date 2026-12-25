#pragma once

#include <lmcas/context.hpp>

namespace lmcas::test {

inline Budget step_budget(std::size_t steps) {
    Budget budget;
    budget.max_steps = steps;
    return budget;
}

inline Budget aggregate_budget() {
    return step_budget(200'000'000);
}

} // namespace lmcas::test
