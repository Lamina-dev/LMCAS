#include "profile.hpp"

#ifdef LMCAS_KERNEL_PROFILE
namespace lmcas::detail::profile {
namespace {
thread_local Snapshot counters;
}

Snapshot snapshot() noexcept { return counters; }

void reset() noexcept {
    const auto active = counters.active;
    const auto depth = counters.depth;
    counters = {};
    counters.active = active;
    counters.max_active = active;
    counters.depth = depth;
    counters.max_depth = depth;
}

void count(Event event) noexcept { ++counters.counts[static_cast<std::size_t>(event)]; }

Scope::Scope(Event event) noexcept : index_(static_cast<std::size_t>(event)) {
    count(event);
    if (counters.active[index_]++) ++counters.reentries[index_];
    if (counters.active[index_] > counters.max_active[index_])
        counters.max_active[index_] = counters.active[index_];
    ++counters.depth;
    if (counters.depth > counters.max_depth) counters.max_depth = counters.depth;
}

Scope::~Scope() {
    --counters.active[index_];
    --counters.depth;
}

} // namespace lmcas::detail::profile
#endif
