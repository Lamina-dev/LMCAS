#include "profile.hpp"
#include <thread>

using namespace lmcas::detail::profile;

int main() {
    reset();
    {
        LMCAS_PROFILE_SCOPE(Query);
        {
            LMCAS_PROFILE_SCOPE(Infer);
            LMCAS_PROFILE_SCOPE(Infer);
            LMCAS_PROFILE_COUNT(InferCacheHit);
        }
        const auto current = snapshot();
        if (enabled && (current.depth != 1 || current.max_depth != 3 ||
            current.counts[static_cast<std::size_t>(Event::InferCacheHit)] != 1 ||
            current.max_active[static_cast<std::size_t>(Event::Infer)] != 2 ||
            current.reentries[static_cast<std::size_t>(Event::Infer)] != 1)) return 1;
        reset();
        if (enabled && snapshot().depth != 1) return 2;
    }
    if (snapshot().depth != 0) return 3;
    bool isolated = false;
    std::thread worker([&] {
        isolated = snapshot().depth == 0 && snapshot().counts[static_cast<std::size_t>(Event::Query)] == 0;
        LMCAS_PROFILE_COUNT(Query);
    });
    worker.join();
    if (!isolated || snapshot().counts[static_cast<std::size_t>(Event::Query)] != 0) return 4;
    if (!enabled && snapshot().max_depth != 0) return 5;
    return 0;
}
