#include <lmcas/expression.hpp>
#include <lmcas/polynomial_system.hpp>
#include <lmcas/text.hpp>
#include "core/profile.hpp"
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
    lmcas::Context context;
    const auto one = lmcas::integer(1, context), zero = lmcas::integer(0, context);
    if (!one || !zero) return 5;
    reset();
    const auto product = lmcas::multiply(one.value(), one.value(), context);
    if (!product) return 6;
    const auto sum = lmcas::add(product.value(), zero.value(), context);
    if (!sum || !lmcas::same_structure(sum.value(), one.value())) return 7;
    if (enabled && snapshot().counts[static_cast<std::size_t>(Event::Expression)]) return 8;
    if (!enabled && snapshot().max_depth != 0) return 9;
    const auto x = lmcas::symbol("x", context), y = lmcas::symbol("y", context), z = lmcas::symbol("z", context);
    // z^3 leads in graded order, x^2 leads in Lex. Modulo z^2-2 the first equation is x^2-z.
    const auto a = lmcas::parse("x^2+z^3-3*z", context), b = lmcas::parse("y^2-z", context), c = lmcas::parse("z^2-2", context);
    if (!x || !y || !z || !a || !b || !c) return 10;
    reset();
    const auto points = lmcas::solve::polynomial_system({a.value(), b.value(), c.value()},
        {x.value(), y.value(), z.value()}, lmcas::solve::RootDomain::Real, context);
    if (!points || !points.value() || points.value()->values.size() != 4) return 11;
    const auto counts = snapshot().counts;
    if (enabled && (counts[static_cast<std::size_t>(Event::BasisBuild)] != 1 ||
                    counts[static_cast<std::size_t>(Event::QuotientBuild)] != 1 ||
                    counts[static_cast<std::size_t>(Event::FglmConvert)] != 3 ||
                    counts[static_cast<std::size_t>(Event::CoordinateEliminant)] != 2)) return 12;
    const auto squares = lmcas::parse("x^2+y^2", context);
    if (!squares) return 13;
    reset();
    const auto origin = lmcas::solve::polynomial_system({squares.value()}, {x.value(), y.value()},
        lmcas::solve::RootDomain::Real, context);
    if (!origin || !origin.value() || origin.value()->values.size() != 1) return 14;
    if (enabled && snapshot().counts[static_cast<std::size_t>(Event::BasisBuild)] != 2) return 15;
    return 0;
}
