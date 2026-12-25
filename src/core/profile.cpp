#include "profile.hpp"

#ifdef LMCAS_KERNEL_PROFILE
#include "calculus/integration/primitive.hpp"
#include "semantics/scope.hpp"

#include <algorithm>
#include <set>
#include <tuple>

namespace lmcas::detail::profile {
namespace {
thread_local Snapshot counters;
thread_local PrimitiveScope *active_primitive = nullptr;
using PrimitiveKey = std::tuple<Event, std::uint64_t, std::uint64_t, std::uint64_t, bool, std::uint64_t>;
thread_local std::set<PrimitiveKey> primitive_calls;

std::uint64_t premises(calculus::primitive_detail::RealPrimitiveWork &work) {
    const auto &context = work.context();
    auto hash = context.assumptions() ? structural_hash(*context.assumptions()) : UINT64_C(0);
    const auto mix = [&](std::uint64_t value) { hash = (hash ^ value) * UINT64_C(1099511628211); };
    for (const auto &condition : work.conditions()) mix(structural_hash(condition));
    for (auto frame = AssumptionScope::current(context); frame; frame = frame->parent()) {
        if (frame->variable()) {
            mix(structural_hash(*frame->variable()));
            mix(static_cast<std::uint64_t>(frame->domain()));
        } else if (frame->conditions() != &work.conditions()) {
            for (const auto &condition : *frame->conditions()) mix(structural_hash(condition));
        }
    }
    return hash;
}
}

Snapshot snapshot() noexcept { return counters; }

void reset() noexcept {
    primitive_calls.clear();
    for (auto scope = active_primitive; scope; scope = scope->parent_) scope->nodes_ = 0;
    const auto active = counters.active;
    const auto depth = counters.depth;
    counters = {};
    counters.active = active;
    counters.max_active = active;
    counters.depth = depth;
    counters.max_depth = depth;
}

void count(Event event) noexcept { ++counters.counts[static_cast<std::size_t>(event)]; }

void add(Event event, std::uint64_t amount) noexcept {
    counters.counts[static_cast<std::size_t>(event)] += amount;
}

void peak(Event event, std::uint64_t value) noexcept {
    auto &maximum = counters.counts[static_cast<std::size_t>(event)];
    maximum = std::max(maximum, value);
}

void primitive_nodes(std::size_t nodes) noexcept {
    if (active_primitive) active_primitive->nodes_ = std::max(active_primitive->nodes_, nodes);
}

PrimitiveScope::PrimitiveScope(Event attempt, Event repeat, Event peak_nodes,
    calculus::primitive_detail::RealPrimitiveWork &work, const Expression &value, const Expression &variable,
    bool mode, const Expression *multiplier)
    : parent_(active_primitive), peak_nodes_(peak_nodes) {
    count(attempt);
    if (!primitive_calls.emplace(attempt, structural_hash(value), structural_hash(variable), premises(work),
            mode, multiplier ? structural_hash(*multiplier) : 0).second)
        count(repeat);
    active_primitive = this;
    if (const auto *node = ExpressionAccess::get(value)) primitive_nodes(node->occurrences);
    if (multiplier) primitive_nodes(ExpressionAccess::get(*multiplier)->occurrences);
}

void PrimitiveScope::result(Event hit, const calculus::primitive_detail::PrimitiveParts &parts) const noexcept {
    // Partial progress is a hit, but an unchanged integral is not.
    const auto *solved = number(parts.primitive);
    const auto *tail = number(parts.remainder);
    if (!solved || !solved->is_zero() || (tail && tail->is_zero())) count(hit);
}

PrimitiveScope::~PrimitiveScope() {
    peak(peak_nodes_, nodes_);
    active_primitive = parent_;
    if (parent_) primitive_nodes(nodes_);
    else {
        peak(Event::PrimitivePeakNodes, nodes_);
        primitive_calls.clear();
    }
}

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
