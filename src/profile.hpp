#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

#include <lmcas/export.hpp>

namespace lmcas::detail::profile {

enum class Event : std::size_t {
    Infer, InferValue, CloseFacts, Proportional, SamePolynomial, PolynomialShape,
    SquareDifference, SquareDifferenceBases, NonzeroFactor, ExpandedHypothesis,
    EndpointOrder, Query, QueryRepeat, InferCacheHit, ZeroEndpointOrder,
    Expression, NumberAdd, NumberMultiply, NumberDivide, NumberGcd, NumberCompare,
    Primitive, RationalPrimitive, RadicalPrimitive, PrimitiveCandidate,
    RootInterval, RootEvaluation, NumberSubtract, DecimalNew, DecimalCopy,
    DecimalFraction, NumberCanonical, NumberExactPower, Count
};

inline constexpr const char *event_names[] = {
    "Infer", "InferValue", "CloseFacts", "Proportional", "SamePolynomial", "PolynomialShape",
    "SquareDifference", "SquareDifferenceBases", "NonzeroFactor", "ExpandedHypothesis",
    "EndpointOrder", "Query", "QueryRepeat", "InferCacheHit", "ZeroEndpointOrder",
    "Expression", "NumberAdd", "NumberMultiply", "NumberDivide", "NumberGcd", "NumberCompare",
    "Primitive", "RationalPrimitive", "RadicalPrimitive", "PrimitiveCandidate",
    "RootInterval", "RootEvaluation", "NumberSubtract", "DecimalNew", "DecimalCopy",
    "DecimalFraction", "NumberCanonical", "NumberExactPower"
};
static_assert(sizeof(event_names) / sizeof(*event_names) == static_cast<std::size_t>(Event::Count));

struct Snapshot {
    std::array<std::uint64_t, static_cast<std::size_t>(Event::Count)> counts{};
    std::array<std::uint64_t, static_cast<std::size_t>(Event::Count)> active{};
    std::array<std::uint64_t, static_cast<std::size_t>(Event::Count)> max_active{};
    std::array<std::uint64_t, static_cast<std::size_t>(Event::Count)> reentries{};
    std::uint64_t depth = 0;
    std::uint64_t max_depth = 0;
};

#ifdef LMCAS_KERNEL_PROFILE
inline constexpr bool enabled = true;
LMCAS_KERNEL_API Snapshot snapshot() noexcept;
LMCAS_KERNEL_API void reset() noexcept;
LMCAS_KERNEL_API void count(Event event) noexcept;
class LMCAS_KERNEL_API Scope {
public:
    explicit Scope(Event event) noexcept;
    ~Scope();
    Scope(const Scope &) = delete;
    Scope &operator=(const Scope &) = delete;
private:
    std::size_t index_;
};
#else
inline constexpr bool enabled = false;
inline Snapshot snapshot() noexcept { return {}; }
inline void reset() noexcept {}
#endif

} // namespace lmcas::detail::profile

#ifdef LMCAS_KERNEL_PROFILE
#define LMCAS_PROFILE_JOIN_(a, b) a##b
#define LMCAS_PROFILE_JOIN(a, b) LMCAS_PROFILE_JOIN_(a, b)
#define LMCAS_PROFILE_SCOPE(event) ::lmcas::detail::profile::Scope LMCAS_PROFILE_JOIN(lmcas_profile_scope_, __LINE__)(::lmcas::detail::profile::Event::event)
#define LMCAS_PROFILE_COUNT(event) ::lmcas::detail::profile::count(::lmcas::detail::profile::Event::event)
#else
#define LMCAS_PROFILE_SCOPE(event) ((void)0)
#define LMCAS_PROFILE_COUNT(event) ((void)0)
#endif
