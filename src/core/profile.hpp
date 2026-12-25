#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

#include <lmcas/export.hpp>

#ifdef LMCAS_KERNEL_PROFILE
namespace lmcas {
class Expression;
namespace detail { class Number; }
namespace calculus::primitive_detail { class RealPrimitiveWork; struct PrimitiveParts; }
}
#endif

namespace lmcas::detail::profile {

enum class Event : std::size_t {
    Infer, InferValue, CloseFacts, Proportional, SamePolynomial, PolynomialShape,
    SquareDifference, SquareDifferenceBases, NonzeroFactor, ExpandedHypothesis,
    EndpointOrder, Query, QueryRepeat, InferCacheHit, ZeroEndpointOrder,
    Expression, NumberAdd, NumberMultiply, NumberDivide, NumberGcd, NumberCompare,
    Primitive, RationalPrimitive, RadicalPrimitive, PrimitiveCandidate,
    RootInterval, RootEvaluation, NumberSubtract, DecimalNew, DecimalCopy,
    DecimalFraction, NumberCanonical, NumberExactPower,
    BasisBuild, SPairCandidate, SPairProductSkip, SPairChainSkip, SPairGebauerMoellerSkip,
    SPairReduction, SPairZero, PolynomialPeakTerms, CoefficientPeakBits, MatrixRows,
    SPairSyzygySkip, SPairRewriteSkip, SPairUnitSkip,
    PrimitivePeakNodes,
    PrimitivePartsAttempt, PrimitivePartsHit, PrimitivePartsRepeat, PrimitivePartsPeakNodes,
    IntegratePartsAttempt, IntegratePartsHit, IntegratePartsRepeat, IntegratePartsPeakNodes,
    SubstitutionAttempt, SubstitutionHit, SubstitutionRepeat, SubstitutionPeakNodes,
    CompoundSubstitutionAttempt, CompoundSubstitutionHit, CompoundSubstitutionRepeat, CompoundSubstitutionPeakNodes,
    PartsPrimitiveAttempt, PartsPrimitiveHit, PartsPrimitiveRepeat, PartsPrimitivePeakNodes,
    QuotientBuild, FglmConvert, CoordinateEliminant,
    ModularPrime, ModularBadPrime, ModularPatternReject, ModularReconstructionMiss, ModularVerificationReject,
    Count
};

inline constexpr const char *event_names[] = {
    "Infer", "InferValue", "CloseFacts", "Proportional", "SamePolynomial", "PolynomialShape",
    "SquareDifference", "SquareDifferenceBases", "NonzeroFactor", "ExpandedHypothesis",
    "EndpointOrder", "Query", "QueryRepeat", "InferCacheHit", "ZeroEndpointOrder",
    "Expression", "NumberAdd", "NumberMultiply", "NumberDivide", "NumberGcd", "NumberCompare",
    "Primitive", "RationalPrimitive", "RadicalPrimitive", "PrimitiveCandidate",
    "RootInterval", "RootEvaluation", "NumberSubtract", "DecimalNew", "DecimalCopy",
    "DecimalFraction", "NumberCanonical", "NumberExactPower",
    "BasisBuild", "SPairCandidate", "SPairProductSkip", "SPairChainSkip", "SPairGebauerMoellerSkip",
    "SPairReduction", "SPairZero", "PolynomialPeakTerms", "CoefficientPeakBits", "MatrixRows",
    "SPairSyzygySkip", "SPairRewriteSkip", "SPairUnitSkip",
    "PrimitivePeakNodes",
    "PrimitivePartsAttempt", "PrimitivePartsHit", "PrimitivePartsRepeat", "PrimitivePartsPeakNodes",
    "IntegratePartsAttempt", "IntegratePartsHit", "IntegratePartsRepeat", "IntegratePartsPeakNodes",
    "SubstitutionAttempt", "SubstitutionHit", "SubstitutionRepeat", "SubstitutionPeakNodes",
    "CompoundSubstitutionAttempt", "CompoundSubstitutionHit", "CompoundSubstitutionRepeat", "CompoundSubstitutionPeakNodes",
    "PartsPrimitiveAttempt", "PartsPrimitiveHit", "PartsPrimitiveRepeat", "PartsPrimitivePeakNodes",
    "QuotientBuild", "FglmConvert", "CoordinateEliminant",
    "ModularPrime", "ModularBadPrime", "ModularPatternReject", "ModularReconstructionMiss", "ModularVerificationReject"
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
void add(Event event, std::uint64_t amount) noexcept;
void peak(Event event, std::uint64_t value) noexcept;
void coefficient(const Number &value);
void primitive_nodes(std::size_t nodes) noexcept;

class PrimitiveScope {
public:
    PrimitiveScope(Event attempt, Event repeat, Event peak_nodes, calculus::primitive_detail::RealPrimitiveWork &work,
        const Expression &value, const Expression &variable, bool mode = false, const Expression *multiplier = nullptr);
    ~PrimitiveScope();
    PrimitiveScope(const PrimitiveScope &) = delete;
    PrimitiveScope &operator=(const PrimitiveScope &) = delete;
    void result(Event hit, const calculus::primitive_detail::PrimitiveParts &parts) const noexcept;
private:
    friend void primitive_nodes(std::size_t nodes) noexcept;
    friend LMCAS_KERNEL_API void reset() noexcept;
    PrimitiveScope *parent_;
    Event peak_nodes_;
    std::size_t nodes_ = 0;
};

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
#define LMCAS_PROFILE_ADD(event, amount) ::lmcas::detail::profile::add(::lmcas::detail::profile::Event::event, amount)
#define LMCAS_PROFILE_PEAK(event, value) ::lmcas::detail::profile::peak(::lmcas::detail::profile::Event::event, value)
#define LMCAS_PROFILE_COEFFICIENT(value) ::lmcas::detail::profile::coefficient(*::lmcas::detail::number(value))
#define LMCAS_PROFILE_STRATEGY(name, ...) ::lmcas::detail::profile::PrimitiveScope lmcas_profile_strategy( \
    ::lmcas::detail::profile::Event::name##Attempt, ::lmcas::detail::profile::Event::name##Repeat, \
    ::lmcas::detail::profile::Event::name##PeakNodes, __VA_ARGS__)
#else
#define LMCAS_PROFILE_SCOPE(event) ((void)0)
#define LMCAS_PROFILE_COUNT(event) ((void)0)
#define LMCAS_PROFILE_ADD(event, amount) ((void)0)
#define LMCAS_PROFILE_PEAK(event, value) ((void)0)
#define LMCAS_PROFILE_COEFFICIENT(value) ((void)0)
#define LMCAS_PROFILE_STRATEGY(name, ...) ((void)0)
#endif
