#pragma once

#include <lmcas/export.hpp>

#include <cstddef>
#include <cstdint>
#include <utility>
#include <variant>

namespace lmcas {

enum class ErrorCode {
    InvalidArgument,
    Domain,
    ResourceLimit,
    AllocationFailure,
    Cancelled,
    WrongThread,
    UnknownName,
    CorruptEncoding,
    NumericalRange,
    Nonconvergence,
    ConflictingRules,
    InternalInvariant,
    InvalidPatternVariables
};

enum class FailureReason { None, SingularMatrix, NotPositiveDefinite, DimensionMismatch };

/* Messages have static storage, so reporting exhausted storage needs no allocation.
 * offset identifies an input byte when the operation parses text or an encoding.
 * Callbacks may throw Failure; its RTTI must remain visible across shared libraries. */
struct LMCAS_KERNEL_TYPE_API Failure {
    ErrorCode code;
    const char *message;
    std::size_t offset = 0;
    std::uint32_t numeric_status = 0;
    FailureReason reason = FailureReason::None;
};

template<class T>
class [[nodiscard]] Outcome {
public:
    Outcome(T value) : state_(std::move(value)) {}
    Outcome(Failure failure) noexcept : state_(failure) {}

    explicit operator bool() const noexcept { return std::holds_alternative<T>(state_); }
    T &value() & { return std::get<T>(state_); }
    const T &value() const & { return std::get<T>(state_); }
    T &&value() && { return std::get<T>(std::move(state_)); }
    const Failure &error() const { return std::get<Failure>(state_); }

private:
    std::variant<T, Failure> state_;
};

template<>
class [[nodiscard]] Outcome<void> {
public:
    Outcome() noexcept = default;
    Outcome(Failure failure) noexcept : state_(failure) {}
    explicit operator bool() const noexcept { return std::holds_alternative<std::monostate>(state_); }
    const Failure &error() const { return std::get<Failure>(state_); }

private:
    std::variant<std::monostate, Failure> state_;
};

} // namespace lmcas
