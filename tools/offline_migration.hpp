#pragma once

#include <lmcas/semantics.hpp>
#include <string>
#include <string_view>
#include <vector>

namespace lmcas::migration {

enum class IntegralDomain { Unspecified, Real, Complex };
struct ValueFunction {
    std::string_view name;
    std::size_t arity;
};
enum class Origin { Unspecified, Declared, Derived, FiniteDerived };
struct FactOrigin {
    std::size_t scope;
    std::string_view symbol;
    semantics::Property property;
    Origin origin;
};
struct Options {
    IntegralDomain indefinite_domain = IntegralDomain::Unspecified;
    std::string_view basis;
    std::vector<std::string_view> value_symbols{};
    std::vector<ValueFunction> value_functions{};
    Origin property_origin = Origin::Unspecified;
    Origin bounded_origin = Origin::Unspecified;
    std::vector<FactOrigin> fact_origins{};
};

/* Offline-only entry points. No legacy decoder is linked into the Kernel.
 * CorruptEncoding denotes malformed framing, InvalidArgument a representation
 * that cannot be migrated losslessly; Kernel failures retain their codes. */
Outcome<std::string> migrate(std::string_view source, std::string_view source_name,
    Context &context, const Options &options = {});
/* Validates the envelope, reruns its conversion, and returns its modern payload. */
Outcome<std::string> extract(std::string_view envelope, Context &context);

} // namespace lmcas::migration
