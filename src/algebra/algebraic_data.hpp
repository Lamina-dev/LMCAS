#pragma once

#include "algebraic_root.hpp"
#include "root_isolation.hpp"
#include <mutex>

namespace lmcas::detail {
struct AlgebraicPolynomial {
    const algebra::root_detail::Polynomial coefficients;
    mutable std::mutex isolation_mutex;
    mutable std::optional<std::vector<algebra::root_detail::RootInterval>> roots;

    explicit AlgebraicPolynomial(algebra::root_detail::Polynomial values) : coefficients(std::move(values)) {}

    const algebra::root_detail::ComplexRootInterval &complex_interval(std::size_t index, Context &context) const {
        std::lock_guard<std::mutex> lock(isolation_mutex);
        // Publish a complete certificate; failed isolation remains retryable.
        if (!roots) roots = algebra::root_detail::isolate_roots(coefficients, context);
        return std::get<algebra::root_detail::ComplexRootInterval>((*roots)[index]);
    }
};

struct AlgebraicRootData {
    std::shared_ptr<const AlgebraicPolynomial> polynomial;
    std::size_t index;
    std::uint64_t hash;
    AlgebraicProperties properties;
    std::optional<algebra::root_detail::RealRootInterval> real;
    std::optional<Expression> presentation;
    // A witness for arithmetic, independent of the canonical polynomial and root index.
    std::unique_ptr<const AlgebraicImage> image;
    mutable std::mutex rationality_mutex;
    mutable std::optional<bool> rationality;

    AlgebraicRootData(std::shared_ptr<const AlgebraicPolynomial> defining, std::size_t ordinal,
                      std::uint64_t identity_hash, AlgebraicProperties facts,
                      std::optional<algebra::root_detail::RealRootInterval> interval,
                      std::optional<bool> rational = std::nullopt,
                      std::optional<Expression> form = std::nullopt,
                      std::unique_ptr<const AlgebraicImage> origin = {})
        : polynomial(std::move(defining)), index(ordinal), hash(identity_hash),
          properties(facts), real(std::move(interval)), presentation(std::move(form)), image(std::move(origin)),
          rationality(facts.integer ? std::optional<bool>{true} :
              !facts.real ? std::optional<bool>{false} : rational) {}

    const algebra::root_detail::ComplexRootInterval &complex_interval(Context &context) const {
        return polynomial->complex_interval(index, context);
    }
};
} // namespace lmcas::detail
