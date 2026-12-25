#pragma once

#include <lmcas/outcome.hpp>

#include <cstdio>
#include <cstdlib>
#include <optional>
#include <utility>

namespace lmcas::test {

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

template<class T>
T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}

template<class T>
T decided(Outcome<std::optional<T>> result) {
    auto answer = value(std::move(result));
    if (!answer) {
        std::fprintf(stderr, "unexpected undecided result\n");
        std::exit(1);
    }
    return std::move(*answer);
}

template<class T>
bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}

} // namespace lmcas::test
