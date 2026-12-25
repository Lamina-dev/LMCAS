#pragma once

#include <lmcas/transcendental.hpp>

namespace lmcas::solve {
// Families with two certified index bounds become individual points. Others
// keep their integer parameters and all remaining guards.
void expand_bounded(std::vector<RealSolutionFamily> &families, detail::Execution &execution);
} // namespace lmcas::solve
