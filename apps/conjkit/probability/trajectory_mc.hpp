/**
 * @file trajectory_mc.hpp
 * @brief Evaluate physical contact over a window from a joint error model or paired draws.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include "screening/options.hpp"

namespace conjkit::case_io::pair {
/// @brief Run a fixed-window Monte Carlo assessment and publish its evidence.
/// @param o Direct nominal pair or trial manifest and physical radii.
/// @param factors Joint factor manifest for generated draws, empty for external ensembles.
/// @param iid Caller assertion about independence and identical distribution across external draws.
/// @return Zero on success or four if the requested evidence is incomplete.
Exit window_mc(Options& o, const std::filesystem::path& factors, bool iid);
} // namespace conjkit::case_io::pair
