/**
 * @file screen.hpp
 * @brief Run a pair screen and check coverage and required probability results.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include "screening/options.hpp"
#include <span>

namespace conjkit::case_io::pair {
/// @brief Evaluate geometry and any requested methods on a normalized pair.
/// @param options Screening and probability settings.
/// @param inputs Normalized track pair.
/// @return Geometry and requested local estimates.
pair_screen::Result evaluate(const Options& options, const Inputs& inputs);

/// @brief Check geometry, nominal contact and all required probability estimates.
/// @param options Requested statistical evidence.
/// @param result Geometric classifications and local estimates.
/// @return Whether this stage succeeded before any supplemental analysis.
bool complete(const Options& options, const pair_screen::Result& result);

/// @brief Run a trajectory command with the supplied argument tokens.
/// @param command Selected trajectory subcommand.
/// @param args Arguments following the subcommand.
/// @return Exit code indicating complete or partial classification.
Exit run(std::string_view command, std::span<const std::string> args);
} // namespace conjkit::case_io::pair
