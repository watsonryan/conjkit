/**
 * @file pc.hpp
 * @brief Select and summarize local and full-window methods for the trajectory Pc command.
 * @author Watson
 */
#pragma once
#include "screening/options.hpp"

namespace conjkit::case_io::pair {
/// @brief Validate method names, fix their order and request only the necessary projection work.
/// @param[in,out] o Parsed trajectory options, including the requested list and trial controls.
void select_methods(Options& o);

/// @brief Evaluate additional methods and interpret the per-visit plane comparisons.
/// @param o Validated options from select_methods().
/// @param inputs Original normalized pair, with the requested time window.
/// @param result Shared screening, projection and quadrature results.
/// @param[in,out] finished Cleared when required evidence is missing.
/// @param[out] text Additional summary and requested explanations for human review.
/// @return Serialized JSON object for the analysis field of the probability report.
std::string advanced(const Options& o, const Inputs& inputs, const pair_screen::Result& result,
                     bool& finished, std::string& text);
} // namespace conjkit::case_io::pair
