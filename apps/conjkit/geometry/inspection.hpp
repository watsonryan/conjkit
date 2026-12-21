/**
 * @file inspection.hpp
 * @brief Describe original sampling and interpolation support for one trajectory.
 * @author Watson
 */
#pragma once
#include "inputs/trajectory.hpp"
#include "json.hpp"
#include <conjkit/trajectory.hpp>
#include <iosfwd>

namespace conjkit::case_io::pair {
/// @brief Summarize original sampling and normalized interpolation support separately.
/// @param product Complete source for counts and spacing statistics.
/// @param track Normalized interpolation and covariance support in the selected interval.
/// @param[in,out] row Machine-readable result.
/// @param[out] text Human-readable summary.
void inspection(const Product& product, const trajectory::Track& track, json::Object& row,
                std::ostream& text);
} // namespace conjkit::case_io::pair
