/**
 * @file comparison.hpp
 * @brief Compare saved fleet events against CSieve reference events.
 * @author Watson
 */
#pragma once
#include "fleet/settings.hpp"
#include <functional>

namespace conjkit::case_io::tracss {
/// @brief Score a saved inventory against the CSieve answer key.
/// @param settings Input locations, units and maximum association window.
/// @param out Receives the header and records of the comparison CSV.
/// @return Error summaries and a sample of compared events.
json::Object benchmark_fleet(const Settings& settings,
                             const std::function<void(std::string_view)>& out);
} // namespace conjkit::case_io::tracss
