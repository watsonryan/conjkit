/**
 * @file report.hpp
 * @brief Serialize, verify and render fleet and benchmark results.
 * @author Watson
 */
#pragma once
#include "fleet/event.hpp"
#include "json.hpp"
#include <vector>

namespace conjkit::case_io::tracss {
/// @brief Serialize one pair record, preserving absent probabilities and covariance.
/// @param event One minimum in file order.
/// @return Compact JSON without a final newline.
std::string encode(const Event& event);

/// @brief Read the fleet or benchmark summary after checking every published file.
/// @param folder Original output directory.
/// @param events Optional destination for decoded fleet results.
/// @return Verified summary as serialized JSON.
std::string load_summary(const json::Path& folder, std::vector<Event>* events = nullptr);

/// @brief Render a verified summary as an offline HTML page.
/// @param data Serialized report summary.
/// @return Self-contained document.
std::string render(const std::string& data);
} // namespace conjkit::case_io::tracss
