/**
 * @file reports.hpp
 * @brief Build CLI reports from decoded inputs without accessing the filesystem or terminal.
 * @author Watson
 */
#pragma once
#include "records.hpp"

/// @brief Present method contracts and saved study results.
namespace conjkit::case_io::reports {
/// @brief Complete comparison against a valid reference roster.
struct Verification {
    bool values_passed;     ///< Every required row met its numerical criterion.
    bool coverage_complete; ///< All mandatory work, including geometry, was resolved.
    std::string json;       ///< Coverage, numerical comparisons and reference digest.
};
/// @return Machine-readable method inventory.
std::string capabilities();
/// @return Method inventory with optional source metadata for the guide.
std::string method_help(bool markdown);
/// @brief Score every mandatory result with the declared reference tolerances.
Verification verify(const Saved& run, const json::Value& reference);
/// @return Differences between saved studies, including changes in policy and support.
std::string compare(const Saved& a, const Saved& b);
/// @return A self-contained HTML review of the supplied study.
std::string render(const Saved& saved);
} // namespace conjkit::case_io::reports
