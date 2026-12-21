/**
 * @file screening.hpp
 * @brief Stream fleet events from an ephemeris directory.
 * @author Watson
 */
#pragma once
#include "fleet/event.hpp"
#include "fleet/settings.hpp"
#include <functional>

namespace conjkit::case_io::tracss {
/// @brief Stream a stable, checksummed inventory of geometric minima.
/// @param settings Screening and input policy.
/// @param out Each qualifying minimum is delivered once in deterministic order.
/// @return Scope, counts, coverage and data provenance.
json::Object screen_fleet(const Settings& settings, const std::function<void(const Event&)>& out);
} // namespace conjkit::case_io::tracss
