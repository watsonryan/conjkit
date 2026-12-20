/**
 * @file fleet.hpp
 * @brief All-pairs ephemeris screening and TraCSS event comparison adapters.
 * @author Watson
 */
#pragma once
#include "fleet_event.hpp"
#include "publication.hpp"
#include "screen.hpp"
#include <chrono>
#include <functional>

namespace conjkit::case_io::tracss {
/// @brief Settings for a fleet run or a comparison of saved events.
struct Settings {
    pair::Options options{};              ///< Time frame, screening, local Pc and output controls.
    json::Path folder,                    ///< Input directory or saved fleet report.
        reference,                        ///< CSieve answer key.
        volumes,                          ///< Per-object half widths in local orbital axes.
        radii;                            ///< Per-object radius catalog.
    std::optional<double> radius;         ///< Uniform radius per object in meters.
    std::optional<double> scale;          ///< Declared covariance unit conversion to m².
    double tolerance{1};                  ///< Window for matching two minima in seconds.
    std::size_t jobs{1};                  ///< Concurrent search workers.
    std::int64_t tile_ns{600000000000LL}; ///< Temporal partition, independent of input cadence.
    bool progress{},                      ///< Show completion on standard error.
        official{};                       ///< Use the TraCSS test epoch and OD-age filter.
};

/// @brief Parse arguments, create an atomic output transaction and execute the request.
/// @param benchmark True to compare previously saved events.
/// @param args Arguments following fleet or benchmark.
/// @return CLI completion status.
int run(bool benchmark, std::span<const std::string> args);

/// @brief Stream a stable, checksummed inventory of geometric minima.
/// @param settings Screening and input policy.
/// @param out Each qualifying minimum is delivered once in deterministic order.
/// @return Scope, counts, coverage and data provenance.
json::Object screen_fleet(const Settings& settings, const std::function<void(const Event&)>& out);

/// @brief Score a saved inventory against the CSieve answer key.
/// @param settings Input locations, units and maximum association window.
/// @param out Receives the header and records of the comparison CSV.
/// @return Error summaries and a sample of compared events.
json::Object benchmark_fleet(const Settings& settings,
                             const std::function<void(std::string_view)>& out);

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
