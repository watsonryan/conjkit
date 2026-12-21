/**
 * @file settings.hpp
 * @brief Share fleet input and reporting settings with the TraCSS comparison.
 * @author Watson
 */
#pragma once
#include "screening/options.hpp"
#include "json.hpp"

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
} // namespace conjkit::case_io::tracss
