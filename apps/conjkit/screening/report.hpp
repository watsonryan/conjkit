/**
 * @file report.hpp
 * @brief Format geometry, probability and coverage for pair reports.
 * @author Watson
 */
#pragma once
#include "screening/options.hpp"
#include <conjkit/case_io.hpp>
#include <cmath>
#include <numeric>

namespace conjkit::case_io::pair {
/// @brief Round the subnanosecond TCA estimate for display within its certified bracket.
/// @param visit Visit with an established TCA bracket.
/// @return Display epoch, falling back to the integer midpoint if refinement is unavailable.
inline Instant display_time(const pair_screen::Visit& visit) {
    const auto midpoint = std::midpoint(visit.tca->earliest().tai_ns, visit.tca->latest().tai_ns);
    return {midpoint + std::llround(visit.tca_offset_ns.value_or(0.))};
}

/// @brief Bounded display samples of the normalized trajectory in the inertial and RTN frames.
/// @param inputs Common track grid and time convention.
/// @param result Visit markers used alongside the display mesh.
/// @return JSON array of sampled states with explicit breaks.
std::string trace(const Inputs& inputs, const pair_screen::Result& result);

/// @brief Plot the nominal separation on the overlapping interval without bridging gaps.
/// @param options Screening threshold and display options.
/// @param inputs Interpolants and time basis.
/// @param result Retained visits and unclassified spans.
/// @param finished Whether all requested geometry and required probability work succeeded.
/// @return Self-contained SVG.
std::string plot(const Options& options, const Inputs& inputs, const pair_screen::Result& result,
                 bool finished);

/// @brief Print a summary and optionally publish the full report.
/// @param options Parsed input and output options.
/// @param inputs Normalized trajectories.
/// @param result Numerical screen and optional probability results.
/// @param complete All requested geometry and required probabilities available.
/// @param analysis Supplemental Pc analysis as JSON or an empty string.
void report(const Options& options, const Inputs& inputs, const pair_screen::Result& result,
            bool complete, const std::string& analysis);

/// @brief Write the machine-readable pair result, including coverage and provenance.
/// @param options Settings and object identifiers.
/// @param inputs Normalized tracks and time convention.
/// @param result Screen outcomes including gaps.
/// @param finished Completion status after the required analyses.
/// @param analysis Supplemental Pc analysis as JSON or an empty string.
/// @param catalog Skip plotting samples for catalog members with no visits.
/// @return One serialized JSON report with a trailing newline.
std::string serialize(const Options& options, const Inputs& inputs,
                      const pair_screen::Result& result, bool finished,
                      const std::string& analysis = {}, bool catalog = false);

/// @brief Corrective advice for one kind of failure.
/// @param remedy What to check. Use remedy_of() for the identifier of an unavailable result.
/// @return Suggested checks for the reported issue.
std::string_view advice(Remedy remedy);

/// @brief Corrective advice for a rejected command.
/// @param diagnostic Failure with the remedy chosen where it was raised, if any.
/// @return Advice for that remedy, or for the exit status when none was chosen.
std::string_view advice(const Diagnostic& diagnostic);

/// @brief Format one epoch for a human-readable report.
std::string timestamp(Instant t, bool relative);

/// @brief Name the screening decision independently of physical contact and completeness.
/// @param value Any-time screening classification.
/// @return Stable decision label.
std::string_view decision(pair_screen::Decision value);

/// @brief Name the nominal contact decision for two spheres independently of the screen radius.
/// @param result Pair screen with an optional physical contact decision.
/// @return Contact label, including when a physical radius was unavailable.
std::string_view contact(const pair_screen::Result& result);
} // namespace conjkit::case_io::pair
