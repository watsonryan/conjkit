/**
 * @file case_io.hpp
 * @brief Host-only validated YAML inputs for the native research study API.
 * @author Watson
 */
#pragma once

#include <conjkit/study.hpp>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <map>
#include <string>

/// @brief Strict configuration parsing and ownership of authenticated host inputs.
namespace conjkit::case_io {
/// @brief Frozen receipt and review limits of one authenticated input.
struct ArchiveClock {
    std::string kind{}; ///< Offsets, catalog, maneuver history or trajectory product.
    Instant created{};  ///< Source creation epoch in TAI.
    Instant received{}; ///< Trusted receipt epoch in TAI.
    Instant expires{};  ///< First excluded assessment instant.
};

/// @brief Owned study inputs independent of parser and file lifetime.
struct Case {
    study::StudySpec spec{};    ///< Resolved native inputs in SI units and TAI nanoseconds.
    digest::Hash yaml_digest{}; ///< Unmodified configuration bytes.
    std::map<std::string, digest::Hash> inputs{}; ///< Case-relative names and exact byte digests.
    std::map<std::string, ArchiveClock> clocks{}; ///< Exact receipt metadata by pinned input path.
    std::string policy_json{}; ///< Validated research policy or empty when omitted.
};
/// @brief What the operator should check after a failure. Chosen where the failure is raised.
enum class Remedy : std::uint8_t {
    unspecified,    ///< No specific remedy. The exit status selects the advice.
    covariance,     ///< Covariance is missing, unusable or cannot be applied.
    dependence,     ///< No statement of dependence between the object errors.
    radii,          ///< A physical radius or the screening radius is missing or too small.
    spacing,        ///< Samples are too far apart for the declared interpolation.
    frame,          ///< The reference frames differ or cannot be used.
    slow_encounter, ///< Relative motion is too slow for a straight-line encounter.
    velocity,       ///< A local estimate needs velocities at each state.
    coverage,       ///< The trajectories do not cover the requested interval.
    input,          ///< A file is missing or unreadable.
    output,         ///< The output location cannot be used.
    usage           ///< An option or a configuration value is invalid.
};

/// @brief Exit status of the command-line tool. The integers are published.
enum class Exit : int {
    success = 0,      ///< The requested work completed.
    usage = 2,        ///< An option, a configuration value or an input field is invalid.
    input = 3,        ///< A file is unavailable, unreadable or does not match its archive record.
    incomplete = 4,   ///< Required work is incomplete. The available results are kept.
    disagreement = 5, ///< Results were produced and do not agree with their reference.
    output = 6        ///< The output cannot be written, or the tool failed internally.
};

/// @brief Case preparation fault before any numerical execution.
struct Diagnostic {
    Exit code{Exit::usage}; ///< Status that the process returns for this fault.
    std::string message{};  ///< File, logical field and source location when available.
    Remedy remedy{};        ///< What to check, when the raising code knows more than the status.
};
/// @brief Load and validate a v1 case and all referenced product bytes.
/// @param path Path to the root YAML document. Relative inputs resolve from its directory.
/// @return Owned, typed inputs or the first validation failure.
[[nodiscard]] std::expected<Case, Diagnostic> read(const std::filesystem::path& path);
} // namespace conjkit::case_io
