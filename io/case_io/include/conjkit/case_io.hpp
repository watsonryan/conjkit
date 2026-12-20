/**
 * @file case_io.hpp
 * @brief Host-only validated YAML inputs for the native research study API.
 * @author Watson
 */
#pragma once

#include <conjkit/study.hpp>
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
/// @brief Case preparation fault before any numerical execution.
struct Diagnostic {
    int code{}; ///< 2 for invalid configuration or 3 for an unavailable or unauthenticated file.
    std::string message{}; ///< File, logical field and source location when available.
};
/// @brief Load and validate a v1 case and all referenced product bytes.
/// @param path Path to the root YAML document. Relative inputs resolve from its directory.
/// @return Owned, typed inputs or the first validation failure.
[[nodiscard]] std::expected<Case, Diagnostic> read(std::filesystem::path path);
} // namespace conjkit::case_io
