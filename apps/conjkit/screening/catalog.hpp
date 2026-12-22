/**
 * @file catalog.hpp
 * @brief Configure a catalog screen or compare two supplied primary tracks.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include "screening/options.hpp"

namespace conjkit::case_io::pair {
/// @brief Directory of secondary tracks and an optional replacement for the primary.
struct Catalog {
    std::filesystem::path directory; ///< Nonrecursive directory of ephemerides.
    std::optional<Object> proposed;  ///< Supplied alternative for the same primary.
    std::optional<std::map<std::string, double>> radii; ///< Secondary radii by object ID.
    /// @brief Maximum number of concurrent catalog workers.
    std::size_t jobs{1}, top{}; ///< Worker bound and optional terminal row limit.
    std::string sort{"file"};   ///< Sort key, with filename as stable tie breaker.
    bool progress{};            ///< Write throughput and remaining time to stderr.
};

/// @brief Screen each secondary, optionally comparing two versions of the primary.
/// @param options Shared screening settings and primary path.
/// @param catalog Directory, reporting controls and optional proposal.
/// @return Zero for complete work or four for unresolved required evidence.
Exit run_catalog(Options options, Catalog catalog);
} // namespace conjkit::case_io::pair
