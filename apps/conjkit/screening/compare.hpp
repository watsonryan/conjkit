/**
 * @file compare.hpp
 * @brief Screen one catalog member against the nominal and optional proposed trajectories.
 * @author Watson
 */
#pragma once
#include "inputs/identity.hpp"
#include "inputs/types.hpp"
#include <cstddef>
#include <exception>
#include <optional>
#include <string>
#include <string_view>

namespace conjkit::case_io::pair {
struct Catalog;
struct Options;
struct Product;

/// @brief Compare supplied trajectories over the same interval for each catalog member.
namespace comparison {
/// @brief Retain one catalog member after releasing its interpolation and screening workspace.
struct Entry {
    IdentityKeys keys;          ///< Provider evidence retained for duplicate detection.
    std::string id;             ///< Object identifier.
    std::string file;           ///< Original file name.
    std::string data;           ///< Serialized JSON member.
    std::string csv;            ///< Summary row.
    std::string text;           ///< Console summary.
    std::string_view delta{};   ///< Any-visit change on a common window.
    bool finished{};            ///< All required classifications succeeded.
    bool clipped{};             ///< The requested window exceeded the available overlap.
    std::size_t confirmed{};    ///< Confirmed visits across the evaluated paths.
    std::size_t missing{};      ///< Visits missing a requested probability estimate.
    std::size_t unresolved{};   ///< Possible visits or visits without resolved minimum geometry.
    std::optional<double> pc;   ///< Highest available local probability across the evaluated paths.
    std::optional<double> miss; ///< Minimum resolved separation in meters.
    std::optional<Instant> tca; ///< First estimated closest approach.
    std::exception_ptr error;   ///< Worker fault, raised in filename order.

    /// @brief Preserve mandatory review items when the operator limits routine output.
    /// @return True if this row must remain visible regardless of rank.
    bool attention() const { return !finished || clipped || missing || unresolved; }
    /// @brief Order gaps, introduced encounters and missing probability before routine rows.
    /// @return Ascending review order with incomplete coverage first.
    int priority() const {
        if (!finished || clipped || unresolved) return 0;
        if (delta == "introduced") return 1;
        if (missing) return 2;
        return confirmed ? 3 : 4;
    }
};

/// @brief Require matching spacecraft IDs unless a CSV leaves the identity unverified.
/// @param nominal Primary trajectory used as the baseline.
/// @param proposed Alternative trajectory supplied for the same spacecraft.
/// @return Provider evidence or the caller's assumption when a CSV lacks identifiers.
IdentityDecision require_same_primary(const Product& nominal, const Product& proposed);

/// @brief Label the shared time interval and per-trajectory distance and risk statistics.
/// @param compare Include the proposed trajectory columns.
/// @return Complete CSV header line.
std::string headings(bool compare);

/// @brief Screen a member in an isolated worker, leaving a row even without an overlap.
/// @param[out] entry Member statistics, coverage and requested output records.
/// @param o Per-member settings to populate.
/// @param file Secondary ephemeris with optional covariance file.
/// @param a Shared nominal primary.
/// @param proposed Optional proposed primary over the same interval.
/// @param catalog Object radii and file locations.
void analyze(Entry& entry, Options o, Object file, const Product& a, const Product* proposed,
             const Catalog& catalog);
} // namespace comparison
} // namespace conjkit::case_io::pair
