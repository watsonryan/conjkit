/**
 * @file screen_input.hpp
 * @brief Reuse decoded trajectories across catalog screens and comparisons.
 * @author Watson
 */
#pragma once
#include "screen.hpp"
#include <conjkit/io/trajectory.hpp>
#include <variant>

namespace conjkit::case_io::pair {
/// @brief Translate common inertial axes without rotating inputs.
/// @param name Exact frame designation.
/// @return Recognized frame.
ReferenceFrame frame(std::string_view name);

/// @brief Require a positive gap representable in integer nanoseconds.
/// @param seconds Maximum original spacing in SI seconds.
/// @return Exact resolution supported by the trajectory ledger.
std::chrono::nanoseconds gap(double seconds);

/// @brief Resolve an ISO UTC timestamp using the same offset table as trajectory inputs.
/// @param text UTC label with an optional Z and up to nine fractional digits.
/// @return Absolute TAI instant, or a command diagnostic outside the table.
Instant absolute_utc(std::string_view text);

/// @brief Resolve a decoded provider timestamp against the pinned offsets.
/// @param label UTC civil date and elapsed time since midnight.
/// @return Absolute TAI instant, or a command diagnostic outside the table.
Instant absolute_utc(io::Utc label);

/// @brief Format a decoded civil timestamp without a time scale conversion.
/// @param label A provider UTC date and elapsed time since midnight.
/// @return Calendar timestamp with nine fractional digits and a trailing Z.
std::string format_utc(io::Utc label);

/// @brief Look up the UTC offset in effect at a provider epoch.
/// @param label UTC civil date and elapsed time since midnight.
/// @return TAI minus UTC in seconds, absent for invalid or uncovered epochs.
std::optional<std::chrono::seconds> utc_offset(io::Utc label);

/// @brief One decoded trajectory with its original state and covariance grids.
struct Product {
    std::variant<trajectory::NativeProduct, io::Oem> data; ///< Original segments and samples.
    std::string id;                    ///< Display ID after applying any caller override.
    ReferenceFrame frame{};            ///< Common inertial axes of all segments.
    bool oem{};                        ///< True when the provider supplies an OEM object ID.
    bool ocm{};                        ///< True for an OCM decoded into the native representation.
    std::optional<Instant> od_epoch{}; ///< Orbit determination epoch reported by the provider.
    std::vector<trajectory::Boundary> boundaries{}; ///< Explicit joins between touching segments.
    bool relative{};           ///< Shared elapsed seconds instead of an absolute epoch.
    Instant first{};           ///< First usable epoch.
    Instant last{};            ///< Last usable epoch. Interior gaps are retained.
    digest::Hash provenance{}; ///< Identity of the exact input files and nominal motion assumption.
};

/// @brief Preserve declared axes and attach optional covariance on its own time grid.
/// @param[in,out] object Source specification with frame and display ID filled on return.
/// @param fallback Default label for a CSV without an explicit ID.
/// @return Source ready to normalize with each companion trajectory.
Product read_product(Object& object, std::string fallback);

/// @brief Inspect one trajectory with the same original spacing rules as a pair.
/// @param product Decoded trajectory with its original samples.
/// @param max_gap Largest accepted spacing between original samples.
/// @param window Optional limits in the time convention of the input.
/// @return One normalized track over the selected part of its usable interval.
Inputs normalize_single(const Product& product, std::chrono::nanoseconds max_gap,
                        const Window& window);

/// @brief Normalize a pair on its usable overlap, optionally shared with another scenario.
/// @param a Primary trajectory in the requested scenario.
/// @param b Secondary trajectory.
/// @param max_gap Largest accepted spacing between original samples.
/// @param other_primary Alternate trajectory of the primary, used only to restrict the window.
/// @param window Optional limits in the common time convention.
/// @return Owning pair ledger with original gaps and interpolation stencils preserved.
Inputs normalize_pair(const Product& a, const Product& b, std::chrono::nanoseconds max_gap,
                      const Product* other_primary = nullptr, const Window& window = {});
} // namespace conjkit::case_io::pair
