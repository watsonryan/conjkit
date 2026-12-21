/**
 * @file trajectory.hpp
 * @brief Reuse decoded trajectories across catalog screens and comparisons.
 * @author Watson
 */
#pragma once
#include "inputs/identity.hpp"
#include "inputs/types.hpp"
#include <array>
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
    ObjectIdentity identity;           ///< Provider fields independent of caller labels.
    std::optional<Instant> od_epoch{}; ///< Orbit determination epoch reported by the provider.
    bool relative{};                   ///< Shared elapsed seconds instead of an absolute epoch.
    Instant first{};                   ///< First usable epoch.
    Instant last{};                    ///< Last usable epoch. Interior gaps are retained.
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

/// @brief Read, validate and normalize the two sources on their common interval.
/// @param objects Files and optional metadata. Missing labels are filled on return.
/// @param max_gap Largest accepted original state spacing.
/// @return The common ledger and its time convention.
/// @param window Requested limits in the original time convention.
Inputs load_inputs(std::array<Object, 2>& objects, std::chrono::nanoseconds max_gap,
                   const Window& window = {});

/// @brief Format an absolute epoch when covered by the frozen offset schedule.
/// @param t Absolute TAI instant.
/// @return UTC label with nanosecond precision if covered.
std::optional<std::string> utc_label(Instant t);
} // namespace conjkit::case_io::pair
