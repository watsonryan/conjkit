/**
 * @file trajectory.hpp
 * @brief Bind decoded OEMs and mixed catalogs to the native trajectory domain.
 * @author Watson
 */
#pragma once
#include <conjkit/io/transport.hpp>
#include <conjkit/trajectory.hpp>
#include <variant>

namespace conjkit::trajectory {
/// @brief Source with UTC labels and a pinned conversion schedule.
using Source = ProductSource<io::Oem>;
/// @brief One borrowed source in a heterogeneous catalog.
using Input = std::variant<Source, NativeSource>;

/**
 * @brief Freeze original state and covariance brackets on the union of all required edges.
 * @param sources Distinct objects in caller order, with at least one product.
 * @param table Pinned UTC schedule covering all source and metadata epochs.
 * @param request TAI interval, inertial axes, original spacing limit and extra split instants.
 * @return Owning normalized tracks or the first rejected input, never a partial ledger.
 * @details Model bounds, if supplied, apply before numerical construction and restriction.
 *          Their derivative component is per original normalized time, in meters.
 */
[[nodiscard]] std::expected<Ledger, Issue> normalize(std::span<const Source> sources,
                                                     io::OffsetTable table, const Request& request);

/// @brief Normalize native and OEM products together in caller order.
/// @param sources Native and OEM products with distinct IDs.
/// @param table Pinned time conversions for OEMs only.
/// @param request TAI interval, interpolation settings and work limits.
/// @return Owning normalized tracks, or the first input that fails validation.
[[nodiscard]] std::expected<Ledger, Issue>
normalize_mixed(std::span<const Input> sources, io::OffsetTable table, const Request& request);

} // namespace conjkit::trajectory
