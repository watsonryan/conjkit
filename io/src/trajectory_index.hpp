/**
 * @file trajectory_index.hpp
 * @brief Reuse original source epochs and error contracts without dense normalized histories.
 * @author Watson
 */
#pragma once
#include <conjkit/io/trajectory.hpp>
#include "trajectory/normalization.hpp"
#include <string_view>

/// @brief Internal trajectory support shared by host screeners.
namespace conjkit::trajectory::detail {
/// @brief Verified source metadata borrowing the original provider stencils.
struct Indexed {
    std::uint64_t id{};           ///< Object key used in the inner screening loop.
    std::uint64_t revision{};     ///< Revision checked on sparse replacement.
    std::string_view object_id{}; ///< Name from the borrowed product.
    Input source;                 ///< Original product and pre-clipping error contract.
    std::vector<Block> blocks;    ///< TAI sample axes, one per original segment.
    std::vector<Instant> knots;   ///< Only this object's internal breaks and requested endpoints.
    digest::Hash provenance;      ///< Product and model identity including UTC offsets.
    /// @brief Derive a restricted physical arc directly from the original source.
    /// @param req Frozen profile and spacing rules.
    /// @param lo Inclusive lower TAI edge.
    /// @param hi Inclusive upper TAI edge.
    /// @return Original brackets, bounded controls and covariance disposition.
    /// @pre Both instants lie in one closed interval of knots and lo precedes hi.
    [[nodiscard]] Arc arc(const Request& req, Instant lo, Instant hi) const noexcept;
};

/// @brief Validate one source and retain its knot index independently of the fleet grid.
/// @param src Borrowed product and declared model.
/// @param table Pinned UTC conversions.
/// @param req Validated policy and requested TAI range.
/// @return Reusable index, or the first fault of the source.
[[nodiscard]] std::expected<Indexed, Issue> bind(const Input& src, io::OffsetTable table,
                                                 const Request& req);
} // namespace conjkit::trajectory::detail
