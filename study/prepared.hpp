/**
 * @file prepared.hpp
 * @brief Share immutable product references and pair normalization between preparation and
 * execution.
 * @author Watson
 */
#pragma once
#include <conjkit/study.hpp>
#include <conjkit/io/trajectory.hpp>

namespace conjkit::study {
/// @brief Original typed inputs and normalized duties in canonical order.
struct PreparedStudy::Data {
    StudySpec spec;           ///< All requests and source products.
    std::vector<Duty> duties; ///< Planned inventory, independent of solver output.
    std::unique_ptr<const hall::Encounter> hall_input; ///< Inertial inputs for Hall comparisons.
    /// @brief Borrow only the frozen study's own immutable sources. Never duplicate their knots.
    struct Pair {
        const Product* primary;   ///< First effective product.
        const Product* secondary; ///< Second effective product.
        digest::Hash support;     ///< Digest of the normalized pair at preparation.
    };
    std::vector<Pair> pairs;    ///< Constant-size references per duty.
    std::vector<Status> status; ///< Per-duty input eligibility.
};

namespace detail {
/// @brief Bind the executor's point to the exact source and physical support.
/// @param prepared Frozen inputs and requests.
/// @param row A computed plane result.
/// @param visit Campaign visit or null for a fixed plane.
/// @return Local comparison identity shared by estimators with the same model.
[[nodiscard]] digest::Hash point_scope(const PreparedStudy& prepared, const Row& row,
                                       const Visit* visit) noexcept;

/// @brief Copy each pair's original time and covariance support into an immutable ledger.
/// @param c Campaign settings, including the complete requested window.
/// @param a First source.
/// @param b Second source.
/// @return Normalized pair without implicit maneuver application or time intersection.
inline auto pair_view(const Campaign& c, const Product& a, const Product& b) {
    auto source = [](const Product& p) -> trajectory::Input {
        return std::visit(
            [&]<class T>(const T& input) -> trajectory::Input {
                return trajectory::ProductSource<T>{input,     p->id, p->revision,  {}, p->error,
                                                    p->source, {},    p->boundaries};
            },
            p.input());
    };
    const std::array inputs{source(a), source(b)};
    return trajectory::normalize_mixed(inputs, {c.offsets, c.offsets_end}, c.window);
}
} // namespace detail
} // namespace conjkit::study
