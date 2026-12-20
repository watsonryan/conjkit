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
/// @brief One decoded trajectory with its original state and covariance grids.
struct Product {
    std::variant<trajectory::NativeProduct, io::Oem> data; ///< Original segments and samples.
    std::string id;            ///< Display ID after applying any caller override.
    ReferenceFrame frame{};    ///< Common inertial axes of all segments.
    bool oem{};                ///< True when the provider supplies an OEM object ID.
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

/// @brief Normalize a pair on its usable overlap, optionally shared with another scenario.
/// @param a Primary trajectory in the requested scenario.
/// @param b Secondary trajectory.
/// @param max_gap Largest accepted spacing between original samples.
/// @param other_primary Alternate trajectory of the primary, used only to restrict the window.
/// @return Owning pair ledger with original gaps and interpolation stencils preserved.
Inputs normalize_pair(const Product& a, const Product& b, std::chrono::nanoseconds max_gap,
                      const Product* other_primary = nullptr);
} // namespace conjkit::case_io::pair
