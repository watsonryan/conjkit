/**
 * @file remedy.hpp
 * @brief Select what to check from the stable identifier of an unavailable result.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>

#include <array>
#include <string_view>
#include <utility>

namespace conjkit::case_io {
/// @brief Find the remedy for a reason identifier by exact match.
/// @param reason Identifier from a screen, probability or trajectory result, or a field fault.
/// A detail may follow the identifier after a space.
/// @return The remedy for that identifier, or Remedy::unspecified for any other text.
[[nodiscard]] constexpr Remedy remedy_of(std::string_view reason) noexcept {
    using enum Remedy;
    constexpr std::array known{
        std::pair{std::string_view{"missing_covariance"}, covariance},
        std::pair{std::string_view{"invalid_covariance"}, covariance},
        std::pair{std::string_view{"asymmetric_covariance"}, covariance},
        std::pair{std::string_view{"covariance"}, covariance},
        std::pair{std::string_view{"covariance_mismatch"}, covariance},
        std::pair{std::string_view{"missing_velocity_covariance"}, covariance},
        std::pair{std::string_view{"unexpected_velocity_covariance"}, covariance},
        std::pair{std::string_view{"encounter.bad_covariance"}, covariance},
        std::pair{std::string_view{"encounter.bad_joint_covariance"}, covariance},
        std::pair{std::string_view{"missing_dependence"}, dependence},
        std::pair{std::string_view{"unsupported_dependence"}, dependence},
        std::pair{std::string_view{"encounter.missing_dependence"}, dependence},
        std::pair{std::string_view{"missing_radius"}, radii},
        std::pair{std::string_view{"invalid_radius"}, radii},
        std::pair{std::string_view{"unknown_radii"}, radii},
        std::pair{std::string_view{"undersized_screen"}, radii},
        std::pair{std::string_view{"gap"}, spacing},
        std::pair{std::string_view{"spacing_limit"}, spacing},
        std::pair{std::string_view{"unsupported_frame"}, frame},
        std::pair{std::string_view{"invalid_frame"}, frame},
        std::pair{std::string_view{"frame_mismatch"}, frame},
        std::pair{std::string_view{"encounter.frame_mismatch"}, frame},
        std::pair{std::string_view{"encounter.slow_encounter"}, slow_encounter},
        std::pair{std::string_view{"linear_interpolation"}, velocity},
        std::pair{std::string_view{"outside_window"}, coverage},
        std::pair{std::string_view{"outside_usable_window"}, coverage},
        std::pair{std::string_view{"window_boundary"}, coverage},
        std::pair{std::string_view{"unsupported_boundary"}, coverage},
        std::pair{std::string_view{"encounter.outside_window"}, coverage},
        std::pair{std::string_view{"no_time_overlap"}, coverage},
        std::pair{std::string_view{"invalid_window"}, coverage},
    };
    const auto identifier = reason.substr(0, reason.find(' '));
    for (const auto& [name, remedy] : known)
        if (name == identifier) return remedy;
    return unspecified;
}
} // namespace conjkit::case_io
