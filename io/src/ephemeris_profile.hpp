/**
 * @file ephemeris_profile.hpp
 * @brief Classify the interpolation declaration retained by the provider OEM readers.
 * @author Watson
 */
#pragma once
#include <conjkit/trajectory.hpp>
#include <conjkit/io/products.hpp>

/// @brief Internal OEM contract shared by geometry and probability consumers.
namespace conjkit::ephemeris::detail {
/// @brief Position polynomial declared by one source block.
using Profile = trajectory::Profile;

/// @brief Interpret only explicitly supported combinations of method and degree.
/// @param segment Provider block, possibly modified after decoding.
/// @return Method family or an explicit disposition for unsupported or malformed input.
inline Profile profile(const io::Segment& segment) noexcept {
    const auto& method = segment.interpolation;
    const auto degree = segment.degree;
    if (!method) return degree ? Profile::invalid : Profile::unspecified;
    if (degree == 0) return Profile::invalid;
    if (*method == "LINEAR") return degree.value_or(1) == 1 ? Profile::linear : Profile::invalid;
    if (*method == "LAGRANGE" && degree == 1) return Profile::linear;
    if (*method == "HERMITE" && degree == 3) return Profile::cubic;
    return Profile::unsupported;
}
} // namespace conjkit::ephemeris::detail
