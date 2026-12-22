/**
 * @file radius.hpp
 * @brief Hard-body radius as its own type, so no other length or number can take its place.
 * @author Watson
 */
#pragma once

namespace conjkit {

/// @brief Hard-body radius of one object, or the combined radius of both objects.
/// @details Brace the value at the call: `pc::disk(plane, {5.})` or
/// `HardBodyRadius{5.}`. A bare number does not convert.
struct HardBodyRadius {
    double meters; ///< Positive, finite length in meters. Checked by the estimator.
};

} // namespace conjkit
