/**
 * @file covariance_policy.hpp
 * @brief Covariance handling shared by the plane, orbital and sampling calculations.
 * @author Watson
 */
#pragma once

#include <cstdint>

namespace conjkit::pc {
/// @brief Select the treatment of deficient variances at a method's conditioning step.
enum class CovariancePolicy : std::uint8_t {
    cara,  ///< Apply the corresponding CARA method's clipping rule.
    strict ///< Keep the input covariance and reject unresolved distributions.
};
} // namespace conjkit::pc
