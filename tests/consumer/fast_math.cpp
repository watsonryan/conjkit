/**
 * @file fast_math.cpp
 * @brief Take validator addresses in a translation unit built with fast math.
 * @author Watson
 */
#include <conjkit/pc.hpp>

// An inline validator could emit a local definition with finite-only assumptions.
/// @brief Installed floor validator address taken under fast math.
auto floor_validator = &conjkit::pc::valid_floor;
/// @brief Installed policy validator address taken under fast math.
auto policy_validator = &conjkit::pc::valid_policy;
