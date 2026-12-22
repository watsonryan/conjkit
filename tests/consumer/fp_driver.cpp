/**
 * @file fp_driver.cpp
 * @brief Call the installed validators from a strict floating-point context.
 * @author Watson
 */
#include <conjkit/pc.hpp>
#include <conjkit/units.hpp>

#include <limits>

/// @brief Installed floor validator address taken under fast math.
extern decltype(&conjkit::pc::valid_floor) floor_validator;
/// @brief Installed policy validator address taken under fast math.
extern decltype(&conjkit::pc::valid_policy) policy_validator;

/// @return Nonzero if caller optimizations changed the covariance validation rules.
int main() {
    using namespace conjkit::pc;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    if (floor_validator(infinity) || floor_validator(nan)) return 1;
    if (policy_validator(CovariancePolicy::cara, infinity) ||
        policy_validator(CovariancePolicy::strict, nan))
        return 2;
    if (!floor_validator(1.) || !policy_validator(CovariancePolicy::strict, 0.)) return 3;
    return 0;
}
