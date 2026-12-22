/**
 * @file scaling.cpp
 * @brief Ordered covariance sweep and analytic scale-independent Gaussian disk bound.
 * @author Watson
 */
#include <conjkit/scaling.hpp>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "Covariance scaling bounds require strict floating point"
#endif

namespace conjkit::scaling {
namespace {
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
/// @brief Strict lower bound on e, below the exact sum of 1/i! from i = 0 through 17.
constexpr double e_lower = 0x1.5bf0a8b145768p+1;

/**
 * @brief Check the runtime arithmetic assumptions of both calculations.
 * @return True for round-to-nearest and gradual underflow.
 */
bool supported() noexcept {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    return std::fegetround() == FE_TONEAREST && tiny + tiny > tiny;
}

/**
 * @brief Lower a nonnegative elementary result by one binary64 step, stopping at zero.
 * @param x Rounded nonnegative quantity.
 * @return Lower bound in the same units.
 */
double down(double x) noexcept {
    return std::nextafter(x, 0.);
}

/**
 * @brief Raise an elementary result by one binary64 step.
 * @param x Rounded nonnegative quantity.
 * @return Upper bound in the same units.
 */
double up(double x) noexcept {
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}

/**
 * @brief Apply one multiplier while preserving unavailable baseline and failed-row evidence.
 * @param plane Original mean in meters and covariance in square meters.
 * @param radius Positive disk radius in meters.
 * @param k Dimensionless covariance multiplier.
 * @param nominal Disk result on the original inputs.
 * @return Disk estimate for the scaled covariance or the failing reason.
 */
Outcome evaluate(pc::Plane plane, double radius, double k, const Outcome& nominal) noexcept {
    if (!std::isfinite(k) || k <= 0.) return std::unexpected(pc::Error::invalid_input);
    if (k == 1.) return nominal;
    if (!nominal && (nominal.error() == pc::Error::invalid_input ||
                     nominal.error() == pc::Error::not_positive_definite ||
                     nominal.error() == pc::Error::ill_conditioned))
        return nominal;
    for (double* entry : {&plane.xx_m2, &plane.xy_m2, &plane.yy_m2}) {
        if (*entry == 0.) continue;
        *entry *= k;
        if (!std::isnormal(*entry)) return std::unexpected(pc::Error::numerical_range);
    }
    return pc::disk(plane, HardBodyRadius{radius});
}
} // namespace

std::expected<Study, Error> sweep(pc::Plane plane, HardBodyRadius radius,
                                  std::span<const double> multipliers,
                                  std::span<Sample> output) noexcept {
    const double radius_m = radius.meters;
    if (multipliers.empty()) return std::unexpected(Error::empty_request);
    if (output.size() < multipliers.size()) return std::unexpected(Error::insufficient_storage);
    if (!supported()) return std::unexpected(Error::unsupported_environment);

    Study study{};
    study.nominal = pc::disk(plane, radius);
    bool sampled_smaller = false;
    for (double k : multipliers) {
        const auto i = study.used++;
        auto& row = output[i];
        row = {k, evaluate(plane, radius_m, k, study.nominal)};
        if (!row.estimate) {
            ++study.failed;
            continue;
        }
        const double p = row.estimate->probability;
        if (!study.sampled_peak || p > output[*study.sampled_peak].estimate->probability)
            study.sampled_peak = i;
        if (k < 1. && study.nominal) {
            sampled_smaller = true;
            if (p > study.nominal->probability) study.dilution = Dilution::larger_on_shrinking;
        }
    }
    if (sampled_smaller && study.failed == 0 && study.dilution == Dilution::inconclusive)
        study.dilution = Dilution::no_sampled_increase;
    return study;
}

std::expected<Bound, Error> global_bound(pc::Plane plane, HardBodyRadius radius) noexcept {
    const double radius_m = radius.meters;
    if (!supported()) return std::unexpected(Error::unsupported_environment);
    const auto [x, y] = plane.mean_m;
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(plane.xx_m2) ||
        !std::isfinite(plane.xy_m2) || !std::isfinite(plane.yy_m2) || !std::isfinite(radius_m) ||
        radius_m <= 0.)
        return std::unexpected(Error::invalid_input);

    // Normalize the covariance by its larger diagonal. One diagonal is now
    // exactly one. Bound the determinant below, the maximum row sum above.
    const auto [small, large] = std::minmax(plane.xx_m2, plane.yy_m2);
    if (small <= 0. || std::abs(plane.xy_m2) >= large) return std::unexpected(Error::covariance);
    const double b = plane.xy_m2 == 0. ? 0. : up(std::abs(plane.xy_m2) / large);
    const double det_low = down(small / large) - (b == 0. ? 0. : up(b * b));
    if (!(det_low > 0.) || down(det_low) == 0.) return std::unexpected(Error::covariance);
    const double root_det = down(std::sqrt(down(det_low)));
    const double lambda = up(1. + b);

    // Use the larger absolute component as the distance unit. This avoids
    // squaring large or tiny lengths and preserves exact on-axis tangency.
    const double scale = std::max(std::abs(x), std::abs(y));
    if (scale == 0.) return Bound{1., BoundSource::unit};
    const double side = down(std::min(std::abs(x), std::abs(y)) / scale);
    const double distance = std::max(1., down(std::sqrt(down(1. + down(side * side)))));
    const double scaled_radius = radius_m == scale ? 1. : up(radius_m / scale);
    if (distance < scaled_radius) return Bound{1., BoundSource::unit};

    // The disk lies in a half-space through the mean. A density envelope
    // can improve on 1/2 for larger offsets.
    constexpr Bound half{.5, BoundSource::half_space};
    const double gap = down(distance - scaled_radius);
    if (gap == 0.) return half;
    const double ratio = up(scaled_radius / gap);
    const double upper = up(up(up(ratio * ratio) * lambda) / down(e_lower * root_det));
    if (upper >= .5) return half;
    return Bound{upper, BoundSource::density};
}
} // namespace conjkit::scaling
