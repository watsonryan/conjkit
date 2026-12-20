/**
 * @file hall_overlap.hpp
 * @brief Joint Gaussian coordinates, local overlap and peak search shared by the Hall estimators.
 * @author Watson
 */
#pragma once
#include "hall_orbit.hpp"

#include <array>
#include <cmath>
#include <expected>

namespace conjkit::hall::detail {
/// @brief A row of the correlated pair's Cartesian state or Jacobian.
using Row = std::array<double, 12>;
/// @brief Joint uncertainty factor.
using Joint = std::array<Row, 12>;
/// @brief Map from twelve standardized errors to six state components.
using Map = std::array<Row, 6>;

/// @brief Dot product of two rows of the joint error map.
/// @param a First twelve-vector.
/// @param b Second twelve-vector.
/// @return Scalar product.
inline double inner(const Row& a, const Row& b) noexcept {
    double sum = 0.;
    for (int i = 0; i < 12; ++i)
        sum = std::fma(a[i], b[i], sum);
    return sum;
}

/// @brief Inverse covariance and natural log determinant of the relative position.
struct Metric {
    Covariance3 precision{}; ///< Inverse position covariance.
    double log_det{};        ///< Natural logarithm of the position determinant in SI units.
};

/// @brief Initial elements and the map from standardized errors to orbital elements.
struct Orbit {
    Elements epoch{};  ///< Orbital elements at the nominal state.
    Map uncertainty{}; ///< Derivatives relative to joint Gaussian coordinates.
};

/// @brief Pair with precomputed epoch derivatives and rectilinear diagnostics.
struct Pair {
    rates::Remediation&
        diagnostics;            ///< Caller-owned accumulator shared by all temporary peak searches.
    rates::Conditioning policy; ///< Strict validation or CARA covariance treatment.
    bool independent;           ///< True when the two objects have no cross-covariance.
    bool ephemeris;             ///< The ephemeris variant omits the standalone inverse-sum floor.
    std::array<Orbit, 2> orbits{}; ///< Primary and secondary orbital states.
    double mu{};                   ///< Gravitational parameter in SI units.
    double radius{};               ///< Combined radius in meters.
    double period{};               ///< Lesser orbital period in seconds.
    double linear_time{};          ///< Rectilinear density peak offset.
    double linear_width{};         ///< Rectilinear standard deviation of time.
    double linear_q{}; ///< Minimum of the rectilinear negative twice log density up to a constant.
    double speed{};    ///< Epoch relative speed.
};

/// @brief One local expansion of the Gaussian relative distribution.
struct Local {
    Overlap value{}; ///< Public moments and overlap diagnostics.
    Metric weight{}; ///< Metric of the relative position.
    double q{};      ///< Negative twice log density up to a constant.
    double time{};   ///< Epoch offset.
};

/// @brief Three density evaluations around a local minimum.
struct Peak {
    Local center{};                          ///< Nominal expansion point.
    std::array<rates::Gaussian, 3> states{}; ///< Equally spaced local Gaussian samples.
    double step{};                           ///< Time separation.
    double sigma{};                          ///< Curvature-derived time scale.
    unsigned iterations{};                   ///< Maximum overlap iterations.
};

/// @brief Establish the two epoch charts and a rectilinear estimate for the density peak.
/// @param e Common epoch encounter in SI units.
/// @param policy Covariance policy for all evaluations.
/// @param[in,out] diagnostics Accumulate all conditioning decisions during the calculation.
/// @param ephemeris Optional joint factor for an ephemeris evaluation at a prescribed epoch.
/// @return Prepared orbital distributions or a validation error.
[[nodiscard]] std::expected<Pair, Error> initialize(const Encounter& e, rates::Conditioning policy,
                                                    rates::Remediation& diagnostics,
                                                    const Joint* ephemeris = nullptr) noexcept;

/// @brief Iterate the minimum-norm Gaussian displacement satisfying coincident positions.
/// @param p Prepared pair.
/// @param t Requested epoch offset.
/// @param limit Maximum number of evaluations.
/// @param nominal Evaluate the unshifted linearization alone for a coarse survey.
/// @return Effective relative Gaussian or a typed failure.
[[nodiscard]] std::expected<Local, Error> local(const Pair& p, double t, unsigned limit,
                                                bool nominal = false) noexcept;

/// @brief Find the local density maximum through successive parabolic fits.
/// @param p Prepared orbit pair.
/// @param limit Maximum overlap iterations per epoch.
/// @param nominal Use unshifted linearizations for an initial survey.
/// @return Local peak geometry and adjacent samples or a search error.
[[nodiscard]] std::expected<Peak, Error> peak(const Pair& p, unsigned limit,
                                              bool nominal = false) noexcept;

/// @brief Convert an underlying surface error to a Hall failure.
/// @param error Failure from the angular kernel.
/// @return Corresponding Hall error.
[[nodiscard]] Error translate(rates::Error error) noexcept;

/// @brief Validate shared settings and prevent ignored time controls.
/// @param o Caller-supplied controls.
/// @param integral True for the three-dimensional integral.
/// @return True for admissible and compatible controls.
[[nodiscard]] bool valid(const Options& o, bool integral) noexcept;
} // namespace conjkit::hall::detail
