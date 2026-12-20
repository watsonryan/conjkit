/**
 * @file rates_field.hpp
 * @brief Whitened Gaussian field and surface integration results shared by the rate estimators.
 * @author Watson
 */
#pragma once

#include <conjkit/rates.hpp>

namespace conjkit::rates::detail {
/// @brief First and second variations of a Gaussian after whitening at the epoch.
struct Expansion {
    Vec3 velocity{};      ///< Standardized velocity.
    Vec3 acceleration{};  ///< Standardized acceleration.
    Covariance3 first{};  ///< Linear covariance coefficient.
    Covariance3 second{}; ///< Quadratic covariance coefficient.
    double log_first{};   ///< Linear log-determinant coefficient.
    double log_second{};  ///< Quadratic log-determinant coefficient.
    bool straight{};      ///< Exact frozen-covariance, constant-velocity case.
};

/// @brief Common data for the inward Gaussian flux on a sphere.
struct Field {
    Vec3 origin{};          ///< Conditional mean velocity at zero separation.
    Covariance3 change{};   ///< Conditional velocity gradient times the radius.
    Covariance3 noise{};    ///< Conditional covariance in CARA mode, its lower factor otherwise.
    Vec3 center{};          ///< Whitened vector from the mean to the origin.
    Covariance3 sphere{};   ///< Whitened sphere coordinate map.
    Vec3 axis{};            ///< Polar direction opposing the velocity at zero.
    Vec3 tangent{};         ///< First transverse direction.
    Vec3 normal{};          ///< Second transverse direction.
    double log_factor{};    ///< Log density normalization times radius squared.
    double frequency{};     ///< Local standardized motion and covariance change per second.
    bool deterministic{};   ///< Vanishing conditional velocity dispersion.
    const Field* earlier{}; ///< Density before an orbital peak.
    const Field* later{};   ///< Density after an orbital peak.
    Vec3 odd{};  ///< Odd cross terms removed from the time derivative of precision times position.
    Vec3 even{}; ///< Even cross terms removed from the corresponding second derivative.
    double spacing{};    ///< Time difference from an orbital peak in seconds.
    double transition{}; ///< Half width for the finite-noise transition across the horizon.
    bool split{};        ///< A single velocity sign change can be isolated on each meridian.
    std::optional<Expansion> expansion; ///< Present for the analytical time reduction.
    std::optional<Vec3> cara_velocity;  ///< Nominal drift in the CARA nonpositive-variance limit.
    bool conditional_limit{}; ///< The reduced Hall method uses the conditional drift at zero
                              ///< dispersion.
    bool mixed{}; ///< The CARA radial variance has both positive and negative directions.
    mutable std::size_t nonpositive{}; ///< Angular evaluations at nonpositive variance.
    mutable std::size_t negative{};    ///< Subset evaluated at strictly negative variance.
};

/// @brief Angular quadrature result, with optional rate moments.
struct Integral {
    Rate diagnostic; ///< Zeroth integral and numerical refinement details.
    Vec3 moments;    ///< Integrated mass or rate and raw time moments.
};

/**
 * @brief Compute a Cholesky factor without modifying a supplied covariance.
 * @param a Symmetric matrix.
 * @param semidefinite Accept an exact zero pivot with a zero trailing column.
 * @return Lower triangle or a covariance error.
 */
std::expected<Covariance3, Error> factor(const Covariance3& a, bool semidefinite) noexcept;

/**
 * @brief Prepare Gaussian flow data and optional time derivatives.
 * @param flow Joint position and conditional velocity data.
 * @param radius Collision radius in meters.
 * @param arc Epoch model for the analytical time reduction, or null for a rate.
 * @param conditional_limit Retain the conditional drift at zero variance in the Hall time
 * reduction.
 * @return Prepared field or input error.
 */
std::expected<Field, Error> prepare(const Flow& flow, double radius, const Arc* arc,
                                    bool conditional_limit = false) noexcept;

/**
 * @brief Double both angular orders until two successive changes agree.
 * @param f Prepared Gaussian field.
 * @param options Angular limits and tolerances.
 * @param allowance Remaining angular node budget.
 * @param[in,out] work Optional cumulative angular work and last-change diagnostics.
 * @return Full angular integral and diagnostics or failure.
 */
std::expected<Integral, Error> angular(const Field& f, Surface options, std::size_t allowance,
                                       Work* work = nullptr) noexcept;

/// @brief Evaluate the independent 50-node Lebedev rule on a time-reduced field.
/// @param peak Surface field at the orbital density maximum.
/// @return Integrated count or the first failed direction.
std::expected<double, Error> lebedev(const Field& peak) noexcept;
} // namespace conjkit::rates::detail
