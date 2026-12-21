/**
 * @file orbital_sampling.hpp
 * @brief Fixed-size Gaussian orbit-pair studies under elliptic two-body dynamics.
 * @author Watson
 */
#pragma once

#include <conjkit/geometry.hpp>
#include <conjkit/sampling.hpp>

#include <array>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string_view>
#include <variant>

/// @brief Host-only joint-state sampling and finite-window contact tests.
namespace conjkit::orbital_sampling {
/// @brief Simultaneous primary and secondary inertial states relative to the attracting body.
using Pair = std::array<CartesianState, 2>;
/// @brief Twelve rows and columns in primary XYZ, velocity XYZ, secondary XYZ, velocity XYZ order.
using Matrix = std::array<std::array<double, 12>, 12>;

/// @brief Physical inputs and numerical controls shared by every trial.
struct Window {
    double mu_m3_s2;             ///< Central gravitational parameter in m³/s², strictly positive.
    double begin_s;              ///< Inclusive start in seconds from the input epoch.
    double end_s;                ///< Inclusive end in seconds from the input epoch.
    double radius_m;             ///< Positive sum of the two hard-body radii in meters.
    double guard_m;              ///< Additional nonnegative separation uncertainty in meters.
    std::uint32_t max_intervals; ///< Maximum intervals examined per trial, from 1 through 65535.
};

/// @brief Frozen Monte Carlo plan with a supplied joint square root.
struct Study {
    Pair nominal;         ///< Simultaneous initial states in one inertial frame.
    Matrix factor;        ///< Multiplies twelve independent standard normals. Rows are in m or m/s.
    Window window;        ///< Common dynamical assumptions and search budget.
    std::uint64_t seed;   ///< Counter generator key shared by all workers.
    std::uint64_t trials; ///< Fixed positive total count through sampling::max_trials.
    double confidence;    ///< Confidence for each marginal one-sided binomial limit.
};

/// @brief Reason that an orbit, contact test or study could not be assessed.
enum class Error {
    invalid_input,      ///< Invalid study, nonfinite Cartesian state or invalid evaluation time.
    unsupported_orbit,  ///< A state does not define a resolved, bound, nonradial ellipse.
    covariance,         ///< Symmetry or positive-definiteness check failed.
    numerical_range,    ///< A necessary scale or computation was not representable.
    no_convergence,     ///< Kepler iteration failed to converge within its budget.
    unresolved_contact, ///< A possible contact remained at the search or arithmetic limit.
    work_limit,         ///< Requested sample or interval budget exceeds a supported limit.
    mixed_study,        ///< A shard belongs to a different study.
    incomplete          ///< Supplied ranges or counts do not form a valid partition.
};

/// @brief Name an orbital sampling failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_input:
        return "invalid_input";
    case Error::unsupported_orbit:
        return "unsupported_orbit";
    case Error::covariance:
        return "covariance";
    case Error::numerical_range:
        return "numerical_range";
    case Error::no_convergence:
        return "no_convergence";
    case Error::unresolved_contact:
        return "unresolved_contact";
    case Error::work_limit:
        return "work_limit";
    case Error::mixed_study:
        return "mixed_study";
    case Error::incomplete:
        return "incomplete";
    }
    return "unknown";
}

/// @brief A failed trial invalidates its entire shard and is never counted as a miss.
struct Failure {
    std::variant<Error, sampling::Error> cause; ///< Orbital error or original binomial error.
    std::optional<std::uint64_t> trial; ///< Global trial index, absent for a plan or count error.
};

/// @brief Resolved finite-window outcome for an individual deterministic orbit pair.
struct Contact {
    bool hit; ///< True when the spheres overlap at some time in the specified window.
    std::uint32_t intervals; ///< Number of search intervals examined.
};

/// @brief Partial study result, retaining exact plan identity.
struct Shard {
    Study study;         ///< All inputs used by this worker.
    std::uint64_t first; ///< Global zero-based trial at which the worker started.
    std::uint64_t count; ///< Number of consecutive trials processed successfully.
    std::uint64_t hits;  ///< Number of trials with at least one contact.
};

/// @brief Empirical frequency and separate one-sided limits for a complete fixed-size study.
struct Estimate {
    sampling::Counts counts; ///< Validated sample count and integer hits.
    double probability;      ///< Fraction of trials with contact.
    sampling::Limits limits; ///< Clopper-Pearson limits, each at the requested confidence.
};

/// @brief Check shared orbital and timing controls without propagating.
/// @param w Time interval, physical parameters and work limits.
/// @return Success or an input or work error.
[[nodiscard]] std::expected<void, Error> validate(const Window& w) noexcept;

/// @brief Check a complete sampling plan without drawing a trial.
/// @param study Distribution, window and fixed trial budget.
/// @return Success or an input or work error.
[[nodiscard]] std::expected<void, Error> validate(const Study& study) noexcept;

/// @brief Compare every model parameter and budget for partition compatibility.
/// @param a Reference ensemble.
/// @param b Worker ensemble.
/// @return True if every input agrees.
[[nodiscard]] bool same(const Study& a, const Study& b) noexcept;

/// @brief Factor a symmetric positive-definite joint covariance without repair.
/// @param covariance Covariance of the twelve SI components in the order of Matrix.
/// @return Lower triangular factor in meters and meters per second or a typed error.
[[nodiscard]] std::expected<Matrix, Error> cholesky(const Matrix& covariance) noexcept;

/// @brief Evaluate a bound elliptic two-body state.
/// @param initial Inertial position and velocity in SI at elapsed time zero.
/// @param mu_m3_s2 Central gravitational parameter in m³/s².
/// @param elapsed_s Signed elapsed time in seconds.
/// @return Propagated Cartesian state or an unsupported or numerical failure.
[[nodiscard]] std::expected<CartesianState, Error>
propagate(const CartesianState& initial, double mu_m3_s2, double elapsed_s) noexcept;

/// @brief Test a complete time window by bounding trajectory deviations from each chord.
/// @param initial Pair of common-epoch inertial states.
/// @param window Time span, dynamics, radii, extra error margin and interval budget.
/// @return Contact outcome or an explicit failure, including unresolved near-tangencies.
[[nodiscard]] std::expected<Contact, Error> contact(const Pair& initial,
                                                    const Window& window) noexcept;

/// @brief Reproduce one draw before propagation for diagnostics.
/// @param study Fixed initial distribution and study parameters.
/// @param trial Zero-based global index less than the fixed trial count.
/// @return Jointly sampled states or a typed input or arithmetic failure.
[[nodiscard]] std::expected<Pair, Error> draw(const Study& study, std::uint64_t trial) noexcept;

/// @brief Sample a contiguous interval of global trials without adaptive stopping.
/// @param study Fixed study parameters.
/// @param first First trial index starting at zero.
/// @param count Positive shard size through sampling::max_shard_trials.
/// @return Complete shard or failure identifying the first unsuccessful trial.
[[nodiscard]] std::expected<Shard, Failure> sample(const Study& study, std::uint64_t first,
                                                   std::uint64_t count) noexcept;

/// @brief Validate a complete partition before evaluating binomial limits.
/// @param study Expected fixed plan with its original trial count and confidence.
/// @param shards Consecutive shards sorted by starting index.
/// @return Counts, hit fraction and separate one-sided limits or a typed failure.
[[nodiscard]] std::expected<Estimate, Failure> aggregate(const Study& study,
                                                         std::span<const Shard> shards) noexcept;
} // namespace conjkit::orbital_sampling
