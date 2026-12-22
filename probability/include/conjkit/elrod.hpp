/**
 * @file elrod.hpp
 * @brief Miss-aligned Elrod disk integration with paired Chebyshev nodes.
 * @author Watson
 */
#pragma once
#include <conjkit/pc.hpp>
#include <conjkit/radius.hpp>

namespace conjkit::pc {
/// @brief Controls for a bounded second-kind Gauss-Chebyshev rule.
struct ElrodOptions {
    static constexpr unsigned lowest_order = 4;      ///< Minimum initial node count.
    static constexpr unsigned highest_order = 65536; ///< Maximum order at any refinement.
    unsigned order{64}; ///< Initial order in [4,65536], rounded upward to an even number.
    unsigned max_order{highest_order}; ///< Largest allowed refinement order.
    double minimum_variance_m2{};      ///< Positive override of the method floor in m².
    CovariancePolicy covariance_policy{CovariancePolicy::cara}; ///< PcElrod or strict validation.

    /// @return First paired order. Validate the requested order before rounding.
    [[nodiscard]] constexpr unsigned paired_order() const noexcept { return order + order % 2; }

    /// @return True when the initial paired rule fits the budget and variance floor is valid.
    [[nodiscard]] bool valid() const noexcept {
        return order >= lowest_order && order <= highest_order && max_order <= highest_order &&
               paired_order() <= max_order && valid_policy(covariance_policy, minimum_variance_m2);
    }

    /// @param other Settings from another request.
    /// @return True when every setting matches exactly.
    constexpr bool operator==(const ElrodOptions& other) const noexcept = default;
};
/// @brief Disk mass, original-axis moments and a miss-aligned Cholesky factor.
struct ElrodEstimate {
    double probability;     ///< Disk probability in the open unit interval.
    Plane conditioned;      ///< Actual Gaussian after any requested eigenvalue flooring.
    bool positive_definite; ///< Both original covariance eigenvalues were positive.
    bool remediated;        ///< A variance was changed to meet the requested floor.
    unsigned order;         ///< Last accepted even order.
    unsigned evaluations; ///< Chord evaluations across all refinements including the initial check.
    double refinement_delta;                  ///< Absolute change on the final refinement.
    unsigned requested_order;                 ///< Original node count before even rounding.
    std::array<double, 3> reverse_cholesky_m; ///< U11, U12, U22 in the miss basis with C = U Uᵀ.
    CovarianceAudit audit{}; ///< Input and adjusted principal variances and applied floor.
};
/// @brief Integrate disk chords using the reverse Cholesky factor along the nominal miss.
/// @param plane Projected Gaussian in meters and square meters at closest approach.
/// @param radius Positive combined hard-body radius in meters.
/// @param options Node limits and covariance policy.
/// @return Converged mass and diagnostics or the input, arithmetic or refinement failure.
[[nodiscard]] std::expected<ElrodEstimate, Error> elrod(Plane plane, HardBodyRadius radius,
                                                        ElrodOptions options = {}) noexcept;
} // namespace conjkit::pc
