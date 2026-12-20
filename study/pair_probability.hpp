/**
 * @file pair_probability.hpp
 * @brief Interpolate Cartesian covariance and integrate local Pc for pair and fleet screens.
 * @author Watson
 */
#pragma once
#include "pair_geometry.hpp"
#include <conjkit/pair_screen.hpp>
#include <conjkit/encounter.hpp>
#include <conjkit/methods.hpp>
#include <algorithm>
#include <span>

namespace conjkit::pair_screen::detail {
/// @brief Interpolate the inertial marginal only between valid joint covariance samples.
/// @param id Archive identifier for the covariance consistency check.
/// @param arc Source slab containing the corrected epoch.
/// @param offset_ns Signed offset in nanoseconds from the TCA bracket midpoint.
/// @param[in,out] body Object with inertial basis and axes already set.
/// @param[out] full Optional storage for all six dimensions in Cartesian SI units.
/// @return A diagnostic on failure or an empty string on success.
inline std::string_view covariance(std::uint64_t id, const trajectory::Arc& arc, double offset_ns,
                                   encounter::Object& body, Covariance6* full = nullptr) {
    if (arc.covariance_status != trajectory::Status::available)
        return status_reason(arc.covariance_status);
    const auto& cov = arc.covariance;
    if (offset_ns < delta_ns(body.epoch, cov.begin) || offset_ns > delta_ns(body.epoch, cov.end))
        return "outside_window";
    for (const auto& sample : cov.samples) {
        // An identity transition tests the full 6x6 matrix for positive semidefiniteness,
        // including position-only data with a zero velocity block.
        const trajectory::Boundary identity{body.epoch, trajectory::BoundaryKind::smooth,
                                            arc.frame};
        if (!trajectory::assess_transition(id, identity, sample, sample).compatible())
            return "invalid_covariance";
        for (unsigned j = 0; j < 3; ++j)
            std::copy_n(sample[j].begin(), 3, body.covariance_m2[j].begin());
        if (!encounter::inertial_covariance(body)) return "invalid_covariance";
    }
    const auto time = Wide{delta_ns(cov.begin, body.epoch)} + offset_ns;
    const double u = (time / static_cast<double>(elapsed(cov.begin, cov.end))).hi;
    if (!(u >= 0. && u <= 1.)) return "outside_window";
    const unsigned n = full ? 6 : 3;
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = 0; j < n; ++j) {
            const auto value = std::lerp(cov.samples[0][i][j], cov.samples[1][i][j], u);
            if (full) (*full)[i][j] = value;
            if (i < 3 && j < 3) body.covariance_m2[i][j] = value;
        }
    return {};
}

/// @brief Match each pair-screen selector to the corresponding circular estimator.
inline constexpr std::array keys{methods::Method::disk, methods::Method::elrod,
                                 methods::Method::foster_circle, methods::Method::principal_circle};
static_assert(keys.size() == unsigned(Method::principal_circle) + 1);

/// @brief Preserve each estimator's outcome independently of the other results.
/// @param row One record from the ordered comparison.
/// @param[out] pc_value Destination for a successful probability.
/// @param[out] details Optional comparison row for numerical diagnostics.
/// @return An empty string or the reason the calculation did not produce an estimate.
inline std::string_view extract(const methods::Record& row,
                                std::optional<CollisionProbability>& pc_value,
                                Estimate* details = nullptr) {
    if (!row.outcome) {
        const auto& error = row.outcome.error();
        if (const auto* e = std::get_if<pc::Error>(&error))
            return pc::error_name(*e).substr(std::string_view{"pc."}.size());
        if (const auto* e = std::get_if<pc::FosterError>(&error)) {
            static constexpr std::string_view names[]{"invalid_input", "undefined_axis",
                                                      "covariance", "numerical_range",
                                                      "no_convergence"};
            static_assert(std::size(names) == unsigned(pc::FosterError::no_convergence) + 1);
            return names[unsigned(*e)];
        }
        return "invalid_method";
    }
    const auto record = [&](const auto& value, bool fallback) {
        pc_value = CollisionProbability{value.probability};
        if (details) {
            details->evaluations = value.evaluations;
            details->refinement_delta = value.refinement_delta;
            details->adaptive_fallback = fallback;
        }
    };
    std::visit(
        [&](const auto& value) {
            if constexpr (requires {
                              value.probability;
                              value.evaluations;
                          })
                record(value, false);
            else if constexpr (requires {
                                   value.estimate.probability;
                                   value.fallback;
                               })
                record(value.estimate, value.fallback);
        },
        *row.outcome);
    return pc_value ? "" : "invalid_method";
}

/// @brief Evaluate the requested disk estimators on one validated encounter plane.
/// @param plane Projected relative state and covariance.
/// @param radius Combined radius of both objects in meters.
/// @param request One method or the ordered comparison list.
/// @param[in,out] visit Storage with one row per selected comparison method.
/// @return Empty on success or a single-estimator failure code.
inline std::string_view integrate(const pc::Plane& plane, double radius, const Request& request,
                                  Visit& visit) {
    const std::span<const Method> selected =
        request.method ? std::span{&*request.method, 1} : std::span{request.methods};
    if (selected.empty()) return {};
    std::array<methods::Request, keys.size()> plan{};
    std::array<methods::Record, keys.size()> rows{};
    for (std::size_t i = 0; i < selected.size(); ++i)
        plan[i].method = keys[unsigned(selected[i])];
    if (!methods::evaluate(plane, radius, std::span{plan}.first(selected.size()),
                           {selected.size(), 0}, rows))
        return "invalid_method";
    if (request.method) return extract(rows[0], visit.pc);
    for (std::size_t i = 0; i < selected.size(); ++i) {
        auto& estimate = visit.estimates[i];
        estimate.reason = extract(rows[i], estimate.pc, &estimate);
    }
    return {};
}

} // namespace conjkit::pair_screen::detail
