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
/// @brief Permit exact zero pivots only on paths with a method that handles them.
/// @param request Selected plane estimators and policy.
/// @return True when a named CARA method will condition the projected covariance.
inline bool accepts_semidefinite(const Request& request) noexcept {
    return request.covariance_policy == pc::CovariancePolicy::cara &&
           ((request.method && *request.method != Method::disk) ||
            std::ranges::any_of(request.methods, [](Method m) { return m != Method::disk; }));
}

/// @brief Interpolate the inertial position covariance after validating both source matrices.
/// @param id Archive identifier for the covariance consistency check.
/// @param arc Source slab containing the corrected epoch.
/// @param offset_ns Signed offset in nanoseconds from the TCA bracket midpoint.
/// @param[in,out] body Object with inertial basis and axes already set.
/// @param[out] output Optional Cartesian covariance with the dimensions supported at this time.
/// @param semidefinite Allow exact zero pivots before the named method's projection.
/// @return A diagnostic on failure or an empty string on success.
inline std::string_view covariance(std::uint64_t id, const trajectory::Arc& arc, double offset_ns,
                                   encounter::Object& body, CartesianCovariance* output = nullptr,
                                   bool semidefinite = false) {
    if (arc.covariance_status != trajectory::Status::available)
        return status_reason(arc.covariance_status);
    const auto& cov = arc.covariance;
    const auto begin = delta_ns(body.epoch, cov.begin), end = delta_ns(body.epoch, cov.end);
    if (offset_ns < begin || offset_ns > end) return "outside_window";
    const auto& [a, b] = cov.samples;
    const std::array full{std::get_if<Covariance6>(&a), std::get_if<Covariance6>(&b)};
    const std::array positions{position_block(a), position_block(b)};
    const trajectory::Boundary identity{body.epoch, trajectory::BoundaryKind::smooth, arc.frame};
    for (unsigned i = 0; i < 2; ++i) {
        // A positive position block alone cannot establish validity of a supplied 6×6 matrix.
        if (full[i] &&
            !trajectory::assess_transition(id, identity, *full[i], *full[i]).compatible())
            return "invalid_covariance";
        body.covariance_m2 = positions[i];
        if (!encounter::inertial_covariance(body, semidefinite)) return "invalid_covariance";
    }
    const auto time = Wide{delta_ns(cov.begin, body.epoch)} + offset_ns;
    const double u = (time / static_cast<double>(elapsed(cov.begin, cov.end))).hi;
    if (!(u >= 0. && u <= 1.)) return "outside_window";
    const auto interpolate = [u](auto left, const auto& right) {
        for (unsigned i = 0; i < left.size(); ++i)
            for (unsigned j = 0; j < left.size(); ++j)
                left[i][j] = std::lerp(left[i][j], right[i][j], u);
        return left;
    };
    body.covariance_m2 = interpolate(positions[0], positions[1]);
    if (output) {
        // Test the physical epoch. A rounded interpolation weight can equal an endpoint.
        if (offset_ns == begin || offset_ns == end)
            *output = offset_ns == begin ? a : b;
        else if (full[0] && full[1])
            *output = interpolate(*full[0], *full[1]);
        else
            *output = body.covariance_m2;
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
/// @param[out] audit Covariance used by the selected integration method.
/// @param[out] details Optional comparison row for numerical diagnostics.
/// @return An empty string or the reason the calculation did not produce an estimate.
inline std::string_view extract(const methods::Record& row,
                                std::optional<CollisionProbability>& pc_value,
                                std::optional<pc::CovarianceAudit>& audit,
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
    if (const auto* projected = row.covariance_audit()) audit = *projected;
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
    for (std::size_t i = 0; i < selected.size(); ++i) {
        plan[i].method = keys[unsigned(selected[i])];
        const auto policy = request.covariance_policy;
        switch (selected[i]) {
        case Method::elrod:
            plan[i].options = pc::ElrodOptions{.covariance_policy = policy};
            break;
        case Method::foster:
            plan[i].options = methods::FosterSettings{.covariance_policy = policy};
            break;
        case Method::principal_circle:
            plan[i].options = pc::PrincipalOptions{.covariance_policy = policy};
            break;
        case Method::disk:
            break;
        }
    }
    if (!methods::evaluate(plane, radius, std::span{plan}.first(selected.size()),
                           {selected.size(), 0}, rows))
        return "invalid_method";
    if (request.method) return extract(rows[0], visit.pc, visit.covariance);
    for (std::size_t i = 0; i < selected.size(); ++i) {
        auto& estimate = visit.estimates[i];
        estimate.reason = extract(rows[i], estimate.pc, estimate.covariance, &estimate);
    }
    return {};
}

} // namespace conjkit::pair_screen::detail
