/**
 * @file covariance_json.hpp
 * @brief Shared numerical diagnostics for study records and command-line evaluations.
 * @author Watson
 */
#pragma once

#include "json.hpp"
#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/pc.hpp>

namespace conjkit::case_io {
/// @brief Stable wire name for the requested covariance treatment.
/// @param policy Selected numerical policy.
/// @return Policy name for JSON or YAML.
inline const char* policy_name(pc::CovariancePolicy policy) noexcept {
    return policy == pc::CovariancePolicy::cara ? "cara" : "strict";
}

/// @brief Preserve the clipping decision and variances for one local estimate.
/// @param audit Original and adjusted principal variances, when a method conditions the plane.
/// @return Projected covariance diagnostics in square meters or JSON null.
inline std::string covariance_json(const std::optional<pc::CovarianceAudit>& audit) {
    using namespace json;
    if (!audit) return "null";
    const auto variances = [](const auto& v) { return json::list({number(v[0]), number(v[1])}); };
    return obj({{"explicit_floor", flag(audit->explicit_floor)},
                {"policy", q(policy_name(audit->policy))},
                {"positive_definite", flag(audit->positive_definite)},
                {"remediated", flag(audit->remediated)},
                {"floor_m2", number(audit->floor_m2)},
                {"original_variances_m2", variances(audit->original_variances_m2)},
                {"adjusted_variances_m2", variances(audit->adjusted_variances_m2)}});
}

/// @brief Preserve the search, transport and quadrature decisions for an orbital evaluation.
/// @param report Aggregate of all attempted intervals, including incomplete coverage.
/// @return Conditioning counts, minimum variance and interpolation selections.
inline std::string orbital_json(const ephemeris_pc::Report& report) {
    using namespace json;
    if (!report.orbital) return "null";
    const auto& audit = report.remediation;
    return obj({{"policy", q(policy_name(report.orbital->conditioning))},
                {"position_evaluations", std::to_string(audit.evaluations)},
                {"clipped_eigenvalues", std::to_string(audit.clipped)},
                {"floor_m2", number(audit.floor_m2)},
                {"minimum_eigenvalue_m2",
                 audit.minimum_eigenvalue_m2 ? number(*audit.minimum_eigenvalue_m2) : "null"},
                {"nonpositive_directions", std::to_string(audit.nonpositive_directions)},
                {"negative_directions", std::to_string(audit.negative_directions)},
                {"search_lagrange", std::to_string(report.search.lagrange)},
                {"search_transported", std::to_string(report.search.transported)},
                {"search_exact", std::to_string(report.search.exact)}});
}
} // namespace conjkit::case_io
