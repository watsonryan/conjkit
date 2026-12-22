/**
 * @file specification.hpp
 * @brief Method selection and source-specific study inputs.
 * @author Watson
 */
#pragma once

#include <conjkit/adapters.hpp>
#include <conjkit/catalog.hpp>
#include <conjkit/methods.hpp>
#include <conjkit/multistep.hpp>
#include <conjkit/rates.hpp>
#include <conjkit/study/campaign.hpp>

#include <optional>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

namespace conjkit::study {
/// @brief Ordered request with explicit applicability and workload.
struct Method {
    methods::Request request{};   ///< Registry identity and typed plane options.
    bool required{true};          ///< Failure makes coverage incomplete.
    rates::Options integration{}; ///< Time and surface budgets for an entry count.
    std::optional<pc::CovariancePolicy>
        orbital{}; ///< Explicit orbital covariance transport and policy.
    /// Comparison identity with static storage and no native method. When set, the
    /// request is recorded as reference_only and request.method stays unknown.
    const catalog::Reference* reference{};

    /// @return Registered name of the method or of the reference identity, else empty.
    [[nodiscard]] std::string_view name() const noexcept;
    /// @return Registered revision of the method or of the reference identity, else empty.
    [[nodiscard]] std::string_view revision() const noexcept;
    /// @brief Determine the row scope and quantity of this request before dispatch.
    /// @param source Owned study input.
    /// @return Contract of the registered method, one unavailable attempt for a reference
    /// identity, or no value for a request without a registered identity.
    [[nodiscard]] std::optional<methods::Contract> contract(methods::Source source) const noexcept;
};
/// @brief Fixed encounter plane specified by position statistics and radius alone.
struct Plane {
    pc::Plane moments{}; ///< Projected position statistics.
    double radius_m{};   ///< Physical radius.
};
/// @brief An inertial distribution with explicit epoch, axes and common numerical controls.
/// @details Use options.orbit for Hall comparisons. Automatic adoption uses the full selector.
/// Borrowed external samples must be supplied separately as ImportedEvidence.
struct LocalEncounter {
    multistep::Study study{};     ///< Common distribution and time.
    multistep::Options options{}; ///< Analytical controls and optional generated trials.
};
/// @brief Generate trial trajectories independently of any supplied campaign.
struct GeneratedEnsemble {
    std::variant<adapters::Trials, sdmc::Study, simulation::Study>
        plan{}; ///< Exact indexed trial plan.
};
/// @brief Owned archived simulation evidence and independently pinned trial design.
struct ImportedEvidence {
    std::string bytes{};     ///< Complete BFMC source retained through repeated execution.
    bfmc::Request request{}; ///< Independent scope, cutoffs, digest and work limits.
};
/// @brief A request may compare all methods or delegate adoption to the registered selector.
enum class Operation {
    compare,  ///< Preserve each result with no adoption or implicit combination.
    automatic ///< Exactly one multistep request, including the complete stage trace.
};
/// @brief Input kind selects the valid preparation and dispatch rules.
struct StudySpec {
    std::variant<Plane, Campaign, LocalEncounter, GeneratedEnsemble, ImportedEvidence>
        source{};                            ///< Owned input products.
    std::vector<Method> methods{};           ///< Order is significant, repeats allowed.
    methods::Budget budget{128, 0};          ///< Total requests and trial budget.
    Operation operation{Operation::compare}; ///< Explicit comparison or automatic selection.
};
} // namespace conjkit::study
