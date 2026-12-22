/**
 * @file adapters.hpp
 * @brief Dispatch specialized native study requests without erasing their numerical contracts.
 * @author Watson
 */
#pragma once
#include <conjkit/credibility.hpp>
#include <conjkit/diagnostics.hpp>
#include <conjkit/methods.hpp>
#include <conjkit/multistep.hpp>

#include <string_view>

/// @brief Synchronous typed adapters exposed by the host study library.
namespace conjkit::adapters {

/// @brief Hall assessment, reduction or time history at a common epoch.
struct Hall {
    hall::Encounter encounter; ///< Means, joint covariance, HBR and gravity.
    hall::Options options{};   ///< Native controls. Assessment uses only conditioning.
};
/// @brief An automatic selection with independent stage diagnostics.
struct Selection {
    multistep::Study study;       ///< Fixed state distribution and epoch.
    multistep::Options options{}; ///< Selection, propagation and trial controls.
};
/// @brief Disk probability and geometric diagnostics for two inertial states.
struct Circle {
    encounter::Object primary;        ///< First state and covariance.
    encounter::Object secondary;      ///< Second state and covariance.
    encounter::Dependence dependence; ///< Explicit independence or cross block.
    encounter::Limits limits;         ///< TCA and speed restrictions.
    double radius_m;                  ///< Combined radius.
    pc::PrincipalOptions options{};   ///< Native disk settings.
};
/// @brief Instantaneous inward flux.
struct Instantaneous {
    rates::Gaussian state;    ///< Joint position and velocity distribution.
    double radius_m;          ///< Sphere radius.
    rates::Surface surface{}; ///< Angular convergence settings.
};
/// @brief Eliminate time on a quadratic local density model.
struct Reduction {
    rates::Arc arc;                   ///< Ballistic Gaussian arc with deterministic acceleration.
    double radius_m;                  ///< Combined radius.
    rates::Surface surface{};         ///< Angular convergence settings.
    rates::Probability probability{}; ///< Explicit count interpretation.
};
/// @brief Integrate a named Gaussian flow over a finite window.
struct Integration {
    std::string_view provider; ///< Compiled provider from the method inventory.
    rates::Arc arc;            ///< Fixed provider inputs.
    rates::Window window;      ///< Actual limits in seconds.
    double radius_m;           ///< Sphere radius.
    rates::Options options;    ///< Positive step and work limits.
};
/// @brief Conditional sequence with a compiled disk provider.
struct Sequence {
    std::string_view provider; ///< Compiled provider from the method inventory.
    pc::Plane plane;           ///< Projected position law.
    double radius_m;           ///< Disk radius.
    sequence::Plan plan;       ///< Applicability, controls and supplied priors.
};
/// @brief Plane applicability indicators.
struct Applicability {
    rates::Window window; ///< Relative encounter interval in seconds.
    double period_s;      ///< Shorter orbital period.
    double log_factor;    ///< Logarithmic correction.
    bool covariance;      ///< Shared input warning.
};
/// @brief One indexed shard from a fixed ensemble.
struct Trials {
    orbital_sampling::Study study; ///< Immutable seed, window and trial population.
    std::uint64_t first;           ///< First global trial.
    std::uint64_t count;           ///< Positive number of consecutive trials.
};
/// @brief Imported trial bytes and a separately pinned request.
struct External {
    std::string_view bytes; ///< Borrowed immutable input through evaluate().
    bfmc::Request request;  ///< Product, scope, design and limits.
};
/// @brief Density response on two position marginals.
struct Correlation {
    encounter::Object primary;   ///< Protected object.
    encounter::Object secondary; ///< Other object.
    encounter::Limits limits;    ///< Rectilinear applicability.
    double radius_m;             ///< Combined radius.
    uncertainty::Driver first;   ///< Protected object's response.
    uncertainty::Driver second;  ///< Other object's response.
    double rho;                  ///< Driver correlation.
};
/// @brief Density response on two full Cartesian state distributions.
struct Density {
    uncertainty::State primary;      ///< First full state.
    uncertainty::State secondary;    ///< Second full state.
    encounter::Limits limits;        ///< TCA and speed restrictions.
    double radius_m;                 ///< Disk radius.
    uncertainty::StateDriver first;  ///< First response.
    uncertainty::StateDriver second; ///< Second response.
    double rho;                      ///< Driver correlation.
};
/// @brief Independent projected covariance blocks for replacement or scaling.
struct Marginals {
    uncertainty::Pair pair; ///< Mean and separate projected covariance blocks.
    double radius_m;        ///< Disk radius.
};
/// @brief Bounded scale experiment.
struct Maximum {
    Marginals input;             ///< Fixed projected covariance model.
    uncertainty::Search options; ///< Scale bounds and work limit.
};
/// @brief Common or separate dilution profiles.
struct Dilution {
    Marginals input;                        ///< Fixed projected covariance model.
    uncertainty::DilutionOptions options{}; ///< Search and profile controls.
};
/// @brief Closest point on the disk for a projected Gaussian.
struct DiskScore {
    pc::Plane plane;          ///< Projected Gaussian.
    double radius_m;          ///< Disk radius.
    unsigned iterations{128}; ///< Maximum bisections.
};
/// @brief Spatial credibility at a single time.
struct SphereScore {
    rates::Gaussian state;          ///< Joint Cartesian law.
    double radius_m;                ///< Sphere radius.
    credibility::Options options{}; ///< Convergence and work controls.
};
/// @brief Spatial credibility over an ordered grid.
struct Scores {
    std::span<const credibility::Sample> samples; ///< Borrowed through evaluate().
    double radius_m;                              ///< Sphere radius.
    credibility::Options options{};               ///< Search and sample controls.
};
/// @brief Continuous credibility search on a named distribution provider.
struct Peak {
    std::string_view provider;          ///< Compiled provider from the method inventory.
    rates::Arc arc;                     ///< Ballistic distribution at the time origin.
    std::span<const double> offsets_s;  ///< Initial time grid borrowed through evaluate().
    double radius_m;                    ///< Sphere radius.
    credibility::PeakOptions options{}; ///< Temporal and angular settings.
};
/// @brief Disjoint specialized inputs, including direct plans when no binding is needed.
using Input = std::variant<std::monostate, hall::Encounter, Hall, Selection, Circle, Instantaneous,
                           Reduction, Integration, Sequence, Applicability, Trials, sdmc::Study,
                           simulation::Study, External, Correlation, Density, Marginals, Maximum,
                           Dilution, DiskScore, SphereScore, Scores, Peak>;
/// @brief Exact registry key and one specialized method invocation.
struct Request {
    std::string_view name;      ///< Case-sensitive method name.
    std::string_view revision;  ///< Exact registry revision.
    Input input;                ///< Method-specific source, options and model.
    std::uint64_t max_trials{}; ///< Explicit total trial budget, zero disables trial work.
};
/// @brief Rejection before running the method. Numerical failures retain the kernel's type.
enum class Error {
    unknown_method,   ///< Unregistered name.
    wrong_revision,   ///< Known method at an unavailable revision.
    reference_only,   ///< Comparison target without a native implementation.
    wrong_input,      ///< Incompatible source or method family.
    unknown_provider, ///< A compiled provider could not be resolved.
    trial_budget      ///< A trial request exceeds the explicit budget.
};

/// @brief Name an adapters failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::unknown_method:
        return "unknown_method";
    case Error::wrong_revision:
        return "wrong_revision";
    case Error::reference_only:
        return "reference_only";
    case Error::wrong_input:
        return "wrong_input";
    case Error::unknown_provider:
        return "unknown_provider";
    case Error::trial_budget:
        return "trial_budget";
    }
    return "unknown";
}
/// @brief Successful dispatch preserves the complete native result or numerical error.
using Outcome = std::variant<
    std::expected<hall::Assessment, hall::Error>, std::expected<hall::Result, hall::Error>,
    std::expected<multistep::Result, multistep::Error>,
    std::expected<diagnostics::Circle, diagnostics::Failure>,
    std::expected<rates::Rate, rates::Error>, std::expected<rates::Approximation, rates::Error>,
    std::expected<rates::History, rates::Error>, std::expected<sequence::Trace, sequence::Error>,
    std::optional<sequence::Indicators>,
    std::expected<orbital_sampling::Shard, orbital_sampling::Failure>,
    std::expected<sdmc::Estimate, sdmc::Failure>, std::expected<bfmc::Product, bfmc::Failure>,
    std::expected<uncertainty::Correction, uncertainty::Failure>,
    std::expected<uncertainty::Replacement, uncertainty::Failure>,
    std::expected<uncertainty::Maximum, uncertainty::Failure>,
    std::expected<uncertainty::DensityStudy, uncertainty::Failure>,
    std::expected<uncertainty::Dilution, uncertainty::Failure>,
    std::expected<credibility::Planar, credibility::Error>,
    std::expected<credibility::Spatial, credibility::Error>,
    std::expected<credibility::Series, credibility::Error>,
    std::expected<credibility::Peak, credibility::Error>>;
/// @brief Resolve and execute one method. Inspect its native result separately from dispatch.
/// @param request Complete specialized request. All borrowed bytes and grids must remain live.
/// @return Native result or an explicit preflight rejection.
[[nodiscard]] std::expected<Outcome, Error> evaluate(const Request& request);
} // namespace conjkit::adapters
