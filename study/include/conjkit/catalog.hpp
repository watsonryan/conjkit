/**
 * @file catalog.hpp
 * @brief Published description of each executable method and the pinned reference identities.
 * @author Watson
 */
#pragma once

#include <conjkit/methods.hpp>

#include <cstdint>
#include <expected>
#include <span>
#include <string_view>

/// @brief What the study service publishes about its methods. No field affects a calculation.
namespace conjkit::catalog {

/// @brief Pinned revision of the reference implementation whose methods are named here.
inline constexpr std::string_view cara_revision = "4d1d54e69f8c425084c6b9dba0ff76ed9201badd";

/// @brief Study family of a method or reference identity.
enum class Family : std::uint8_t {
    plane,          ///< Encounter-plane probability.
    correlation,    ///< Correlation or applicability.
    time_dependent, ///< Time-dependent encounter.
    composite,      ///< Conditional method sequence.
    sampling,       ///< Sampling or confidence limits.
    scaling,        ///< Scaling or maxima.
    credibility,    ///< Credibility assessment.
    ephemeris       ///< Ephemeris-based encounter.
};

/// @brief Data consumed by the native implementation. The inventory records these values.
enum class Input : std::uint8_t {
    plane_and_radius = 1, ///< Projected Gaussian and combined radius in SI units.
    density_disk,         ///< Paired states and density sensitivities.
    marginal_pair,        ///< Two projected position blocks.
    gaussian,             ///< Cartesian state with joint covariance.
    arc,                  ///< Epoch distribution with acceleration.
    flow,                 ///< Time-dependent Gaussian provider or arc.
    tracks,               ///< Piecewise state and covariance histories.
    providers,            ///< Conditional plan and stage providers.
    diagnostics,          ///< Time limits and a correction factor.
    plane_study,          ///< Plane with specialized numerical controls.
    samples,              ///< Time sequence of Cartesian distributions.
    orbits,               ///< Joint orbital trial plan.
    encounter,            ///< Full common-epoch Cartesian orbit distributions.
    product,              ///< External trial bytes and independent metadata.
};

/// @brief Memory used in addition to caller-provided output records.
enum class Workspace : std::uint8_t {
    fixed_local, ///< Bounded local workspace per sequential call.
    dynamic,     ///< Variable ground storage including any method callbacks.
};

/// @brief Applicable comparison type, with tolerances defined by individual studies.
enum class Comparator : std::uint8_t {
    numerical,         ///< Compare like-region estimates using study tolerances.
    counts_and_limits, ///< Compare fixed-stream counts exactly and limits numerically.
    inequality,        ///< Check a model upper inequality.
    decisions,         ///< Compare attempts, adoption and review flags before numerical results.
};

/// @brief Name a study family in the published inventory.
/// @param value Registered category.
/// @return Stable identifier with static storage, or "unknown".
[[nodiscard]] std::string_view name(Family value) noexcept;
/// @brief Name the data a method consumes in the published inventory.
/// @param value Registered category.
/// @return Stable identifier with static storage, or "unknown".
[[nodiscard]] std::string_view name(Input value) noexcept;
/// @brief Name the extra storage a method uses in the published inventory.
/// @param value Registered category.
/// @return Stable identifier with static storage, or "unknown".
[[nodiscard]] std::string_view name(Workspace value) noexcept;
/// @brief Name the comparison that applies to an output in the published inventory.
/// @param value Registered category.
/// @return Stable identifier with static storage, or "unknown".
[[nodiscard]] std::string_view name(Comparator value) noexcept;
/// @brief Name the settings a method accepts in the published inventory.
/// @param value Registered category.
/// @return Stable identifier with static storage, or "unknown".
[[nodiscard]] std::string_view name(methods::OptionKind value) noexcept;
/// @brief Name the quantity a method returns in the published inventory.
/// @param value Registered category.
/// @return Stable identifier with static storage, or "unknown".
[[nodiscard]] std::string_view name(methods::Output value) noexcept;
/// @brief Name the native call surface of a method in the published inventory.
/// @param value Registered category.
/// @return Stable identifier with static storage, or "unknown".
[[nodiscard]] std::string_view name(methods::Adapter value) noexcept;

/// @brief What the inventory states about one executable method.
struct Description {
    methods::Method method;        ///< Identity in methods::registry().
    Family family;                 ///< Study category.
    Input input;                   ///< Required data for local execution.
    Workspace workspace;           ///< Extra work storage.
    Comparator comparator;         ///< Comparison applicable to the output.
    std::string_view request_type; ///< Exact native request or adapter input type.
    std::string_view settings;     ///< Method-specific controls and required options.
    std::string_view domain;       ///< Time support of the returned quantity.
    std::string_view assumptions;  ///< Covariance and dependence requirements.
    std::string_view budget;       ///< Relevant workload controls.
};

/// @brief Name of an external method that this build records and cannot execute.
struct Reference {
    std::string_view name;     ///< Exact case-sensitive name.
    std::string_view revision; ///< Full revision of the reference implementation.
    Family family;             ///< Study category.
};

/// @brief Describe every executable method.
/// @return One description per entry of methods::registry(), in the same order.
[[nodiscard]] std::span<const Description> descriptions() noexcept;

/// @brief Obtain the published description of an executable method.
/// @param method Method identity to inspect.
/// @return Pointer with static lifetime, or null for an unknown identity.
[[nodiscard]] const Description* description(methods::Method method) noexcept;

/// @brief List the pinned reference identities.
/// @return Immutable names with static lifetime in published order.
[[nodiscard]] std::span<const Reference> references() noexcept;

/// @brief Resolve an exact, case-sensitive reference name and revision.
/// @param name Full reference method name.
/// @param revision Full revision of the reference implementation.
/// @return Reference with static lifetime, or a typed lookup error.
[[nodiscard]] std::expected<const Reference*, methods::LookupError>
find_reference(std::string_view name, std::string_view revision) noexcept;

} // namespace conjkit::catalog
