/**
 * @file profiles.hpp
 * @brief Versioned selectors and canonical near-Earth reporting rules.
 * @author Watson
 */
#pragma once

#include <cstdint>
#include <string_view>

/// Satellite conjunction assessment and reporting.
namespace conjkit {

/// Published criteria supported by the reporting implementation.
enum class Revision : std::uint8_t {
    unspecified,   ///< Unknown revision, rejected by replay.
    near_earth_v17 ///< Near-Earth rows in handbook version 1.7, Tables 5 and 6.
};

/// Reporting service active for the primary object at the screening epoch.
enum class Service : std::uint8_t {
    unspecified, ///< No confirmed enrollment.
    basic,       ///< Basic service with a three-day routine reporting window.
    advanced     ///< Advanced service with a source-dependent routine window.
};

/// Source used by the provider to screen the event.
enum class Source : std::uint8_t {
    unspecified,    ///< Unknown screening source.
    hac,            ///< High Accuracy Catalog.
    owner_ephemeris ///< Owner or operator ephemeris.
};

/// Select one row of the provider criteria by revision, service and screening source.
struct ReportingProfile {
    Revision revision{}; ///< Version of the public criteria.
    Service service{};   ///< Service active for this screening.
    Source source{};     ///< Trajectory source used for eligibility.

    /**
     * @brief Select the near-Earth criteria in handbook version 1.7.
     * @param service Service active at screening.
     * @param source Trajectory source used by the provider.
     * @return A selector whose fields are checked by supported() during replay.
     */
    [[nodiscard]] static constexpr ReportingProfile near_earth_v17(Service service,
                                                                   Source source) noexcept {
        return {Revision::near_earth_v17, service, source};
    }

    /**
     * @brief Check that the selected combination has an implemented reporting rule.
     * @return True if all fields identify a supported profile.
     */
    [[nodiscard]] constexpr bool supported() const noexcept {
        return revision == Revision::near_earth_v17 &&
               (service == Service::basic || service == Service::advanced) &&
               (source == Source::hac || source == Source::owner_ephemeris);
    }

    /**
     * @brief Identify the complete rule table shared by all rows in a revision.
     * @return Hexadecimal SHA-256 of the canonical rules, or an empty view if unsupported.
     * @note Store service and source separately to identify the selected row.
     */
    [[nodiscard]] constexpr std::string_view digest() const noexcept;

    /**
     * @brief Compare two profile selectors.
     * @param left First selector.
     * @param right Second selector.
     * @return True when revision, service and source are all equal.
     */
    friend constexpr bool operator==(ReportingProfile left, ReportingProfile right) = default;
};

/// Public rule table for on-orbit near-Earth encounters in handbook version 1.7.
namespace near_earth_v17 {
/// Canonical ASCII serialization of the rules, including the final line feed.
inline constexpr std::string_view canonical =
    R"rules(18/19 SDS | Handbook v1.7 | Tables 5-6 | on-orbit near-Earth
eligible within source screen; 0 <= TCA - screening epoch; day=86400 SI seconds
Basic HAC+OO: <=3 days, <=1000 m, Pc>=1e-7
Advanced HAC: <=5 days, Pc>=1e-7
Advanced OO: <=7 days
Emergency all: <=3 days, <=1000 m, Pc>=1e-4
)rules";
/// Lowercase hexadecimal SHA-256 digest of canonical.
inline constexpr std::string_view sha256 =
    "225257ef09f2120d6086ff39a5132ac5c7f98f70c516e44aedf2599cd9624014";
} // namespace near_earth_v17

constexpr std::string_view ReportingProfile::digest() const noexcept {
    return supported() ? conjkit::near_earth_v17::sha256 : std::string_view{};
}

} // namespace conjkit
