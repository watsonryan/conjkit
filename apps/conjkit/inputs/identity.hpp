/**
 * @file identity.hpp
 * @brief Compare spacecraft identifiers within their declared catalogs and provider conventions.
 * @author Watson
 */
#pragma once
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace conjkit::case_io::pair {
/// @brief Source of the original identifiers, independent of any display label.
enum class ProductFormat {
    csv, ///< No provider metadata.
    oem, ///< OBJECT_ID, potentially an international designator.
    ocm, ///< Catalog and international designators are separate fields.
    cdm  ///< CDM identifiers may include nonstandard international designators.
};

/// @brief Comparable identifiers for one source. Empty values carry no identity evidence.
struct IdentityKeys {
    std::string scope;         ///< Catalog or format-specific originator.
    std::string local;         ///< Identifier within that scope.
    std::string international; ///< International designator across catalogs.
};

/// @brief Original ephemeris fields. Absent fields are empty and names are descriptive only.
struct ObjectIdentity {
    ProductFormat format{ProductFormat::csv}; ///< Input convention.
    std::string id;                           ///< OBJECT_ID or OBJECT_DESIGNATOR as supplied.
    std::string originator;                   ///< Issuing provider.
    std::string catalog;                      ///< CATALOG_NAME from an OCM.
    std::string international;                ///< INTERNATIONAL_DESIGNATOR from an OCM.
    std::string name;                         ///< OBJECT_NAME, when supplied.

    /// @brief Extract comparable values without changing the source fields.
    /// @param tracss Apply the TraCSS convention to OCMs without a catalog name.
    /// @return Scoped identifier and international designator, when usable.
    IdentityKeys keys(bool tracss = false) const;
};

/// @brief Relationship established by comparable identifiers.
enum class IdentityMatch {
    same,         ///< At least one identifier agrees and none conflict.
    different,    ///< Comparable identifiers disagree.
    indeterminate ///< No comparable identifiers.
};

/// @brief Result and stable reporting label for the comparison.
struct IdentityDecision {
    IdentityMatch match{IdentityMatch::indeterminate}; ///< Strength of the evidence.
    std::string_view basis{"unavailable"};             ///< Field or caller assumption used.
};

/// @brief Compare both identifiers, rejecting mutually inconsistent evidence.
/// @param a First source.
/// @param b Second source.
/// @return Identity decision independent of filenames and display labels.
IdentityDecision compare_identity(const ObjectIdentity& a, const ObjectIdentity& b);

/// @brief Group candidate trajectories by all available identifiers in input order.
/// @param keys Comparable evidence for each accepted source.
/// @return Index of the first member of each source's group. Contradictions are input errors.
std::vector<std::size_t> identity_groups(std::span<const IdentityKeys> keys);

/// @brief Remove padding from decimal numbers only, without conversion to a machine integer.
/// @param id Original number in a numeric catalog.
/// @return Borrowed decimal spelling with at least one digit, or the original nondecimal text.
std::string_view decimal_id(std::string_view id);
} // namespace conjkit::case_io::pair
