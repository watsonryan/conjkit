/**
 * @file identity.cpp
 * @brief Resolve exact, scoped spacecraft identifiers for trajectories and messages.
 * @author Watson
 */
#include "inputs/identity.hpp"
#include "json.hpp"
#include <cctype>
#include <map>

namespace conjkit::case_io::pair {
namespace {
/// @brief Exclude placeholder metadata from both matching and contradiction checks.
/// @param value Provider field with whitespace already trimmed.
/// @return Whether the field carries an assertion.
bool known(std::string value) {
    if (value.empty()) return false;
    for (char& c : value)
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return value != "UNKNOWN" && value != "UNK" && value != "N/A" && value != "NONE" &&
           value != "NULL" && value != "TBD" && value != "UNASSIGNED";
}

/// @brief Recognize the full YYYY-NNNPPP spelling with one to three piece letters.
/// @param value Original OBJECT_ID or INTERNATIONAL_DESIGNATOR.
/// @return True for a syntactically comparable international designator.
bool designator(std::string_view value) {
    constexpr std::string_view digits = "0123456789";
    return value.size() >= 9 && value.size() <= 11 && value[4] == '-' &&
           value.substr(0, 4).find_first_not_of(digits) == value.npos &&
           value.substr(5, 3).find_first_not_of(digits) == value.npos &&
           value.substr(8).find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZ") == value.npos;
}
} // namespace

std::string_view decimal_id(std::string_view id) {
    if (id.empty() || id.find_first_not_of("0123456789") != id.npos) return id;
    const auto i = id.find_first_not_of('0');
    return i == id.npos ? id.substr(0, 1) : id.substr(i);
}

IdentityKeys ObjectIdentity::keys(bool tracss) const {
    IdentityKeys result;
    const auto& candidate = format == ProductFormat::oem ? id : international;
    if (designator(candidate))
        result.international = candidate;
    else if (format == ProductFormat::ocm && known(international))
        json::fail(Exit::usage,
                   "invalid OCM INTERNATIONAL_DESIGNATOR " + international + " for " + id);
    if (!known(id)) return result;
    if (known(catalog)) {
        result.scope = "catalog/" + catalog;
        const bool numeric = catalog == "SATCAT" || catalog == "NORAD" || catalog == "USSPACECOM";
        result.local = numeric ? decimal_id(id) : id;
    } else if (tracss && format == ProductFormat::ocm) {
        result.scope = "TraCSS";
        result.local = decimal_id(id);
    } else if (format != ProductFormat::cdm && catalog.empty() && known(originator)) {
        result.scope = (format == ProductFormat::oem ? "OEM/" : "OCM/") + originator;
        result.local = id;
    }
    return result;
}

IdentityDecision compare_identity(const ObjectIdentity& a, const ObjectIdentity& b) {
    const auto x = a.keys(), y = b.keys();
    const bool local = !x.local.empty() && x.scope == y.scope;
    const bool global = !x.international.empty() && !y.international.empty();
    if (local && global && (x.local == y.local) != (x.international == y.international))
        json::fail(Exit::usage, "conflicting spacecraft identifiers for " + a.id + " and " + b.id +
                                    " (" + x.international + " and " + y.international + ")");
    if (global)
        return {x.international == y.international ? IdentityMatch::same : IdentityMatch::different,
                "international_designator"};
    if (local)
        return {x.local == y.local ? IdentityMatch::same : IdentityMatch::different,
                a.catalog.empty() ? "provider_id" : "catalog_id"};
    return {};
}

std::vector<std::size_t> identity_groups(std::span<const IdentityKeys> keys) {
    using Key = std::pair<std::string, std::string>;
    // Resolve explicit links before grouping so a later source can supply the missing field.
    std::map<Key, std::string> global, local;
    for (const auto& k : keys) {
        if (k.international.empty() || k.local.empty()) continue;
        if (global.emplace(Key{k.scope, k.local}, k.international).first->second !=
                k.international ||
            local.emplace(Key{k.scope, k.international}, k.local).first->second != k.local)
            json::fail(Exit::usage, "conflicting spacecraft identifiers for " + k.scope + " " +
                                        k.local + " and " + k.international);
    }
    std::map<Key, std::size_t> first;
    std::vector<std::size_t> groups;
    groups.reserve(keys.size());
    for (const auto& k : keys) {
        Key key{k.scope, k.local};
        if (!k.international.empty())
            key = {"international", k.international};
        else if (auto it = global.find(key); it != global.end())
            key = {"international", it->second};
        const auto i = groups.size();
        groups.push_back(key.second.empty() ? i : first.emplace(key, i).first->second);
    }
    return groups;
}
} // namespace conjkit::case_io::pair
