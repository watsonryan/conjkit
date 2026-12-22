/**
 * @file contracts.hpp
 * @brief Translate typed study contracts to the v1 YAML and JSON vocabulary.
 * @author Watson
 */
#pragma once
#include <conjkit/methods.hpp>
#include <stdexcept>

namespace conjkit::case_io::wire {
/// @brief Encode a native quantity for both requests and stored rows.
/// @param value Physical meaning of the estimate.
/// @return Stable schema token.
constexpr std::string_view quantity(methods::Quantity value) {
    constexpr std::array names{
        "expected_inward_entries", "plane_pc",     "upper_bound", "unavailable",
        "sample_fraction",         "native_result"};
    return names.at(static_cast<unsigned>(value));
}

/// @brief Map a request for all qualified visits to one row for each visit.
/// @param value Support of the computation.
/// @param request True for a YAML request, false for an individual saved result.
/// @return Stable domain name.
constexpr std::string_view domain(methods::Domain value, bool request = false) {
    switch (value) {
    case methods::Domain::plane:
        return "encounter_plane";
    case methods::Domain::visit:
        return request ? "qualified_local_minima" : "qualified_local_minimum";
    case methods::Domain::full_window:
        return "full_window";
    case methods::Domain::native:
        break;
    }
    throw std::invalid_argument("unsupported v1 study domain");
}
} // namespace conjkit::case_io::wire
