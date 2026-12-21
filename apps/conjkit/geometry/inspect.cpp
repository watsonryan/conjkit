/**
 * @file inspect.cpp
 * @brief Report source identifiers, sampling, interpolation and covariance support.
 * @author Watson
 */
#include "geometry/inspection.hpp"
#include "inputs/trajectory.hpp"
#include "inputs/types.hpp"
#include "json.hpp"
#include "pair_geometry.hpp"
#include <conjkit/trajectory.hpp>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <ostream>
#include <set>
#include <string>
#include <string_view>
#include <type_traits>
#include <variant>

namespace conjkit::case_io::pair {
namespace {
namespace tr = trajectory;
namespace ps = pair_screen;
using json::integer;
using json::number;
using json::q;

/// @brief Counts and spacings before clipping or splitting at covariance epochs.
struct Sampling {
    std::size_t segments{};    ///< Original provider segments.
    std::size_t samples{};     ///< Original Cartesian samples.
    std::size_t covariances{}; ///< Embedded or attached covariance records.
    std::uint64_t shortest{std::numeric_limits<std::uint64_t>::max()}; ///< Minimum in ns.
    std::uint64_t longest{}; ///< Maximum in ns, excluding breaks between OEM segments.
};

/// @brief Compute statistics on original samples within each provider segment.
/// @param product Entire source, including any interpolation padding.
/// @return State and covariance counts and extrema of original state spacing.
Sampling sampling(const Product& product) {
    Sampling result;
    std::visit(
        [&](const auto& source) {
            result.segments = source.segments.size();
            for (const auto& segment : source.segments) {
                result.samples += segment.samples.size();
                result.covariances += segment.covariances.size();
                std::optional<Instant> previous;
                for (const auto& sample : segment.samples) {
                    Instant t;
                    if constexpr (std::is_same_v<decltype(sample.epoch), Instant>)
                        t = sample.epoch;
                    else
                        t = absolute_utc(sample.epoch);
                    if (previous) {
                        const auto ns = ps::detail::elapsed(*previous, t);
                        result.shortest = std::min(result.shortest, ns);
                        result.longest = std::max(result.longest, ns);
                    }
                    previous = t;
                }
            }
        },
        product.data);
    return result;
}

} // namespace

void inspection(const Product& product, const trajectory::Track& track, json::Object& row,
                std::ostream& text) {
    const auto counts = sampling(product);
    const auto& identity = product.identity;
    const auto format = identity.format == ProductFormat::ocm   ? "OCM"
                        : identity.format == ProductFormat::oem ? "OEM"
                                                                : "CSV";
    const auto covariance =
        std::ranges::count(track.arcs, tr::Status::available, &tr::Arc::covariance_status);
    std::set<std::string_view> profiles;
    for (const auto& arc : track.arcs) {
        if (arc.profile == tr::Profile::linear) profiles.insert("linear");
        if (arc.profile == tr::Profile::cubic) profiles.insert("cubic_hermite");
        if (arc.profile == tr::Profile::unsupported) profiles.insert("unsupported");
    }
    json::List methods;
    text << product.id << "   " << format << "   Segments " << counts.segments << "   States "
         << counts.samples << "\nInterpolation";
    if (profiles.empty()) text << " unavailable";
    for (auto profile : profiles) {
        text << ' ' << profile;
        methods.push_back(q(profile));
    }
    const auto shortest = static_cast<double>(counts.shortest) / 1.e9;
    const auto longest = static_cast<double>(counts.longest) / 1.e9;
    if (counts.longest) text << "   original step " << shortest << " to " << longest << " s";
    text << "\nCovariance samples " << counts.covariances << "   3x3 " << track.position_covariances
         << "   6x6 " << track.state_covariances << "   supported intervals " << covariance << '/'
         << track.arcs.size() << '\n';
    row["id"] = q(product.id);
    row["format"] = q(format);
    const auto keys = identity.keys();
    const auto basis = !keys.international.empty() ? "international_designator"
                       : keys.local.empty()        ? "unavailable"
                       : identity.catalog.empty()  ? "provider_id"
                                                   : "catalog_id";
    row["identity_basis"] = q(basis);
    text << "Identity evidence " << basis << '\n';
    const auto show = [&](const char* key, const char* label, const std::string& value) {
        row[key] = value.empty() ? "null" : q(value);
        if (!value.empty()) text << label << ' ' << value << '\n';
    };
    show("originator", "Originator", identity.originator);
    show("catalog", "Catalog", identity.catalog);
    show("object_name", "Object name", identity.name);
    show("international_designator", "International designator",
         identity.format == ProductFormat::oem ? keys.international : identity.international);
    if (identity.format == ProductFormat::ocm) {
        row["od_epoch_ns"] = product.od_epoch ? integer(product.od_epoch->tai_ns) : "null";
        if (product.od_epoch) {
            const auto label = utc_label(*product.od_epoch).value();
            row["od_epoch_utc"] = q(label);
            text << "OD epoch " << label << '\n';
        }
    }
    row["segments"] = std::to_string(counts.segments);
    row["samples"] = std::to_string(counts.samples);
    row["covariances"] = std::to_string(counts.covariances);
    row["covariance_dimensions"] = covariance_dimensions(track);
    row["position_covariances"] = std::to_string(track.position_covariances);
    row["state_covariances"] = std::to_string(track.state_covariances);
    row["covariance_intervals"] = std::to_string(covariance);
    row["min_step_s"] = counts.longest ? number(shortest) : "null";
    row["max_step_s"] = counts.longest ? number(longest) : "null";
    row["interpolation"] = json::list(methods);
    row["usable_begin_ns"] = integer(product.first.tai_ns);
    row["usable_end_ns"] = integer(product.last.tai_ns);
}
} // namespace conjkit::case_io::pair
