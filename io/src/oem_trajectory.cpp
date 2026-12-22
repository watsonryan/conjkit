/**
 * @file oem_trajectory.cpp
 * @brief Resolve UTC, verify OEM bytes and present decoded stencils to the trajectory domain.
 * @author Watson
 */
#include <conjkit/io/trajectory.hpp>
#include <conjkit/errors.hpp>
#include "ephemeris_profile.hpp"
#include "trajectory_index.hpp"

namespace conjkit::trajectory {
namespace {
using detail::Identity;
/// @brief Prevent a mutable decoded product from replacing the contents of an archived OEM.
/// @param product Product submitted for normalization.
/// @return True for in-memory data or an exact decoding of the claimed source.
bool verified_source(const io::Oem& product) {
    if (product.raw.empty()) return true;
    const auto first = product.raw.find_first_not_of(" \r\n\t");
    if (first == std::string::npos) return false;
    const bool xml = product.raw[first] == '<';
    const auto extended =
        xml ? io::parse_provider_oem_xml(product.raw) : io::parse_provider_oem_kvn(product.raw);
    if (extended && *extended == product) return true;
    const auto basic = xml ? io::parse_oem_xml(product.raw) : io::parse_oem_kvn(product.raw);
    return basic && *basic == product;
}

/// @brief Supply a pinned UTC conversion and provider-specific metadata.
struct OemReader {
    io::OffsetTable table; ///< Caller-supplied coverage and leap transitions.

    /// @brief Bind every offset and the exclusive end of coverage.
    /// @param req Requested model and common axes.
    /// @return Model prefix with all UTC offsets in order.
    Identity policy(const Request& req) const {
        auto hash = detail::prefix(req, "conjkit.trajectory.v2:TAI-ns,SI,XYZ,VXYZ");
        hash.integer(table.changes.size());
        for (const auto& row : table.changes) {
            hash.integer(std::chrono::sys_days(row.effective).time_since_epoch().count());
            hash.integer(row.tai_minus_utc.count());
        }
        hash.integer(std::chrono::sys_days(table.end).time_since_epoch().count());
        return hash;
    }

    /// @return Resolved TAI epoch or no value for invalid labels or missing coverage.
    /// @param t Original source epoch.
    std::optional<Instant> instant(io::Utc t) const noexcept {
        const auto result = io::resolve(t, table);
        if (!result) return {};
        return *result;
    }
    /// @return Decoded SI position and velocity in the same axes.
    /// @param sample State at an original knot.
    static CartesianState state(const io::Sample& sample) noexcept {
        return {sample.state.position_m, sample.state.velocity_m_s};
    }
    /// @return Interpolation family after checking the mandatory segment endpoints.
    /// @param s Nonempty source segment.
    static Profile profile(const io::Segment& s) noexcept {
        if (s.samples.front().epoch != s.start || s.samples.back().epoch != s.stop)
            return Profile::invalid;
        return ephemeris::detail::profile(s);
    }
    /// @brief Retain the original method declaration and any unsupported degree.
    /// @param s Original segment.
    /// @param[out] arc Destination for the profile declaration.
    static void declaration(const io::Segment& s, Arc& arc) noexcept {
        arc.declared = s.interpolation.has_value();
        arc.degree = s.degree.value_or(0);
    }
    /// @brief Include the provider interpolation label and degree in the source digest.
    /// @param[in,out] hash Identity under construction.
    /// @param s Original segment.
    static void describe_segment(Identity& hash, const io::Segment& s) {
        hash.text(s.interpolation.value_or(""));
        hash.integer(s.degree.value_or(0));
    }
    /// @brief Preserve any declared acceleration without using it to interpolate.
    /// @param[in,out] hash Source digest.
    /// @param sample Original knot and optional acceleration.
    static void describe_extra(Identity& hash, const io::Sample& sample) {
        const auto& acceleration = sample.acceleration_m_s2;
        hash.integer(acceleration.has_value());
        if (acceleration)
            for (double x : *acceleration)
                hash.real(x);
    }
    /// @brief Bind the original provider bytes and decoding version.
    /// @param[in,out] hash Source identity under construction.
    /// @param product Original OEM.
    static void describe_product(Identity& hash, const io::Oem& product) {
        hash.text(product.object_name);
        hash.text(product.raw);
        hash.text(io::decoder_revision);
        const auto& header = product.header;
        const auto& created = header.creation_date;
        hash.integer(static_cast<int>(created.date.year()));
        hash.integer(static_cast<unsigned>(created.date.month()));
        hash.integer(static_cast<unsigned>(created.date.day()));
        hash.integer(created.since_midnight.count());
        hash.text(header.originator);
        for (const auto* field : {&header.message_id, &header.message_for}) {
            hash.integer(field->has_value());
            if (*field) hash.text(**field);
        }
    }

    /// @brief Verify decoded metadata against the original product, if retained.
    /// @param[in,out] track Track with validated temporal support.
    /// @param product Original source and provenance fields.
    void metadata(Track& track, const io::Oem& product) const {
        const auto& header = product.header;
        if (auto t = io::resolve(header.creation_date, table)) track.created = *t;
        if (!header.originator.empty()) track.producer = digest::sha256(header.originator);
        track.product = product.raw.empty() ? track.provenance : digest::sha256(product.raw);
        track.verified = verified_source(product);
    }
};

/// @brief Apply one operation to a catalog entry through the matching reader.
/// @param input Borrowed native or decoded trajectory.
/// @param reader UTC conversion policy for decoded data.
/// @param action Operation on a source and its matching reader.
/// @return Operation result with the original error status.
decltype(auto) visit_source(const Input& input, OemReader reader, const auto& action) {
    return std::visit(
        [&](const auto& src) {
            if constexpr (std::is_same_v<std::remove_cvref_t<decltype(src)>, NativeSource>)
                return action(src, detail::NativeReader{});
            else
                return action(src, reader);
        },
        input);
}
} // namespace

namespace detail {
std::expected<Indexed, Issue> bind(const Input& src, io::OffsetTable table, const Request& req) {
    Grid grid{req};
    grid.insert(req.begin);
    grid.insert(req.end);
    Track track{};
    const auto bind_source = [&](const auto& source,
                                 const auto& reader) -> std::expected<Indexed, Issue> {
        auto blocks = prepare(source, reader, grid, track);
        if (!blocks) return error_of(blocks);
        if (!track.verified) return std::unexpected(Issue{Error::invalid_product, source.id});
        return Indexed{source.id,
                       source.revision,
                       source.product.object_id,
                       src,
                       std::move(*blocks),
                       {grid.knots.begin(), grid.knots.end()},
                       track.provenance};
    };
    return visit_source(src, {table}, bind_source);
}
Arc Indexed::arc(const Request& req, Instant lo, Instant hi) const noexcept {
    return visit_source(source, {}, [&](const auto& input, const auto& reader) {
        return resolve_arc(input, blocks, req, lo, hi, reader);
    });
}
} // namespace detail

std::expected<Ledger, Issue> normalize(std::span<const Source> sources, io::OffsetTable table,
                                       const Request& req) {
    const OemReader reader{table};
    return detail::Builder::build(
        sources.size(), req,
        [&](std::size_t i, const auto& action) { return action(sources[i], reader); }, reader);
}

std::expected<Ledger, Issue> normalize_mixed(std::span<const Input> sources, io::OffsetTable table,
                                             const Request& req) {
    const OemReader reader{table};
    return detail::Builder::build(
        sources.size(), req,
        [&](std::size_t i, const auto& action) { return visit_source(sources[i], reader, action); },
        reader);
}

} // namespace conjkit::trajectory
