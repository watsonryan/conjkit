/**
 * @file trajectory.cpp
 * @brief Read OEM, OCM and CSV trajectories and align their state and covariance samples.
 * @author Watson
 */
#include "inputs/trajectory.hpp"
#include "json.hpp"
#include <conjkit/io/readers.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <type_traits>

namespace conjkit::case_io::pair {
namespace {
using namespace std::chrono;
using namespace std::chrono_literals;
using json::fail;
/// @brief Non-owning CSV cell or input line.
using Text = std::string_view;
namespace tr = trajectory;

/// @brief TAI minus UTC in seconds, effective at midnight, from IANA update 3992312697.
/// @see https://data.iana.org/time-zones/tzdb/leap-seconds.list
constexpr std::array<io::Offset, 28> changes{
    {{1972y / January / 1, 10s}, {1972y / July / 1, 11s},    {1973y / January / 1, 12s},
     {1974y / January / 1, 13s}, {1975y / January / 1, 14s}, {1976y / January / 1, 15s},
     {1977y / January / 1, 16s}, {1978y / January / 1, 17s}, {1979y / January / 1, 18s},
     {1980y / January / 1, 19s}, {1981y / July / 1, 20s},    {1982y / July / 1, 21s},
     {1983y / July / 1, 22s},    {1985y / July / 1, 23s},    {1988y / January / 1, 24s},
     {1990y / January / 1, 25s}, {1991y / January / 1, 26s}, {1992y / July / 1, 27s},
     {1993y / July / 1, 28s},    {1994y / July / 1, 29s},    {1996y / January / 1, 30s},
     {1997y / July / 1, 31s},    {1999y / January / 1, 32s}, {2006y / January / 1, 33s},
     {2009y / January / 1, 34s}, {2012y / July / 1, 35s},    {2015y / July / 1, 36s},
     {2017y / January / 1, 37s}}};
/// @brief Exclusive expiration date of the pinned IANA table.
constexpr io::OffsetTable offsets{changes, 2027y / June / 28};
/// @brief Common diagnostic for input beyond the verified conversion table.
constexpr auto utc_error = "expected valid UTC in [1972-01-01, 2027-06-28)";

/// @brief Restore the UTC date and time, including positive leap seconds.
/// @param instant Absolute TAI epoch.
/// @return Round-tripped UTC label, or no value outside the pinned table.
std::optional<io::Utc> utc(Instant instant) {
    return io::utc_label(instant, offsets);
}

/// @brief Parse a signed decimal time directly in integer nanoseconds.
/// @param clock Column name specifying time convention and units.
/// @param field Timestamp as written.
/// @param where Option name or path for errors.
/// @return Absolute TAI time or elapsed time from the shared origin.
Instant epoch(Text clock, Text field, const std::string& where) {
    const auto convention = clock == "utc"   ? io::Clock::utc
                            : clock == "t_s" ? io::Clock::elapsed_s
                                             : io::Clock::tai_ns;
    const auto instant = io::parse_epoch(convention, field, offsets);
    if (!instant) fail(Exit::usage, where + instant.error().reason);
    return *instant;
}

/// @brief Report a rejected file with its path and, when known, its line.
/// @param path Source file.
/// @param error First fault found by the library reader.
[[noreturn]] void reject(const std::filesystem::path& path, const io::ParseError& error) {
    fail(Exit::usage,
         path.string() + (error.line ? ":" + std::to_string(error.line) : "") + " " + error.reason);
}

/// @brief Bind a decoded orbit message to the identity and limits used by the commands.
/// @param decoded Library result with SI states and TAI epochs.
/// @return Product owning the native trajectory.
Product from_ocm(io::Ocm decoded) {
    Product product;
    product.id = decoded.trajectory.object_id;
    product.frame = decoded.frame;
    product.identity = {ProductFormat::ocm,
                        product.id,
                        decoded.trajectory.producer,
                        std::move(decoded.catalog),
                        std::move(decoded.international_designator),
                        std::move(decoded.object_name)};
    product.od_epoch = decoded.od_epoch;
    product.first = decoded.first;
    product.last = decoded.last;
    product.data = std::move(decoded.trajectory);
    return product;
}

/// @brief Borrow the original source with no physical position or velocity error allowance.
/// @param input Decoded trajectory kept alive during normalization.
/// @param id Distinct positive identifier in primary then secondary order.
/// @return Input borrowing this product until normalization finishes.
tr::Input source(const Product& input, std::uint64_t id) {
    return std::visit(
        [&](const auto& product) -> tr::Input {
            return tr::ProductSource<std::remove_cvref_t<decltype(product)>>{
                product, id, 1, {}, MotionBounds{0., 0.}, input.provenance};
        },
        input.data);
}

/// @brief Count source epochs and segment boundaries for the normalization work limit.
/// @param input Decoded trajectory.
/// @return Upper bound on distinct knots before common-window clipping.
std::size_t knots(const Product& input) {
    return std::visit(
        [](const auto& product) {
            std::size_t n{};
            for (const auto& s : product.segments)
                n += s.samples.size() + s.covariances.size() + 2;
            return n;
        },
        input.data);
}

/// @brief Require a single source of covariance and preserve gaps between OEM segments.
/// @param[in,out] product Ephemeris to augment with separate covariance samples.
/// @param object Resolved ephemeris frame and covariance path.
/// @param contents Unmodified covariance CSV bytes.
void attach(Product& product, const Object& object, const std::string& contents) {
    auto decoded = io::parse_csv_covariance(contents, *object.frame, offsets);
    if (!decoded) reject(*object.covariance, decoded.error());
    auto& rows = decoded->rows;
    if (decoded->elapsed != product.relative)
        fail(Exit::usage, "ephemeris and covariance time origins differ", Remedy::covariance);
    if (auto* native = std::get_if<tr::NativeProduct>(&product.data)) {
        if (product.identity.format == ProductFormat::ocm &&
            (native->segments.size() != 1 || !native->segments.front().covariances.empty()))
            fail(Exit::usage, "an OCM sidecar requires one segment without embedded covariance",
                 Remedy::covariance);
        auto& data = native->segments.front().covariances;
        if (!data.empty())
            fail(Exit::usage, "cannot replace inline CSV covariance", Remedy::covariance);
        if (rows.front().epoch < product.first || rows.back().epoch > product.last)
            fail(Exit::usage, "covariance epoch outside the trajectory", Remedy::covariance);
        data = std::move(rows);
        return;
    }
    auto& oem = std::get<io::Oem>(product.data);
    for (const auto& segment : oem.segments)
        if (!segment.covariances.empty())
            fail(Exit::usage, "cannot replace embedded OEM covariance", Remedy::covariance);
    // The augmented in-memory product no longer represents the OEM bytes alone.
    // Both file digests remain in the source provenance.
    oem.raw.clear();
    auto segment = oem.segments.begin();
    for (const auto& row : rows) {
        const auto label = utc(row.epoch);
        if (!label) fail(Exit::usage, utc_error);
        while (segment != oem.segments.end() && segment->stop < *label)
            ++segment;
        if (segment == oem.segments.end() || *label < segment->start)
            fail(Exit::usage, "covariance epoch outside OEM segments", Remedy::covariance);
        segment->covariances.push_back({*label, row.frame, row.matrix_si});
    }
}

} // namespace

ReferenceFrame frame(std::string_view name) {
    if (name == "GCRF") return ReferenceFrame::gcrf;
    if (name == "EME2000") return ReferenceFrame::eme2000;
    fail(Exit::usage, "expected GCRF or EME2000");
}

std::chrono::nanoseconds gap(double seconds) {
    const double ns = seconds * 1.e9;
    if (!(ns >= 1. && ns <= 0x1p53) || std::round(ns) / 1.e9 != seconds)
        fail(Exit::usage, "max_gap_s must be a positive whole number of nanoseconds up to 2^53 ns");
    return std::chrono::nanoseconds{std::llround(ns)};
}

Instant absolute_utc(std::string_view text) {
    return epoch("utc", text, {});
}

Instant absolute_utc(io::Utc label) {
    const auto instant = io::resolve(label, offsets);
    if (!instant) fail(Exit::usage, utc_error);
    return *instant;
}

std::optional<std::chrono::seconds> utc_offset(io::Utc label) {
    if (!io::resolve(label, offsets)) return {};
    const auto next = std::ranges::upper_bound(changes, label.date, {}, &io::Offset::effective);
    return (next - 1)->tai_minus_utc;
}

Product read_product(Object& object, std::string fallback) {
    const auto raw = json::bytes(object.ephemeris);
    auto identity = "nominal-interpolant/v1:" + digest::hex(digest::sha256(raw));
    const auto start = raw.find_first_not_of(" \r\n\t");
    if (start == Text::npos) fail(Exit::usage, object.ephemeris.string() + " is empty");
    const auto first = Text(raw).substr(start);
    Product product;
    if (first.starts_with("CCSDS_OCM_VERS")) {
        auto decoded = io::parse_ocm_kvn(first, offsets);
        if (!decoded) reject(object.ephemeris, decoded.error());
        product = from_ocm(std::move(*decoded));
        if (object.frame && *object.frame != product.frame)
            fail(Exit::usage, object.ephemeris.string() + " inconsistent OCM reference frame",
                 Remedy::frame);
        object.frame = product.frame;
        if (object.id.empty()) object.id = product.id;
    } else if (first.starts_with('<') || first.starts_with("CCSDS_OEM_VERS")) {
        auto decoded = first.starts_with('<') ? io::parse_provider_oem_xml(raw)
                                              : io::parse_provider_oem_kvn(raw);
        if (!decoded)
            fail(Exit::usage, object.ephemeris.string() + ":" +
                                  std::to_string(decoded.error().line) + " " +
                                  decoded.error().reason);
        if (object.id.empty()) object.id = decoded->object_id;
        for (const auto& segment : decoded->segments) {
            if (object.frame && *object.frame != segment.frame)
                fail(Exit::usage, object.ephemeris.string() + " inconsistent OEM reference frame",
                     Remedy::frame);
            object.frame = segment.frame;
        }
        auto& a = decoded->segments.front();
        auto& b = decoded->segments.back();
        product.first = absolute_utc(a.usable_start.value_or(a.start));
        product.last = absolute_utc(b.usable_stop.value_or(b.stop));
        product.identity = {
            ProductFormat::oem,  decoded->object_id, decoded->header.originator, {}, {},
            decoded->object_name};
        product.data = std::move(*decoded);
    } else {
        if (object.id.empty()) object.id = std::move(fallback);
        if (!object.frame) object.frame = ReferenceFrame::gcrf;
        auto& native = std::get<tr::NativeProduct>(product.data);
        native.object_id = object.id;
        auto decoded = io::parse_csv_trajectory(raw, *object.frame, offsets);
        if (!decoded) reject(object.ephemeris, decoded.error());
        product.relative = decoded->elapsed;
        const auto& segment = native.segments.emplace_back(std::move(decoded->segment));
        product.first = segment.samples.front().epoch;
        product.last = segment.samples.back().epoch;
    }
    if (*object.frame != ReferenceFrame::gcrf && *object.frame != ReferenceFrame::eme2000)
        fail(Exit::usage, "screen requires GCRF or EME2000");
    if (object.covariance) {
        const auto extra = json::bytes(*object.covariance);
        attach(product, object, extra);
        identity += ":" + digest::hex(digest::sha256(extra));
    }
    product.id = object.id;
    product.frame = *object.frame;
    product.provenance = digest::sha256(identity);
    return product;
}

std::optional<std::string> utc_label(Instant t) {
    const auto label = utc(t);
    if (!label) return {};
    return format_utc(*label);
}

std::string format_utc(io::Utc label) {
    const auto elapsed = duration_cast<seconds>(label.since_midnight);
    const auto fraction = (label.since_midnight - elapsed).count();
    const bool leap = elapsed >= days{1};
    const auto clock = hh_mm_ss{leap ? elapsed - 1s : elapsed};
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setfill('0') << std::setw(4) << int(label.date.year()) << '-' << std::setw(2)
        << unsigned(label.date.month()) << '-' << std::setw(2) << unsigned(label.date.day()) << 'T'
        << std::setw(2) << clock.hours().count() << ':' << std::setw(2) << clock.minutes().count()
        << ':' << std::setw(2) << clock.seconds().count() + leap << '.' << std::setw(9) << fraction
        << 'Z';
    return out.str();
}

Inputs load_inputs(std::array<Object, 2>& objects, std::chrono::nanoseconds max_gap,
                   const Window& window) {
    std::error_code ec;
    if (std::filesystem::equivalent(objects[0].ephemeris, objects[1].ephemeris, ec))
        fail(Exit::usage, "two distinct ephemeris files are required");
    const auto a = read_product(objects[0], "A"), b = read_product(objects[1], "B");
    return normalize_pair(a, b, max_gap, nullptr, window);
}

namespace {
/// @brief Apply caller limits to usable bounds before constructing the common grid.
/// @param sources Decoded tracks in display order.
/// @param request Unclipped usable bounds and normalization policy.
/// @param relative True for a shared elapsed time origin.
/// @param window Requested limits, either or both of which may be absent.
/// @return Ledger and both original limits for reporting any clipped endpoints.
Inputs align(std::span<const tr::Input> sources, tr::Request request, bool relative,
             const Window& window) {
    const auto clock = relative ? "t_s" : "utc";
    std::optional<Instant> start, stop;
    if (!window.start.empty()) start = epoch(clock, window.start, "--start ");
    if (!window.stop.empty()) stop = epoch(clock, window.stop, "--stop ");
    if (start && stop && *start >= *stop) fail(Exit::usage, "--start must precede --stop");
    const bool full = (!start || *start >= request.begin) && (!stop || *stop <= request.end);
    if (start) request.begin = std::max(request.begin, *start);
    if (stop) request.end = std::min(request.end, *stop);
    if (request.begin >= request.end)
        fail(Exit::incomplete, "no positive-duration overlap with usable trajectories",
             Remedy::coverage);
    auto ledger = tr::normalize_mixed(sources, offsets, request);
    if (!ledger) {
        if (ledger.error() == tr::Error::invalid_identity)
            fail(Exit::usage, "provider object IDs must be distinct");
        if (ledger.error() == tr::Error::invalid_epoch) fail(Exit::usage, utc_error);
        fail(Exit::usage, "cannot normalize trajectory samples or segment boundaries");
    }
    return {std::move(*ledger), relative, full, start, stop};
}
} // namespace

Inputs normalize_single(const Product& product, std::chrono::nanoseconds max_gap,
                        const Window& window) {
    const std::array sources{source(product, 1)};
    const tr::Request request{product.first, product.last, product.frame, max_gap, knots(product)};
    return align(sources, request, product.relative, window);
}

Inputs normalize_pair(const Product& a, const Product& b, std::chrono::nanoseconds max_gap,
                      const Product* other_primary, const Window& window) {
    auto first = b.first, last = b.last;
    const auto intersect = [&](const Product& primary) {
        const auto decision = compare_identity(primary.identity, b.identity);
        if (decision.match == IdentityMatch::same)
            fail(Exit::usage, "cannot screen a spacecraft against itself (" + primary.identity.id +
                                  " and " + b.identity.id + " match by " +
                                  std::string(decision.basis) + ")");
        if (primary.id == b.id) fail(Exit::usage, "object IDs must be distinct");
        if (primary.relative != b.relative)
            fail(Exit::usage, "cannot pair elapsed t_s with absolute epochs");
        if (primary.frame != b.frame)
            fail(Exit::usage, "both trajectories must use the same frame", Remedy::frame);
        first = std::max(first, primary.first);
        last = std::min(last, primary.last);
    };
    intersect(a);
    if (other_primary) intersect(*other_primary);
    const std::array sources{source(a, 1), source(b, 2)};
    const tr::Request request{first, last, a.frame, max_gap, knots(a) + knots(b)};
    return align(sources, request, a.relative, window);
}
} // namespace conjkit::case_io::pair
