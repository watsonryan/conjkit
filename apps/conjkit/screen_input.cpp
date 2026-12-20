/**
 * @file screen_input.cpp
 * @brief Read OEM, OCM and CSV trajectories and align their state and covariance samples.
 * @author Watson
 */
#include "screen_input.hpp"
#include "json.hpp"
#include "ocm.hpp"

#include <algorithm>
#include <array>
#include <charconv>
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
    const auto next = std::ranges::upper_bound(changes, instant, {}, [](io::Offset change) {
        return Instant{duration_cast<nanoseconds>(sys_days(change.effective).time_since_epoch() +
                                                  change.tai_minus_utc)
                           .count()};
    });
    if (next == changes.begin()) return {};
    const auto time =
        sys_time<nanoseconds>{nanoseconds{instant.tai_ns} - (next - 1)->tai_minus_utc};
    auto date = floor<days>(time);
    // During a positive leap the old offset still applies through 23:59:60.
    if (next != changes.end() && date == sys_days(next->effective)) date -= days{1};
    const io::Utc label{year_month_day(date), time - date};
    const auto check = io::resolve(label, offsets);
    if (!check || *check != instant) return {};
    return label;
}

/// @brief Parse a signed decimal time directly in integer nanoseconds.
/// @param clock Column name specifying time convention and units.
/// @param field Timestamp as written in the CSV.
/// @param where Path and line for errors.
/// @return Absolute TAI time or elapsed time from the shared origin.
Instant epoch(Text clock, Text field, const std::string& where) {
    if (clock == "utc") {
        const auto label = io::parse_utc_label(field, offsets);
        if (!label) fail(2, where + utc_error);
        return absolute_utc(*label);
    }
    std::string digits(field);
    if (clock == "t_s") {
        const auto dot = digits.find('.');
        const auto fraction = dot == Text::npos ? 0 : digits.size() - dot - 1;
        if (dot != Text::npos) {
            if (fraction == 0 || fraction > 9 ||
                digits.find_first_not_of("0123456789", dot + 1) != Text::npos)
                fail(2, where + "expected decimal seconds with up to nine fractional digits");
            digits.erase(dot, 1);
        }
        if (digits.empty() || digits == "-") fail(2, where + "missing time");
        digits.append(9 - fraction, '0');
    }
    std::int64_t ns{};
    const auto end = digits.data() + digits.size();
    const auto [last, ec] = std::from_chars(digits.data(), end, ns);
    if (ec != std::errc{} || last != end) fail(2, where + "invalid or out-of-range timestamp");
    return {ns};
}

/// @brief Strip field padding and a terminal carriage return on CRLF files.
/// @param value Untrimmed line or field.
/// @return Borrowed text without edge whitespace.
Text trim(Text value) {
    const auto start = value.find_first_not_of(" \t\r");
    return start == Text::npos ? Text{}
                               : value.substr(start, value.find_last_not_of(" \t\r") - start + 1);
}

/// @brief Consume one unquoted column without accepting empty or surplus cells.
struct Row {
    Text rest;         ///< Unparsed cells including separators.
    std::string where; ///< Source path and line number.

    /// @return Next nonempty column.
    Text take() {
        const auto comma = rest.find(',');
        const auto value = trim(rest.substr(0, comma));
        if (value.empty() || (comma != Text::npos && comma + 1 == rest.size()))
            fail(2, where + "missing CSV field");
        rest = comma == Text::npos ? Text{} : rest.substr(comma + 1);
        return value;
    }

    /// @return Finite SI value under a fixed decimal locale.
    double number() {
        const auto cell = take();
        std::istringstream in{std::string(cell)};
        in.imbue(std::locale::classic());
        double value{};
        if (!(in >> value) || !in.eof() || !std::isfinite(value) ||
            (value == 0. &&
             cell.substr(0, cell.find_first_of("Ee")).find_first_of("123456789") != Text::npos))
            fail(2, where + "invalid Cartesian value");
        return value;
    }
};

/// @brief Upper triangle of a Cartesian position covariance in square meters.
constexpr Text position_columns = "xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2";
/// @brief Dimension order is X,Y,Z,VX,VY,VZ, with one-based indices.
constexpr Text full_columns = "c11,c21,c22,c31,c32,c33,c41,c42,c43,c44,c51,c52,c53,c54,c55,"
                              "c61,c62,c63,c64,c65,c66";

/// @brief Read a symmetric covariance. Position-only inputs assume zero velocity uncertainty.
/// @param[in,out] row Unconsumed covariance columns.
/// @param full True for the 21 lower-triangle entries of a full state covariance.
/// @return Matrix in SI Cartesian position and velocity order.
Covariance6 covariance(Row& row, bool full) {
    Covariance6 matrix{};
    if (full) {
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = 0; j <= i; ++j)
                matrix[i][j] = matrix[j][i] = row.number();
    } else {
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = i; j < 3; ++j)
                matrix[i][j] = matrix[j][i] = row.number();
    }
    return matrix;
}

/// @brief Read one continuous track or an independently timed covariance series.
/// @param path File name for line-specific errors.
/// @param data Original CSV bytes.
/// @param frame Common inertial axes of states and Cartesian covariance.
/// @param sidecar Expect time and covariance columns only.
/// @param[out] relative True for elapsed seconds from a shared origin.
/// @return Ordered SI samples with their interpolation profile.
tr::NativeSegment csv(const std::filesystem::path& path, Text data, ReferenceFrame frame,
                      bool sidecar, bool& relative) {
    tr::NativeSegment segment;
    segment.frame = frame;
    Text clock, uncertainty;
    std::optional<Instant> previous;
    for (unsigned line = 1; !data.empty(); ++line) {
        const auto end = data.find('\n');
        const auto text = trim(data.substr(0, end));
        data = end == Text::npos ? Text{} : data.substr(end + 1);
        if (text.empty() || text.starts_with('#')) continue;
        Row row{text, path.string() + ":" + std::to_string(line) + " "};
        if (clock.empty()) {
            clock = row.take();
            if (clock != "t_s" && clock != "tai_ns" && clock != "utc")
                fail(2, row.where + "expected t_s, tai_ns or utc as first column");
            relative = clock == "t_s";
            if (!sidecar) {
                if (row.take() != "x_m" || row.take() != "y_m" || row.take() != "z_m")
                    fail(2, row.where + "expected x_m,y_m,z_m");
                segment.profile = tr::Profile::linear;
                if (!row.rest.empty()) {
                    if (row.take() != "vx_mps" || row.take() != "vy_mps" || row.take() != "vz_mps")
                        fail(2, row.where + "expected vx_mps,vy_mps,vz_mps");
                    segment.profile = tr::Profile::cubic;
                }
            }
            uncertainty = row.rest;
            if ((sidecar || !uncertainty.empty()) && uncertainty != full_columns &&
                uncertainty != position_columns)
                fail(2,
                     row.where + "expected six position covariance or 21 lower triangle columns");
            continue;
        }
        const auto t = epoch(clock, row.take(), row.where);
        if (previous && t <= *previous) fail(2, row.where + "epochs must increase strictly");
        previous = t;
        if (!sidecar) {
            CartesianState state{};
            for (auto& x : state.position_m)
                x = row.number();
            if (segment.profile == tr::Profile::cubic)
                for (auto& x : state.velocity_mps)
                    x = row.number();
            segment.samples.push_back({t, state});
        }
        if (!uncertainty.empty())
            segment.covariances.push_back({t, frame, covariance(row, uncertainty == full_columns)});
        if (!row.rest.empty()) fail(2, row.where + "unexpected CSV columns");
    }
    if (!previous || (!sidecar && segment.samples.size() < 2))
        fail(2,
             path.string() + (sidecar ? " needs covariance data" : " needs at least two states"));
    return segment;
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
    bool relative{};
    auto rows = csv(*object.covariance, contents, *object.frame, true, relative).covariances;
    if (relative != product.relative) fail(2, "ephemeris and covariance time origins differ");
    if (auto* native = std::get_if<tr::NativeProduct>(&product.data)) {
        if (product.identity.format == ProductFormat::ocm &&
            (native->segments.size() != 1 || !native->segments.front().covariances.empty()))
            fail(2, "an OCM sidecar requires one segment without embedded covariance");
        auto& data = native->segments.front().covariances;
        if (!data.empty()) fail(2, "cannot replace inline CSV covariance");
        if (rows.front().epoch < product.first || rows.back().epoch > product.last)
            fail(2, "covariance epoch outside the trajectory");
        data = std::move(rows);
        return;
    }
    auto& oem = std::get<io::Oem>(product.data);
    for (const auto& segment : oem.segments)
        if (!segment.covariances.empty()) fail(2, "cannot replace embedded OEM covariance");
    // The augmented in-memory product no longer represents the OEM bytes alone.
    // Both file digests remain in the source provenance.
    oem.raw.clear();
    auto segment = oem.segments.begin();
    for (const auto& row : rows) {
        const auto label = utc(row.epoch);
        if (!label) fail(2, utc_error);
        while (segment != oem.segments.end() && segment->stop < *label)
            ++segment;
        if (segment == oem.segments.end() || *label < segment->start)
            fail(2, "covariance epoch outside OEM segments");
        segment->covariances.push_back({*label, row.frame, row.matrix_si});
    }
}

} // namespace

ReferenceFrame frame(std::string_view name) {
    if (name == "GCRF") return ReferenceFrame::gcrf;
    if (name == "EME2000") return ReferenceFrame::eme2000;
    fail(2, "expected GCRF or EME2000");
}

std::chrono::nanoseconds gap(double seconds) {
    const double ns = seconds * 1.e9;
    if (!(ns >= 1. && ns <= 0x1p53) || std::round(ns) / 1.e9 != seconds)
        fail(2, "max_gap_s must be a positive whole number of nanoseconds up to 2^53 ns");
    return std::chrono::nanoseconds{std::llround(ns)};
}

Instant absolute_utc(std::string_view text) {
    return epoch("utc", text, {});
}

Instant absolute_utc(io::Utc label) {
    const auto instant = io::resolve(label, offsets);
    if (!instant) fail(2, utc_error);
    return *instant;
}

std::optional<std::chrono::seconds> utc_offset(io::Utc label) {
    if (!io::resolve(label, offsets)) return {};
    const auto next = std::ranges::upper_bound(changes, label.date, {}, &io::Offset::effective);
    return (next - 1)->tai_minus_utc;
}

Instant ocm_epoch(Instant zero, std::string_view tag) {
    if (tag.find('T') != Text::npos) return absolute_utc(tag);
    if (tag.starts_with('+')) {
        tag.remove_prefix(1);
        if (tag.starts_with('-')) fail(2, "invalid OCM timestamp");
    }
    const auto elapsed = epoch("t_s", tag, "OCM ").tai_ns;
    // EPOCH_TZERO is within the UTC table and always after the TAI origin.
    if (elapsed > std::numeric_limits<std::int64_t>::max() - zero.tai_ns) fail(2, utc_error);
    const Instant result{zero.tai_ns + elapsed};
    if (!utc(result)) fail(2, utc_error);
    return result;
}

Product read_product(Object& object, std::string fallback) {
    const auto raw = json::bytes(object.ephemeris);
    auto identity = "nominal-interpolant/v1:" + digest::hex(digest::sha256(raw));
    const auto start = raw.find_first_not_of(" \r\n\t");
    if (start == Text::npos) fail(2, object.ephemeris.string() + " is empty");
    const auto first = Text(raw).substr(start);
    Product product;
    if (first.starts_with("CCSDS_OCM_VERS")) {
        try {
            product = read_ocm(first);
        } catch (const Diagnostic& d) {
            fail(d.code, object.ephemeris.string() + ":" + d.message);
        }
        if (object.frame && *object.frame != product.frame)
            fail(2, object.ephemeris.string() + " inconsistent OCM reference frame");
        object.frame = product.frame;
        if (object.id.empty()) object.id = product.id;
    } else if (first.starts_with('<') || first.starts_with("CCSDS_OEM_VERS")) {
        auto decoded = first.starts_with('<') ? io::parse_provider_oem_xml(raw)
                                              : io::parse_provider_oem_kvn(raw);
        if (!decoded)
            fail(2, object.ephemeris.string() + ":" + std::to_string(decoded.error().line) + " " +
                        decoded.error().reason);
        if (object.id.empty()) object.id = decoded->object_id;
        for (const auto& segment : decoded->segments) {
            if (object.frame && *object.frame != segment.frame)
                fail(2, object.ephemeris.string() + " inconsistent OEM reference frame");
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
        const auto& segment = native.segments.emplace_back(
            csv(object.ephemeris, raw, *object.frame, false, product.relative));
        product.first = segment.samples.front().epoch;
        product.last = segment.samples.back().epoch;
    }
    if (*object.frame != ReferenceFrame::gcrf && *object.frame != ReferenceFrame::eme2000)
        fail(2, "screen requires GCRF or EME2000");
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

namespace {
/// @brief Locate a simultaneous distribution directly in measured records before releasing them.
/// @details Interpolation supports in the ledger need two covariance samples. A single exact
/// sample is sufficient for orbital propagation. Each source cursor advances only forward.
/// @param first Decoded primary with its original covariance epochs.
/// @param second Decoded secondary with its original covariance epochs.
/// @param ledger Clipped time grid and original Cartesian state supports.
/// @return Earliest simultaneous state and covariance samples or a specific input restriction.
std::expected<OrbitalAnchor, Text> orbital_anchor(const Product& first, const Product& second,
                                                  const tr::Ledger& ledger) {
    const std::array sources{&first, &second};
    for (const auto* source : sources)
        if (std::visit(
                [](const auto& data) {
                    return std::ranges::all_of(data.segments,
                                               [](const auto& s) { return s.covariances.empty(); });
                },
                source->data))
            return std::unexpected("missing_covariance");
    const auto grid = ledger.edges();
    const auto tracks = ledger.tracks();
    std::array<std::size_t, 2> segment{}, index{};
    Text reason = "no_common_state_covariance_epoch";
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const bool last = i + 1 == grid.size();
        OrbitalAnchor anchor{grid[i], {}, {}};
        bool matched = true, compatible = true;
        for (unsigned n = 0; n < 2 && matched; ++n) {
            const auto& arc = tracks[n].arcs[last ? i - 1 : i];
            if (arc.status != tr::Status::available ||
                (last ? arc.state.end : arc.state.begin) != grid[i]) {
                matched = false;
                break;
            }
            if (segment[n] != arc.segment) {
                segment[n] = arc.segment;
                index[n] = 0;
            }
            anchor.states[n] = arc.state.samples[last];
            const auto status = std::visit(
                [&](const auto& data) {
                    const auto& rows = data.segments[arc.segment].covariances;
                    auto& j = index[n];
                    while (j < rows.size()) {
                        const auto t = [&] {
                            if constexpr (std::is_same_v<decltype(rows[j].epoch), Instant>)
                                return rows[j].epoch;
                            else
                                return absolute_utc(rows[j].epoch);
                        }();
                        if (t > grid[i]) break;
                        if (t == grid[i]) {
                            if (rows[j].frame != arc.frame) return tr::Status::unsupported_frame;
                            anchor.covariances[n] = rows[j].matrix_si;
                            return tr::Status::available;
                        }
                        ++j;
                    }
                    return tr::Status::missing_covariance;
                },
                sources[n]->data);
            matched = status != tr::Status::missing_covariance;
            if (status == tr::Status::unsupported_frame) compatible = false;
        }
        if (matched && compatible) return anchor;
        if (matched) reason = "unsupported_frame";
    }
    return std::unexpected(reason);
}
} // namespace

Inputs load_inputs(std::array<Object, 2>& objects, std::chrono::nanoseconds max_gap,
                   const Window& window, bool orbital) {
    std::error_code ec;
    if (std::filesystem::equivalent(objects[0].ephemeris, objects[1].ephemeris, ec))
        fail(2, "two distinct ephemeris files are required");
    const auto a = read_product(objects[0], "A"), b = read_product(objects[1], "B");
    auto inputs = normalize_pair(a, b, max_gap, nullptr, window);
    if (orbital) inputs.anchor = orbital_anchor(a, b, inputs.ledger);
    return inputs;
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
    if (start && stop && *start >= *stop) fail(2, "--start must precede --stop");
    const bool full = (!start || *start >= request.begin) && (!stop || *stop <= request.end);
    if (start) request.begin = std::max(request.begin, *start);
    if (stop) request.end = std::min(request.end, *stop);
    if (request.begin >= request.end)
        fail(4, "no positive-duration overlap with usable trajectories");
    auto ledger = tr::normalize_mixed(sources, offsets, request);
    if (!ledger) {
        if (ledger.error() == tr::Error::invalid_identity)
            fail(2, "provider object IDs must be distinct");
        if (ledger.error() == tr::Error::invalid_epoch) fail(2, utc_error);
        fail(2, "cannot normalize trajectory samples or segment boundaries");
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
            fail(2, "cannot screen a spacecraft against itself (" + primary.identity.id + " and " +
                        b.identity.id + " match by " + std::string(decision.basis) + ")");
        if (primary.id == b.id) fail(2, "object IDs must be distinct");
        if (primary.relative != b.relative) fail(2, "cannot pair elapsed t_s with absolute epochs");
        if (primary.frame != b.frame) fail(2, "both trajectories must use the same frame");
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
