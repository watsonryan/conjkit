/**
 * @file ocm.cpp
 * @brief Read Cartesian CCSDS OCM 3.0 KVN trajectories and paired covariance histories.
 * @author Watson
 */
#include "epoch_text.hpp"
#include "core/numerics/frozen_rotation.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <locale>
#include <map>
#include <optional>
#include <sstream>
#include <vector>

namespace conjkit::io {
namespace {
namespace tr = trajectory;
/// @brief Borrowed field or record in the current KVN file.
using Text = std::string_view;

/// @brief Strip field padding and CRLF terminators.
/// @param s Raw text.
/// @return Trimmed slice.
Text trim(Text s) {
    const auto first = s.find_first_not_of(" \t\r");
    return first == Text::npos ? Text{} : s.substr(first, s.find_last_not_of(" \t\r") - first + 1);
}

/// @brief Read exactly one whitespace-delimited history record.
struct Record {
    Text rest;        ///< Unconsumed fields on this line.
    std::size_t line; ///< Physical line number.

    /// @return Next field in the record.
    Text take() {
        if (rest.empty()) detail::fail(line, "incomplete OCM record");
        const auto field = rest.substr(0, rest.find_first_of(" \t"));
        rest = trim(rest.substr(field.size()));
        return field;
    }

    /// @brief Shift the decimal exponent before the single conversion to binary64.
    /// @param shift Power of ten that converts the field to SI.
    /// @return Finite SI value.
    double number(int shift) {
        const auto token = take();
        const auto e = token.find_first_of("Ee");
        const auto mantissa = token.substr(0, e);
        if (token.size() > 128 || mantissa.empty() ||
            mantissa.find_first_not_of("+-0123456789.") != Text::npos)
            detail::fail(line, "invalid OCM number");
        if (e != Text::npos) {
            auto exponent = token.substr(e + 1);
            if (exponent.starts_with('+')) {
                exponent.remove_prefix(1);
                if (exponent.starts_with('-')) detail::fail(line, "invalid OCM exponent");
            }
            int power{};
            const auto end = exponent.data() + exponent.size();
            const auto parsed = std::from_chars(exponent.data(), end, power);
            if (parsed.ec != std::errc{} || parsed.ptr != end || power < -1000 || power > 1000)
                detail::fail(line, "invalid OCM exponent");
            shift += power;
        }
        std::string si(mantissa);
        si += 'e';
        si += std::to_string(shift);
        // Convert under the classic locale. The process locale may write a decimal comma.
        std::istringstream in{std::move(si)};
        in.imbue(std::locale::classic());
        double value{};
        in >> value;
        // Some standard libraries signal range loss even when a nonzero subnormal
        // has been rounded correctly. Accept it only after checking the full token.
        const bool tiny = value != 0 && std::abs(value) <= std::numeric_limits<double>::min();
        if (in.bad() || !in.eof() || (in.fail() && !tiny) || !std::isfinite(value) ||
            (value == 0 && mantissa.find_first_of("123456789") != Text::npos))
            detail::fail(line, "invalid or out-of-range OCM number");
        return value;
    }
};

/// @brief Rotate the frozen local axes at each source epoch, including mixed blocks.
/// @tparam Matrix Position or full-state covariance.
/// @param local Lower-triangle covariance mirrored into a symmetric SI matrix.
/// @param state Simultaneous inertial position and velocity.
/// @param tnw Use the velocity axis for TNW or the radial axis for RSW.
/// @param line Source line of the covariance record.
/// @return Inertial covariance after rotating the supplied blocks.
template <class Matrix>
Matrix inertial(const Matrix& local, const CartesianState& state, bool tnw, std::size_t line) {
    using namespace numerics;
    const auto rotation = frozen_rotation(state.position_m, state.velocity_mps,
                                          tnw ? FrozenFrame::tnw : FrozenFrame::rsw);
    if (!rotation) detail::fail(line, "undefined OCM orbital frame");
    const auto result = frozen_covariance(local, *rotation);
    if (!result) detail::fail(line, "OCM covariance rotation overflow");
    return *result;
}

/// @brief Consume one section at a time, retaining only the current section's raw records.
struct Reader {
    OffsetTable table;                              ///< Pinned UTC schedule for every epoch.
    Ocm product{};                                  ///< Output with identity and usable bounds.
    tr::NativeProduct& native = product.trajectory; ///< SI trajectory.
    std::size_t line{};             ///< Line being decoded, including section metadata.
    std::map<Text, Text> fields{};  ///< Distinct metadata keywords of the active section.
    std::vector<Record> records{};  ///< Borrowed rows pending conversion.
    std::optional<Instant> zero{};  ///< Time origin set once by META.
    std::optional<Instant> first{}; ///< Optional earliest epoch declared by META.
    std::optional<Instant> last{};  ///< Optional latest epoch declared by META.
    std::optional<Instant> prior{}; ///< Last raw state epoch across all TRAJ sections.
    std::size_t covariance_count{}; ///< Index of the next trajectory awaiting covariance.

    /// @brief Abort at the line being decoded.
    /// @param reason Diagnostic for the rejected field or structure.
    [[noreturn]] void fail(std::string reason) const { detail::fail(line, std::move(reason)); }

    /// @brief Resolve an absolute UTC label against the pinned schedule.
    /// @param text ISO calendar or ordinal timestamp.
    /// @return Absolute TAI instant.
    Instant utc(Text text) const { return detail::epoch(Clock::utc, text, table, line); }

    /// @brief Resolve a time tag without rounding elapsed seconds through binary64.
    /// @param tag Absolute UTC label or signed decimal seconds from EPOCH_TZERO.
    /// @return Absolute instant within the pinned UTC table.
    Instant epoch(Text tag) const {
        if (tag.find('T') != Text::npos) return utc(tag);
        if (tag.starts_with('+')) {
            tag.remove_prefix(1);
            if (tag.starts_with('-')) fail("invalid OCM timestamp");
        }
        const auto elapsed = detail::epoch(Clock::elapsed_s, tag, table, line, "OCM ").tai_ns;
        // EPOCH_TZERO is within the UTC table and always after the TAI origin.
        if (elapsed > std::numeric_limits<std::int64_t>::max() - zero->tai_ns)
            fail(detail::utc_error(table));
        const Instant result{zero->tai_ns + elapsed};
        if (!utc_label(result, table)) fail(detail::utc_error(table));
        return result;
    }

    /// @brief Translate common inertial axes without rotating inputs.
    /// @param name Exact frame designation.
    /// @return Recognized frame.
    ReferenceFrame axes_of(Text name) const {
        if (name == "GCRF") return ReferenceFrame::gcrf;
        if (name == "EME2000") return ReferenceFrame::eme2000;
        fail("expected GCRF or EME2000");
    }

    /// @brief Read a section keyword with optional fallback for absent fields.
    /// @param key Metadata name.
    /// @param fallback Default value if absence is allowed.
    /// @return Original value or fallback.
    Text field(Text key, std::optional<Text> fallback = {}) const {
        const auto it = fields.find(key);
        if (it != fields.end()) return it->second;
        if (fallback) return *fallback;
        fail("missing OCM " + std::string(key));
    }

    /// @brief Check the CCSDS dimensions and units before applying any SI scaling.
    /// @param key TRAJ_UNITS or COV_UNITS.
    /// @param type Cartesian record type.
    void units(Text key, Text type) const {
        // CCSDS fixes the units through the Cartesian type even when the annotation is absent.
        if (!fields.contains(key)) return;
        std::string actual(field(key));
        std::erase_if(actual, [](char c) { return c == ' ' || c == '\t'; });
        const Text expected = type == "CARTP" ? "[km,km,km]"
                              : type == "CARTPV"
                                  ? "[km,km,km,km/s,km/s,km/s]"
                                  : "[km,km,km,km/s,km/s,km/s,km/s**2,km/s**2,km/s**2]";
        if (actual != expected) fail("unsupported " + std::string(key));
    }

    /// @brief Decode the state history and verify its interpolation support.
    void trajectory() {
        if (field("CENTER_NAME") != "EARTH") fail("OCM requires CENTER_NAME = EARTH");
        const auto axes = axes_of(field("TRAJ_REF_FRAME"));
        if (!native.segments.empty() && axes != product.frame) fail("mixed OCM frames");
        product.frame = axes;
        const auto type = field("TRAJ_TYPE");
        if (type != "CARTPV" && type != "CARTPVA") fail("OCM requires CARTPV or CARTPVA");
        units("TRAJ_UNITS", type);
        if (field("INTERPOLATION", "HERMITE") != "HERMITE" ||
            field("INTERPOLATION_DEGREE", "3") != "3")
            fail("OCM requires cubic Hermite interpolation");
        if (records.size() < 2) fail("OCM requires at least two states per TRAJ");
        auto& segment = native.segments.emplace_back();
        segment.frame = axes;
        if (fields.contains("INTERPOLATION") || fields.contains("INTERPOLATION_DEGREE"))
            segment.profile = tr::Profile::cubic;
        segment.samples.reserve(records.size());
        for (auto row : records) {
            line = row.line;
            const auto t = epoch(row.take());
            if (prior && t <= *prior)
                fail("OCM state epochs must increase strictly, including across TRAJ sections");
            prior = t;
            CartesianState state{};
            for (auto& x : state.position_m)
                x = row.number(3);
            for (auto& x : state.velocity_mps)
                x = row.number(3);
            if (type == "CARTPVA")
                for (int i = 0; i < 3; ++i)
                    row.number(3);
            if (!row.rest.empty()) fail("surplus OCM state columns");
            segment.samples.push_back({t, state});
        }
        const auto start = segment.samples.front().epoch, stop = segment.samples.back().epoch;
        if (first && start < *first) fail("OCM state precedes START_TIME");
        if (last && stop > *last) fail("OCM state follows STOP_TIME");
        segment.usable_start =
            fields.contains("USEABLE_START_TIME") ? epoch(field("USEABLE_START_TIME")) : start;
        segment.usable_stop =
            fields.contains("USEABLE_STOP_TIME") ? epoch(field("USEABLE_STOP_TIME")) : stop;
        if (*segment.usable_start < start || *segment.usable_stop > stop ||
            *segment.usable_start >= *segment.usable_stop)
            fail("invalid OCM usable limits");
        if (native.segments.size() == 1) product.first = *segment.usable_start;
        product.last = *segment.usable_stop;
    }

    /// @brief Pair each covariance section and epoch with its source state in file order.
    void covariance() {
        if (covariance_count >= native.segments.size()) fail("OCM COV without a matching TRAJ");
        auto& segment = native.segments[covariance_count++];
        const auto type = field("COV_TYPE");
        if (type != "CARTP" && type != "CARTPV") fail("OCM requires CARTP or CARTPV covariance");
        if (field("COV_ORDERING") != "LTM") fail("OCM requires COV_ORDERING = LTM");
        units("COV_UNITS", type);
        const auto axes = field("COV_REF_FRAME");
        const bool local = axes == "TNW_INERTIAL" || axes == "RSW_INERTIAL";
        if (!local && axes != (product.frame == ReferenceFrame::gcrf ? "GCRF" : "EME2000"))
            fail("unsupported or inconsistent COV_REF_FRAME");
        if (records.size() != segment.samples.size())
            fail("OCM covariance and state epoch counts differ");
        segment.covariances.reserve(records.size());
        for (auto row : records) {
            line = row.line;
            const auto t = epoch(row.take());
            const auto& sample = segment.samples[segment.covariances.size()];
            if (t != sample.epoch) fail("OCM covariance epoch differs from state epoch");
            const auto read = [&](auto matrix) -> CartesianCovariance {
                for (unsigned i = 0; i < matrix.size(); ++i)
                    for (unsigned j = 0; j <= i; ++j)
                        matrix[i][j] = matrix[j][i] = row.number(6);
                if (!row.rest.empty()) fail("surplus OCM covariance columns");
                return local ? inertial(matrix, sample.state, axes == "TNW_INERTIAL", line)
                             : matrix;
            };
            segment.covariances.push_back(
                {t, segment.frame, type == "CARTP" ? read(Covariance3{}) : read(Covariance6{})});
        }
    }

    /// @brief Process a completed metadata or data section.
    /// @param section Name without the START or STOP suffix.
    void finish(Text section) {
        if (section == "META") {
            if (field("TIME_SYSTEM") != "UTC") fail("OCM requires TIME_SYSTEM = UTC");
            zero = utc(field("EPOCH_TZERO"));
            native.object_id = field("OBJECT_DESIGNATOR");
            product.catalog = field("CATALOG_NAME", "");
            product.international_designator = field("INTERNATIONAL_DESIGNATOR", "");
            product.object_name = field("OBJECT_NAME", "");
            if (fields.contains("START_TIME")) first = epoch(field("START_TIME"));
            if (fields.contains("STOP_TIME")) last = epoch(field("STOP_TIME"));
        } else if (section == "TRAJ") {
            trajectory();
        } else if (section == "COV") {
            covariance();
        } else if (section == "OD") {
            if (product.od_epoch) fail("duplicate OCM OD_EPOCH");
            product.od_epoch = epoch(field("OD_EPOCH"));
        }
        fields.clear();
        records.clear();
    }

    /// @brief Require balanced KVN blocks and prevent metadata from changing inside a history.
    /// @param input Entire KVN text with leading whitespace removed.
    void parse(Text input) {
        Text section = "HEADER";
        std::size_t n{};
        while (!input.empty()) {
            line = ++n;
            const auto end = input.find('\n');
            const auto text = trim(input.substr(0, end));
            input = end == Text::npos ? Text{} : input.substr(end + 1);
            if (text.empty() || text == "COMMENT" || text.starts_with("COMMENT ") ||
                text.starts_with("COMMENT\t"))
                continue;
            const auto equal = text.find('=');
            if (equal == Text::npos && text.ends_with("_START")) {
                const auto name = text.substr(0, text.size() - 6);
                if (section == "HEADER") {
                    if (name != "META" || field("CCSDS_OCM_VERS") != "3.0")
                        fail("expected OCM 3.0 META_START");
                    if (fields.contains("CREATION_DATE"))
                        native.created = utc(field("CREATION_DATE"));
                    native.producer = field("ORIGINATOR", "");
                    fields.clear();
                } else if (!section.empty() || name == "META") {
                    fail("unexpected OCM section after " + std::string(section));
                } else if (name != "TRAJ" && name != "COV" && name != "OD" && name != "MAN" &&
                           name != "PHYS" && name != "PERT" && name != "USER") {
                    fail("unsupported OCM section " + std::string(name));
                }
                section = name;
            } else if (equal == Text::npos && text.ends_with("_STOP")) {
                if (section.empty() || section == "HEADER" ||
                    section != text.substr(0, text.size() - 5))
                    fail("unmatched OCM " + std::string(text));
                finish(section);
                section = {};
            } else if (section.empty()) {
                fail("unexpected content outside OCM section");
            } else if (section == "MAN" || section == "PHYS" || section == "PERT" ||
                       section == "USER") {
                continue;
            } else if (equal != Text::npos) {
                const auto key = trim(text.substr(0, equal)), value = trim(text.substr(equal + 1));
                if (key.empty() || value.empty() || !records.empty()) fail("invalid OCM metadata");
                if (!fields.emplace(key, value).second) fail("duplicate OCM " + std::string(key));
            } else if (section == "TRAJ" || section == "COV") {
                records.push_back({text, line});
            } else {
                fail("expected OCM keyword and value");
            }
        }
        if (!section.empty()) fail("incomplete OCM " + std::string(section));
        if (native.segments.empty()) fail("missing OCM TRAJ");
        if (covariance_count && covariance_count != native.segments.size())
            fail("OCM requires one COV for each TRAJ when covariance is supplied");
    }
};
} // namespace

Parsed<Ocm> parse_ocm_kvn(std::string_view bytes, OffsetTable table) try {
    Reader reader{table};
    reader.parse(bytes);
    return std::move(reader.product);
} catch (const ParseError& e) {
    return std::unexpected(e);
}
} // namespace conjkit::io
