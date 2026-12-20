/**
 * @file ocm.cpp
 * @brief Read Cartesian CCSDS OCM 3.0 KVN trajectories and paired covariance histories.
 * @author Watson
 */
#include "ocm.hpp"
#include "json.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <map>

namespace conjkit::case_io::pair {
namespace {
namespace tr = trajectory;
using json::fail;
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
        if (rest.empty()) fail(2, "incomplete OCM record");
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
            fail(2, "invalid OCM number");
        if (e != Text::npos) {
            auto exponent = token.substr(e + 1);
            if (exponent.starts_with('+')) {
                exponent.remove_prefix(1);
                if (exponent.starts_with('-')) fail(2, "invalid OCM exponent");
            }
            int power{};
            const auto end = exponent.data() + exponent.size();
            const auto parsed = std::from_chars(exponent.data(), end, power);
            if (parsed.ec != std::errc{} || parsed.ptr != end || power < -1000 || power > 1000)
                fail(2, "invalid OCM exponent");
            shift += power;
        }
        std::string si(mantissa);
        si += 'e';
        si += std::to_string(shift);
        char* end{};
        const auto value = std::strtod(si.c_str(), &end);
        if (end != si.data() + si.size() || !std::isfinite(value) ||
            (value == 0 && mantissa.find_first_of("123456789") != Text::npos))
            fail(2, "invalid or out-of-range OCM number");
        return value;
    }
};

/// @brief Compute the right-handed vector product.
/// @param a First direction.
/// @param b Second direction.
/// @return Vector normal to both inputs.
Vec3 cross(Vec3 a, Vec3 b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/// @brief Reject degenerate source vectors before defining an orbital frame.
/// @param x Direction to normalize.
/// @param minimum Minimum allowed norm, dimensionless for the orbit normal.
/// @return Unit direction.
Vec3 unit(Vec3 x, double minimum = 0.) {
    const double length = std::hypot(x[0], x[1], x[2]);
    if (!std::isfinite(length) || length <= minimum) fail(2, "undefined OCM orbital frame");
    for (auto& component : x)
        component /= length;
    return x;
}

/// @brief Rotate the frozen local axes at each source epoch, including mixed blocks.
/// @param local Lower-triangle covariance mirrored into a symmetric SI matrix.
/// @param state Simultaneous inertial position and velocity.
/// @param tnw Use the velocity axis for TNW or the radial axis for RSW.
/// @return Inertial covariance under the block diagonal rotation diag(R,R).
Covariance6 inertial(const Covariance6& local, const CartesianState& state, bool tnw) {
    const auto radial = unit(state.position_m);
    const auto tangent = unit(state.velocity_mps);
    const auto normal = unit(cross(radial, tangent), 1.e-8);
    const auto first = tnw ? tangent : radial;
    const Matrix3 axes{first, unit(cross(normal, first)), normal};
    Covariance6 result{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j <= i; ++j) {
            double value{};
            for (int k = 0; k < 3; ++k)
                for (int l = 0; l < 3; ++l)
                    value +=
                        axes[k][i % 3] * local[3 * (i / 3) + k][3 * (j / 3) + l] * axes[l][j % 3];
            if (!std::isfinite(value)) fail(2, "OCM covariance rotation overflow");
            result[i][j] = result[j][i] = value;
        }
    return result;
}

/// @brief Consume one section at a time, retaining only the current section's raw records.
struct Reader {
    Product product{}; ///< Output with original object identity and usable bounds.
    tr::NativeProduct& native = std::get<tr::NativeProduct>(product.data); ///< SI trajectory.
    std::size_t line{};             ///< Line being decoded, including section metadata.
    std::map<Text, Text> fields{};  ///< Distinct metadata keywords of the active section.
    std::vector<Record> records{};  ///< Borrowed rows pending conversion.
    std::optional<Instant> zero{};  ///< Time origin set once by META.
    std::optional<Instant> first{}; ///< Optional earliest epoch declared by META.
    std::optional<Instant> last{};  ///< Optional latest epoch declared by META.
    std::size_t covariance_count{}; ///< Index of the next trajectory awaiting covariance.

    /// @brief Read a section keyword with optional fallback for absent fields.
    /// @param key Metadata name.
    /// @param fallback Default value if absence is allowed.
    /// @return Original value or fallback.
    Text field(Text key, std::optional<Text> fallback = {}) const {
        const auto it = fields.find(key);
        if (it != fields.end()) return it->second;
        if (fallback) return *fallback;
        fail(2, "missing OCM " + std::string(key));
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
        if (actual != expected) fail(2, "unsupported " + std::string(key));
    }

    /// @brief Decode the state history and verify its interpolation support.
    void trajectory() {
        if (field("CENTER_NAME") != "EARTH") fail(2, "OCM requires CENTER_NAME = EARTH");
        const auto axes = frame(field("TRAJ_REF_FRAME"));
        if (!native.segments.empty() && axes != product.frame) fail(2, "mixed OCM frames");
        product.frame = axes;
        const auto type = field("TRAJ_TYPE");
        if (type != "CARTPV" && type != "CARTPVA") fail(2, "OCM requires CARTPV or CARTPVA");
        units("TRAJ_UNITS", type);
        if (field("INTERPOLATION", "HERMITE") != "HERMITE" ||
            field("INTERPOLATION_DEGREE", "3") != "3")
            fail(2, "OCM requires cubic Hermite interpolation");
        if (records.size() < 2) fail(2, "OCM requires at least two states per TRAJ");
        auto& segment = native.segments.emplace_back();
        segment.frame = axes;
        segment.profile = tr::Profile::cubic;
        segment.samples.reserve(records.size());
        for (auto row : records) {
            line = row.line;
            const auto t = ocm_epoch(*zero, row.take());
            if (!segment.samples.empty() && t <= segment.samples.back().epoch)
                fail(2, "OCM state epochs must increase strictly");
            CartesianState state{};
            for (auto& x : state.position_m)
                x = row.number(3);
            for (auto& x : state.velocity_mps)
                x = row.number(3);
            if (type == "CARTPVA")
                for (int i = 0; i < 3; ++i)
                    row.number(3);
            if (!row.rest.empty()) fail(2, "surplus OCM state columns");
            segment.samples.push_back({t, state});
        }
        const auto start = segment.samples.front().epoch, stop = segment.samples.back().epoch;
        if (first && start < *first) fail(2, "OCM state precedes START_TIME");
        if (last && stop > *last) fail(2, "OCM state follows STOP_TIME");
        segment.usable_start = fields.contains("USEABLE_START_TIME")
                                   ? ocm_epoch(*zero, field("USEABLE_START_TIME"))
                                   : start;
        segment.usable_stop = fields.contains("USEABLE_STOP_TIME")
                                  ? ocm_epoch(*zero, field("USEABLE_STOP_TIME"))
                                  : stop;
        if (*segment.usable_start < start || *segment.usable_stop > stop ||
            *segment.usable_start >= *segment.usable_stop ||
            (native.segments.size() > 1 && *segment.usable_start < product.last))
            fail(2, "invalid or overlapping OCM usable limits");
        if (native.segments.size() == 1) product.first = *segment.usable_start;
        product.last = *segment.usable_stop;
    }

    /// @brief Pair each covariance section and epoch with its source state in file order.
    void covariance() {
        if (covariance_count >= native.segments.size()) fail(2, "OCM COV without a matching TRAJ");
        auto& segment = native.segments[covariance_count++];
        const auto type = field("COV_TYPE");
        if (type != "CARTP" && type != "CARTPV") fail(2, "OCM requires CARTP or CARTPV covariance");
        if (field("COV_ORDERING") != "LTM") fail(2, "OCM requires COV_ORDERING = LTM");
        units("COV_UNITS", type);
        const auto axes = field("COV_REF_FRAME");
        const bool local = axes == "TNW_INERTIAL" || axes == "RSW_INERTIAL";
        if (!local && axes != (product.frame == ReferenceFrame::gcrf ? "GCRF" : "EME2000"))
            fail(2, "unsupported or inconsistent COV_REF_FRAME");
        if (records.size() != segment.samples.size())
            fail(2, "OCM covariance and state epoch counts differ");
        segment.covariances.reserve(records.size());
        const int size = type == "CARTP" ? 3 : 6;
        for (auto row : records) {
            line = row.line;
            const auto t = ocm_epoch(*zero, row.take());
            const auto& sample = segment.samples[segment.covariances.size()];
            if (t != sample.epoch) fail(2, "OCM covariance epoch differs from state epoch");
            Covariance6 matrix{};
            for (int i = 0; i < size; ++i)
                for (int j = 0; j <= i; ++j)
                    matrix[i][j] = matrix[j][i] = row.number(6);
            if (!row.rest.empty()) fail(2, "surplus OCM covariance columns");
            if (local) matrix = inertial(matrix, sample.state, axes == "TNW_INERTIAL");
            segment.covariances.push_back({t, segment.frame, matrix});
        }
    }

    /// @brief Drop only redundant padding that overlaps the next block.
    /// @details The original samples bracketing each usable interval must survive. A shared
    /// epoch keeps both one-sided limits without presuming continuous estimation history.
    void joins() {
        for (std::size_t i = 1; i < native.segments.size(); ++i) {
            auto& left = native.segments[i - 1];
            auto& right = native.segments[i];
            if (left.samples.back().epoch < right.samples.front().epoch) continue;
            while (left.samples[left.samples.size() - 2].epoch >= *left.usable_stop) {
                left.samples.pop_back();
                if (!left.covariances.empty()) left.covariances.pop_back();
            }
            const auto next = std::ranges::upper_bound(right.samples, *right.usable_start, {},
                                                       &tr::NativeSample::epoch);
            const auto excess = next - right.samples.begin() - 1;
            right.samples.erase(right.samples.begin(), right.samples.begin() + excess);
            if (!right.covariances.empty())
                right.covariances.erase(right.covariances.begin(),
                                        right.covariances.begin() + excess);
            const auto join = right.samples.front().epoch;
            if (left.samples.back().epoch > join) fail(2, "overlapping OCM interpolation supports");
            if (left.samples.back().epoch == join)
                product.boundaries.push_back(
                    {join, tr::BoundaryKind::estimate_reset, product.frame});
        }
    }

    /// @brief Process a completed metadata or data section.
    /// @param section Name without the START or STOP suffix.
    void finish(Text section) {
        if (section == "META") {
            if (field("TIME_SYSTEM") != "UTC") fail(2, "OCM requires TIME_SYSTEM = UTC");
            zero = absolute_utc(field("EPOCH_TZERO"));
            product.id = native.object_id = field("OBJECT_DESIGNATOR");
            if (fields.contains("START_TIME")) first = ocm_epoch(*zero, field("START_TIME"));
            if (fields.contains("STOP_TIME")) last = ocm_epoch(*zero, field("STOP_TIME"));
        } else if (section == "TRAJ") {
            trajectory();
        } else if (section == "COV") {
            covariance();
        } else if (section == "OD") {
            if (product.od_epoch) fail(2, "duplicate OCM OD_EPOCH");
            product.od_epoch = ocm_epoch(*zero, field("OD_EPOCH"));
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
                        fail(2, "expected OCM 3.0 META_START");
                    if (fields.contains("CREATION_DATE"))
                        native.created = absolute_utc(field("CREATION_DATE"));
                    native.producer = field("ORIGINATOR", "");
                    fields.clear();
                } else if (!section.empty() || name == "META") {
                    fail(2, "unexpected OCM section after " + std::string(section));
                } else if (name != "TRAJ" && name != "COV" && name != "OD" && name != "MAN" &&
                           name != "PHYS" && name != "PERT" && name != "USER") {
                    fail(2, "unsupported OCM section " + std::string(name));
                }
                section = name;
            } else if (equal == Text::npos && text.ends_with("_STOP")) {
                if (section.empty() || section == "HEADER" ||
                    section != text.substr(0, text.size() - 5))
                    fail(2, "unmatched OCM " + std::string(text));
                finish(section);
                section = {};
            } else if (section.empty()) {
                fail(2, "unexpected content outside OCM section");
            } else if (section == "MAN" || section == "PHYS" || section == "PERT" ||
                       section == "USER") {
                continue;
            } else if (equal != Text::npos) {
                const auto key = trim(text.substr(0, equal)), value = trim(text.substr(equal + 1));
                if (key.empty() || value.empty() || !records.empty())
                    fail(2, "invalid OCM metadata");
                if (!fields.emplace(key, value).second)
                    fail(2, "duplicate OCM " + std::string(key));
            } else if (section == "TRAJ" || section == "COV") {
                records.push_back({text, line});
            } else {
                fail(2, "expected OCM keyword and value");
            }
        }
        if (!section.empty()) fail(2, "incomplete OCM " + std::string(section));
        if (native.segments.empty()) fail(2, "missing OCM TRAJ");
        if (covariance_count && covariance_count != native.segments.size())
            fail(2, "OCM requires one COV for each TRAJ when covariance is supplied");
        joins();
    }
};
} // namespace

Product read_ocm(std::string_view contents) {
    Reader reader;
    try {
        reader.parse(contents);
    } catch (const Diagnostic& d) {
        fail(d.code, std::to_string(reader.line) + " " + d.message);
    }
    reader.product.ocm = true;
    return std::move(reader.product);
}
} // namespace conjkit::case_io::pair
