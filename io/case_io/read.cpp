/**
 * @file read.cpp
 * @brief Validate the v1 host case grammar and bind each referenced product exactly once.
 * @author Watson
 */
#include <conjkit/case_io.hpp>
#include "contracts.hpp"
#include <yaml-cpp/eventhandler.h>
#include <yaml-cpp/parser.h>
#include <yaml-cpp/exceptions.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <set>
#include <sstream>

namespace conjkit::case_io {
namespace {
using namespace std::chrono;
using Text = std::string_view;      ///< Non-owning field slice.
using Path = std::filesystem::path; ///< Host case or input path.
using Mark = YAML::Mark;            ///< YAML document location.

/// @brief Keep the source path, line and column through all semantic checks.
/// @param path Document and logical field.
/// @param mark Parser location.
/// @param why Machine-readable reason and optional detail.
/// @param code Command exit class.
/// @throws Diagnostic The first input fault.
[[noreturn]] void error(const std::string& path, Mark mark, Text why, int code = 2) {
    throw Diagnostic{code, path + ":" + std::to_string(mark.line + 1) + ":" +
                               std::to_string(mark.column + 1) + " " + std::string(why)};
}

/// @brief Recognize an unquoted decimal token without converting it or rejecting IDs like E1.
/// @param magnitude Scalar with at most one leading sign removed.
/// @return True for a complete decimal literal, including a fractional or exponential form.
bool decimal(Text magnitude) {
    auto digits = [&] {
        const auto n = magnitude.find_first_not_of("0123456789");
        const bool any = n != 0 && !magnitude.empty();
        magnitude.remove_prefix(std::min(n, magnitude.size()));
        return any;
    };
    bool mantissa = digits();
    if (magnitude.starts_with('.')) {
        magnitude.remove_prefix(1);
        mantissa = digits() || mantissa;
    }
    if (!mantissa) return false;
    if (magnitude.starts_with('e') || magnitude.starts_with('E')) {
        magnitude.remove_prefix(1);
        if (magnitude.starts_with('+') || magnitude.starts_with('-')) magnitude.remove_prefix(1);
        if (!digits()) return false;
    }
    return magnitude.empty();
}

/// @brief Typed parser node. Keep quoted scalars distinct from plain numerals and booleans.
struct Field {
    /// @brief Supported input forms.
    enum class Form {
        plain,  ///< Plain scalar.
        quoted, ///< Explicit string.
        object, ///< Mapping.
        array   ///< Ordered list.
    };
    Form type{};         ///< Original scalar style or collection.
    Mark mark{};         ///< Position of the field.
    std::string path{};  ///< Original path and logical index.
    std::string value{}; ///< Exact decoded scalar.
    std::map<std::string, std::size_t, std::less<>> keys{}; ///< Unique properties.
    std::vector<Field> items{};                             ///< Children in input order.

    /// @brief Fail at the current value.
    /// @param why Stable reason identifier.
    /// @param code Invalid request or missing authentication.
    [[noreturn]] void fail(Text why, int code = 2) const { error(path, mark, why, code); }
    /// @brief Resolve a required child without inserting missing fields.
    /// @param key Field name.
    /// @return Owned child.
    const Field& operator[](Text key) const {
        const auto it = keys.find(key);
        if (it == keys.end()) error(path + "." + std::string(key), mark, "missing_field");
        return items[it->second];
    }
    /// @brief Require a closed mapping.
    /// @param names Exact allowlist, including optional fields.
    void object(std::initializer_list<Text> names) const {
        if (type != Form::object) fail("expected_mapping");
        for (const auto& [name, i] : keys)
            if (std::ranges::find(names, name) == names.end()) items[i].fail("unknown_field");
    }
    /// @brief Access a typed list with optional exact dimension.
    /// @param size Allowed length or zero for variable size.
    /// @return Elements in declaration order.
    const std::vector<Field>& list(std::size_t size = 0) const {
        if (type != Form::array || (size && items.size() != size)) fail("invalid_dimension");
        return items;
    }
    /// @return Original string without implicit scalar conversions.
    const std::string& text() const {
        if ((type != Form::plain && type != Form::quoted) ||
            value.find_first_not_of(" \r\n\t") == Text::npos ||
            value.find('\0') != std::string::npos)
            fail("expected_string");
        if (type == Form::plain) {
            const auto magnitude =
                Text{value}.substr(value.starts_with('-') || value.starts_with('+'));
            if (value == "true" || value == "True" || value == "TRUE" || value == "false" ||
                value == "False" || value == "FALSE" || magnitude == ".inf" ||
                magnitude == ".Inf" || magnitude == ".INF" || magnitude == ".nan" ||
                magnitude == ".NaN" || magnitude == ".NAN" ||
                (magnitude.starts_with("0x") && magnitude.size() > 2 &&
                 magnitude.find_first_not_of("0123456789abcdefABCDEF", 2) == Text::npos) ||
                (magnitude.starts_with("0o") && magnitude.size() > 2 &&
                 magnitude.find_first_not_of("01234567", 2) == Text::npos) ||
                decimal(magnitude))
                fail("expected_string");
        }
        return value;
    }
    /// @brief Check an exact enum or schema tag.
    /// @param expected Required literal.
    void require(Text expected) const {
        if (text() != expected) fail("unsupported_value");
    }
    /// @return Explicit lowercase, unquoted boolean.
    bool flag() const {
        if (type != Form::plain || (value != "true" && value != "false")) fail("expected_boolean");
        return value == "true";
    }
    /// @brief Parse a decimal integer without signs, bases, separators or wraparound.
    /// @param low Inclusive lower bound.
    /// @param high Inclusive upper bound.
    /// @return Exact unsigned value.
    std::uint64_t integer(std::uint64_t low = 1, std::uint64_t high = UINT64_MAX) const {
        std::uint64_t n{};
        const auto end = value.data() + value.size();
        const auto [last, ec] = std::from_chars(value.data(), end, n);
        if (type != Form::plain || ec != std::errc{} || last != end || n < low || n > high ||
            (value.size() > 1 && value.front() == '0'))
            fail("invalid_integer");
        return n;
    }
    /// @brief Convert finite decimal input under a fixed locale.
    /// @param positive Require a strictly positive value.
    /// @return SI scalar or dimensionless option.
    double real(bool positive = false) const {
        if (type != Form::plain || value.empty() || value.size() > 128 ||
            value.find_first_not_of("0123456789eE+-.") != std::string::npos)
            fail("invalid_number");
        auto digits = Text{value}.substr(0, value.find_first_of("eE"));
        if (digits.starts_with('-')) digits.remove_prefix(1);
        if (digits.empty() || digits.starts_with('+') || digits.starts_with('.') ||
            digits.ends_with('.') ||
            (digits.size() > 1 && digits.front() == '0' && digits[1] != '.'))
            fail("invalid_number");
        std::istringstream in(value);
        in.imbue(std::locale::classic());
        double x{};
        if (!(in >> x) || !in.eof() || !std::isfinite(x) || (positive && x <= 0.) ||
            (x == 0. && digits.find_first_of("123456789") != Text::npos))
            fail("invalid_number");
        return x;
    }
};

/// @brief Consume parser events directly so duplicate keys and aliases cannot be resolved away.
struct Document final : YAML::EventHandler {
    std::string file;                     ///< Display name for diagnostics.
    Field root{};                         ///< Single root.
    std::vector<Field*> stack{};          ///< Only open collections.
    std::optional<std::string> pending{}; ///< Name of the next mapping value.
    /// @brief Parse exactly one document.
    /// @param name File path for diagnostics.
    /// @param raw Frozen bytes.
    Document(std::string name, const std::string& raw) : file(std::move(name)) {
        try {
            std::istringstream stream(raw);
            YAML::Parser parser(stream);
            if (!parser.HandleNextDocument(*this)) error(file, {}, "empty_document");
            if (parser.HandleNextDocument(*this)) error(file, {}, "multiple_documents");
        } catch (const YAML::Exception& e) {
            error(file, e.mark, "yaml_syntax " + e.msg);
        }
    }
    /// @brief Insert one field, preserving its logical source path.
    /// @param mark Location of the node.
    /// @param tag Non-specific YAML tag.
    /// @param type Input form.
    /// @return Mutable entry under construction.
    Field& add(Mark mark, Text tag, Field::Form type) {
        if (tag != "?" && tag != "!") error(file, mark, "unsupported_tag");
        if (stack.size() > 64) error(file, mark, "excessive_depth");
        Field* entry = &root;
        std::string path = file;
        if (!stack.empty()) {
            auto& parent = *stack.back();
            path = parent.path;
            if (parent.type == Field::Form::object) {
                if (!pending) error(path, mark, "invalid_mapping_key");
                path += "." + *pending;
                parent.keys.emplace(*pending, parent.items.size());
                pending.reset();
            } else
                path += "[" + std::to_string(parent.items.size()) + "]";
            entry = &parent.items.emplace_back();
        }
        entry->path = std::move(path);
        entry->mark = mark;
        entry->type = type;
        return *entry;
    }
    /// @brief Reject multiple documents before appending any later nodes.
    /// @param m Original document position.
    void OnDocumentStart(const Mark& m) override {
        if (!root.path.empty()) error(file, m, "multiple_documents");
    }
    /// @brief yaml-cpp has already balanced the document.
    void OnDocumentEnd() override {}
    /// @brief Missing data uses an omitted optional property.
    /// @param m Original document position.
    void OnNull(const Mark& m, YAML::anchor_t) override { error(file, m, "unexpected_null"); }
    /// @brief Forbid indirection in an authenticated case.
    /// @param m Original document position.
    void OnAlias(const Mark& m, YAML::anchor_t) override { error(file, m, "unsupported_alias"); }
    /// @brief Reject anchor declaration even when it is never used.
    /// @param m Original document position.
    void OnAnchor(const Mark& m, const std::string&) override {
        error(file, m, "unsupported_anchor");
    }
    /// @brief Check each key before accepting a mapped value.
    /// @param m Original document position.
    /// @param tag Node type marker.
    /// @param value Decoded key or value.
    void OnScalar(const Mark& m, const std::string& tag, YAML::anchor_t,
                  const std::string& value) override {
        if (!stack.empty() && stack.back()->type == Field::Form::object && !pending) {
            const auto& parent = *stack.back();
            if (value.empty() || value == "<<" || (tag != "?" && tag != "!"))
                error(parent.path, m, "invalid_mapping_key");
            if (parent.keys.contains(value)) error(parent.path + "." + value, m, "duplicate_key");
            pending = value;
        } else
            add(m, tag, tag == "!" ? Field::Form::quoted : Field::Form::plain).value = value;
    }
    /// @brief Begin an ordered list.
    /// @param m Original document position.
    /// @param tag Node type marker.
    void OnSequenceStart(const Mark& m, const std::string& tag, YAML::anchor_t,
                         YAML::EmitterStyle::value) override {
        stack.push_back(&add(m, tag, Field::Form::array));
    }
    /// @brief Finish the current list.
    void OnSequenceEnd() override { stack.pop_back(); }
    /// @brief Begin a unique-key object.
    /// @param m Original document position.
    /// @param tag Node type marker.
    void OnMapStart(const Mark& m, const std::string& tag, YAML::anchor_t,
                    YAML::EmitterStyle::value) override {
        stack.push_back(&add(m, tag, Field::Form::object));
    }
    /// @brief Finish the current object.
    void OnMapEnd() override { stack.pop_back(); }
};

/// @brief Read a source once in binary mode, including any final newline.
/// @param path Resolved path.
/// @return Exact source contents.
std::string bytes(const Path& path) {
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    const auto size = input.tellg();
    if (!input || size < 0) error(path.string(), {}, "unavailable_input", 3);
    std::string raw(static_cast<std::size_t>(size), '\0');
    if (!input.seekg(0).read(raw.data(), size)) error(path.string(), {}, "unreadable_input", 3);
    return raw;
}

/// @brief Resolve only declared, digest-bound case-relative inputs.
struct Files {
    Path base;                             ///< Directory containing the YAML case.
    const Field& pins;                     ///< Expected input SHA-256 by case-relative path.
    Case& result;                          ///< Owning output.
    std::map<std::string, Field> loaded{}; ///< Immutable parsed trees for shared file references.
    /// @brief Validate the raw bytes before decoding. Cache by exact reference.
    /// @param path String field containing the relative file name.
    /// @return Root of the requested input.
    const Field& load(const Field& path) {
        const auto& name = path.text();
        if (!pins.keys.contains(name)) path.fail("missing_digest " + name, 3);
        if (auto it = loaded.find(name); it != loaded.end()) return it->second;
        const Path relative{name};
        if (relative.is_absolute() || relative.lexically_normal() != relative)
            path.fail("invalid_path");
        const auto absolute = base / relative;
        const auto raw = bytes(absolute);
        const auto hash = digest::sha256(raw);
        if (digest::hex(hash) != pins[name].text()) path.fail("digest_mismatch " + name, 3);
        result.inputs.emplace(name, hash);
        if (path.path.ends_with(".policy")) result.policy_json = raw;
        return loaded.emplace(name, Document(absolute.string(), raw).root).first->second;
    }
};

/// @brief Decode a supported Gregorian UTC day under the calendar profile.
/// @param field Ten-character ISO date.
/// @return Validated day.
year_month_day date(const Field& field) {
    const auto& s = field.text();
    if (s.size() != 10 || s[4] != '-' || s[7] != '-') field.fail("invalid_date");
    const auto part = [&](std::size_t offset, int width) {
        unsigned n{};
        const auto* end = s.data() + offset + width;
        auto [last, ec] = std::from_chars(s.data() + offset, end, n);
        if (ec != std::errc{} || last != end) field.fail("invalid_date");
        return n;
    };
    const year_month_day day{year{int(part(0, 4))}, month{part(5, 2)},
                             std::chrono::day{part(8, 2)}};
    if (!day.ok()) field.fail("invalid_date");
    return day;
}

/// @brief Parse a UTC instant using the pinned schedule with no implicit machine timezone.
/// @param f ISO timestamp.
/// @param table Caller-pinned UTC history.
/// @return Valid timestamp label.
io::Utc utc(const Field& f, io::OffsetTable table) {
    const auto& s = f.text();
    if (s.size() < 20 || s[10] != 'T' || s.back() != 'Z') f.fail("invalid_utc");
    auto label = io::parse_utc_label(s, table);
    if (!label) f.fail("invalid_utc");
    return *label;
}
/// @brief Resolve a checked timestamp.
/// @param f UTC field.
/// @param table Pinned conversion table.
/// @return TAI nanoseconds.
Instant at(const Field& f, io::OffsetTable table) {
    const auto t = io::resolve(utc(f, table), table);
    if (!t) f.fail("invalid_utc");
    return *t;
}

/// @brief Verify common source metadata and populate a decoded trajectory when supplied.
/// @param[in,out] files Input identities and their frozen availability records.
/// @param path Original authenticated file reference.
/// @param kind Role of this source in the campaign.
/// @param src Parsed source document.
/// @param c Resolved campaign clocks.
/// @param oem Optional destination for an OEM header.
/// @return Original creation, receipt and exclusive expiry.
const ArchiveClock& archive(Files& files, const Field& path, Text kind, const Field& src,
                            const study::Campaign& c, io::Oem* oem = nullptr) {
    const io::OffsetTable table{c.offsets, c.offsets_end};
    const auto creation = utc(src["created_utc"], table);
    const auto created = io::resolve(creation, table).value();
    const auto received = at(src["received_utc"], table);
    const auto expiry = at(src["expires_utc"], table);
    const auto& producer = src["producer"].text();
    if (!src["trusted_receipt"].flag()) src["trusted_receipt"].fail("untrusted_receipt", 3);
    if (created > received || received > c.cutoff) src["received_utc"].fail("invalid_clock");
    if (expiry <= c.cutoff) src["expires_utc"].fail("expired_input");
    if (oem) oem->header = {creation, producer, {}, {}};
    auto [it, inserted] =
        files.result.clocks.try_emplace(path.text(), std::string(kind), created, received, expiry);
    if (!inserted && it->second.kind != kind) path.fail("conflicting_archive_role", 3);
    return it->second;
}

/// @brief Decode one Cartesian vector or symmetric covariance row.
/// @tparam N Exact dimension.
/// @param f Numeric sequence.
/// @return SI components in source order.
template <std::size_t N> std::array<double, N> vector(const Field& f) {
    std::array<double, N> values{};
    const auto& items = f.list(N);
    for (std::size_t i = 0; i < N; ++i)
        values[i] = items[i].real();
    return values;
}

/// @brief Validate symmetric positive semidefinite covariance, including zero velocity blocks.
/// @param field Input matrix in Cartesian SI units.
/// @return Unchanged covariance.
io::Matrix6 covariance(const Field& field) {
    io::Matrix6 matrix{};
    const auto& rows = field.list(6);
    for (std::size_t i = 0; i < 6; ++i) {
        matrix[i] = vector<6>(rows[i]);
        for (std::size_t j = 0; j < i; ++j)
            if (matrix[i][j] != matrix[j][i]) field.fail("asymmetric_covariance");
    }
    auto residual = matrix;
    for (std::size_t k = 0; k < 6; ++k) {
        const double pivot = residual[k][k];
        if (!std::isfinite(pivot) || pivot < 0.) field.fail("invalid_covariance");
        for (std::size_t i = k + 1; i < 6; ++i) {
            if (!pivot && residual[i][k]) field.fail("invalid_covariance");
            if (pivot)
                for (std::size_t j = k + 1; j <= i; ++j)
                    residual[i][j] -= (residual[i][k] / pivot) * residual[j][k];
        }
    }
    return matrix;
}

/// @brief Decode common inertial axes with no inferred rotation.
/// @param field Frame label.
/// @return Typed inertial axes.
io::Frame frame(const Field& field) {
    if (field.text() == "GCRF") return io::Frame::gcrf;
    field.require("EME2000");
    return io::Frame::eme2000;
}

/// @brief Decode one authenticated SI product. Missing covariance remains missing.
/// @param files Case-relative archive.
/// @param path Authenticated product path.
/// @param c Frozen TAI domain.
/// @param name Catalog object.
/// @param id Catalog key.
/// @return Product owning all source knots and uncertainty declarations.
study::Product product(Files& files, const Field& path, const study::Campaign& c, Text name,
                       std::uint64_t id) {
    const auto& src = files.load(path);
    src.object({"schema",        "producer",     "created_utc",  "received_utc", "trusted_receipt",
                "expires_utc",   "source",       "object",       "revision",     "frame",
                "interpolation", "degree",       "units",        "support_utc",  "samples",
                "error",         "conditioning", "marginalized", "perturbed",    "canceled"});
    src["schema"].require("conjkit.product/v1");
    src["source"].require("synthetic");
    src["object"].require(name);
    src["units"].require("SI");
    io::Oem oem{};
    const auto& clock = archive(files, path, "product", src, c, &oem);
    study::ProductMetadata p;
    p.created = clock.created;
    p.received = clock.received;
    p.expires = clock.expires;
    p.trusted = true;
    p.id = id;
    p.source = files.result.inputs.at(path.text());
    p.revision = src["revision"].integer();
    oem.object_id = name;
    p.canceled = src["canceled"].flag();
    if (p.canceled) src["canceled"].fail("inactive_revision", 3);
    p.conditioning = src["conditioning"].text();
    std::set<std::string> owners;
    const auto components = [&](Text key, auto& target) {
        for (const auto& item : src[key].list()) {
            if (!owners.insert(item.text()).second) item.fail("duplicate_uncertainty");
            target.push_back(item.text());
        }
    };
    components("marginalized", p.marginalized);
    components("perturbed", p.perturbed);
    const auto& error = src["error"];
    error.object({"position_m", "derivative_m"});
    const auto position = error["position_m"].real(), derivative = error["derivative_m"].real();
    if (position < 0. || derivative < 0.) error.fail("invalid_error_bound");
    p.error = schedule::ErrorBounds{position, derivative};
    io::Segment s{};
    s.frame = frame(src["frame"]);
    if (s.frame != c.window.frame) src["frame"].fail("frame_mismatch");
    s.interpolation = src["interpolation"].text();
    s.degree = src["degree"].integer(1, 3);
    if (!((*s.interpolation == "HERMITE" && *s.degree == 3) ||
          (*s.interpolation == "LINEAR" && *s.degree == 1)))
        src["degree"].fail("unsupported_interpolation");
    const io::OffsetTable table{c.offsets, c.offsets_end};
    const auto& window = src["support_utc"].list(2);
    const auto begin = utc(window[0], table);
    const auto end = utc(window[1], table);
    s.start = begin;
    bool missing = false;
    std::size_t samples = 0;
    for (const auto& row : src["samples"].list()) {
        row.object({"utc", "position_m", "velocity_m_s", "covariance_si"});
        const auto t = utc(row["utc"], table);
        if (!s.samples.empty() && t <= s.samples.back().epoch) row["utc"].fail("unordered_knot");
        if (!samples && t != begin) row["utc"].fail("invalid_support");
        if (row.keys.contains("covariance_si")) {
            if (missing) {
                // A later covariance cannot bridge an explicitly omitted sample.
                // Both neighboring state stencils keep their exact original endpoints.
                s.stop = s.samples.back().epoch;
                io::Segment next{};
                next.frame = s.frame;
                next.interpolation = s.interpolation;
                next.degree = s.degree;
                next.start = s.stop;
                next.samples.push_back(s.samples.back());
                p.boundaries.push_back({io::resolve(s.stop, table).value(),
                                        trajectory::BoundaryKind::smooth, s.frame});
                oem.segments.push_back(std::move(s));
                s = std::move(next);
                missing = false;
            }
            s.covariances.push_back({t, s.frame, covariance(row["covariance_si"])});
        } else if (!s.covariances.empty())
            missing = true;
        s.samples.push_back({t, {vector<3>(row["position_m"]), vector<3>(row["velocity_m_s"])}});
        ++samples;
    }
    if (samples < 2 || end != s.samples.back().epoch) src["samples"].fail("invalid_support");
    s.stop = end;
    oem.segments.push_back(std::move(s));
    study::PreparationIssue issue;
    auto result = study::Product::from_oem(std::move(p), std::move(oem), &issue);
    if (!result)
        src.fail("invalid_product " + std::string(study::error_name(result.error())) +
                     " input=" + std::string(issue.input),
                 result.error() == study::Error::unavailable_revision ? 3 : 2);
    return std::move(*result);
}

/// @brief Validate a supplied research policy without treating it as operational evidence.
/// @param p Authenticated policy document.
void policy(const Field& p) {
    p.object({"schema", "mode", "cuts", "directions"});
    p["schema"].require("conjkit.policy/v1");
    p["mode"].require("diagnostic");
    std::set<double> cuts;
    for (const auto& x : p["cuts"].list()) {
        const auto t = x.real(true);
        if (t > 1. || !cuts.insert(t).second) x.fail("invalid_cut");
    }
    if (cuts.empty()) p["cuts"].fail("missing_cut");
    const auto& directions = p["directions"].list(2);
    directions[0].require("planning");
    directions[1].require("post");
}

/// @brief Resolve the common time system before any other product clocks.
/// @param root Complete case.
/// @param[in,out] files Authenticated time file and frozen availability roster.
/// @param[out] c Owning campaign.
void domain(const Field& root, Files& files, study::Campaign& c) {
    const auto& offsets = files.load(root["time_offsets"]);
    offsets.object({"schema", "producer", "created_utc", "received_utc", "trusted_receipt",
                    "expires_utc", "changes", "end"});
    offsets["schema"].require("conjkit.offsets/v1");
    c.offsets_end = date(offsets["end"]);
    for (const auto& row : offsets["changes"].list()) {
        row.object({"effective", "tai_minus_utc_s"});
        c.offsets.push_back(
            {date(row["effective"]), seconds(row["tai_minus_utc_s"].integer(0, 86400))});
    }
    const io::OffsetTable table{c.offsets, c.offsets_end};
    c.cutoff = at(root["cutoff_utc"], table);
    archive(files, root["time_offsets"], "offsets", offsets, c);
    const auto& window = root["window_utc"].list(2);
    c.window.begin = at(window[0], table);
    c.window.end = at(window[1], table);
    if (c.window.begin >= c.window.end) root["window_utc"].fail("invalid_window");
    const auto& m = root["model"];
    m.object({"frame", "physical_radius_m", "geometry", "dependence", "max_spacing_ns",
              "max_intervals", "max_pairs", "refinement"});
    c.window.frame = frame(m["frame"]);
    c.window.max_spacing = nanoseconds{m["max_spacing_ns"].integer(1, INT64_MAX)};
    c.window.max_intervals = m["max_intervals"].integer();
    if (m.keys.contains("max_pairs")) c.max_pairs = m["max_pairs"].integer();
    c.radius_m = m["physical_radius_m"].real(true);
    const auto& geometry = m["geometry"];
    geometry.object({"shape", "radius_m"});
    geometry["shape"].require("sphere");
    c.screen_m = geometry["radius_m"].real(true);
    if (c.screen_m < c.radius_m) geometry["radius_m"].fail("undersized_screen");
    const auto& limits = m["refinement"];
    limits.object({"time_tolerance_s", "max_depth", "max_nodes"});
    c.refinement = {limits["time_tolerance_s"].real(true),
                    unsigned(limits["max_depth"].integer(0, screen::max_refinement_depth)),
                    limits["max_nodes"].integer()};
    const auto& dependence = m["dependence"];
    if (dependence.text() == "independent")
        c.dependence = study::Dependence::independent;
    else {
        dependence.require("correlated");
        c.dependence = study::Dependence::correlated;
    }
}

/// @brief Decode a lowercase immutable identity, preserving leading zeros.
/// @param field Pinned source or expected history.
/// @return All 32 bytes in network order.
digest::Hash fingerprint(const Field& field) {
    const auto& value = field.text();
    digest::Hash out{};
    if (value.size() != 2 * out.size() || value.find_first_not_of("0123456789abcdef") != Text::npos)
        field.fail("invalid_digest");
    for (std::size_t i = 0; i < out.size(); ++i) {
        const auto* start = value.data() + 2 * i;
        std::from_chars(start, start + 2, out[i], 16);
    }
    return out;
}

/// @brief Resolve role tags without aliases or inference from a scenario name.
/// @param field Scenario or independently mandated role.
/// @return Exact native role.
study::Role scenario_role(const Field& field) {
    if (field.text() == "nominal") return study::Role::nominal;
    if (field.text() == "candidate") return study::Role::candidate;
    if (field.text() == "dispersion") return study::Role::dispersion;
    field.require("reconstruction");
    return study::Role::reconstruction;
}

/// @brief Import independent expectations without constructing them from the supplied scenarios.
/// @param path Pinned roster path.
/// @param[in,out] files Immutable source collection.
/// @param c Campaign clock and offsets.
/// @return Complete set of required products, roles and histories.
study::ExecutionRoster executions(const Field& path, Files& files, const study::Campaign& c) {
    const auto& src = files.load(path);
    src.object({"schema", "producer", "created_utc", "received_utc", "expires_utc",
                "trusted_receipt", "protected_id", "window_utc", "cutoff_utc", "cases"});
    src["schema"].require("conjkit.executions/v1");
    archive(files, path, "roster", src, c);
    const io::OffsetTable table{c.offsets, c.offsets_end};
    const auto& window = src["window_utc"].list(2);
    study::ExecutionRoster expected{src["protected_id"].integer(), at(src["cutoff_utc"], table),
                                    at(window[0], table), at(window[1], table)};
    for (const auto& row : src["cases"].list()) {
        row.object({"id", "parent", "role", "history", "products"});
        auto& item = expected.cases.emplace_back();
        item.id = row["id"].text();
        item.role = scenario_role(row["role"]);
        if (row.keys.contains("parent")) item.parent = row["parent"].text();
        item.maneuver_history = fingerprint(row["history"]);
        for (const auto& product : row["products"].list()) {
            product.object({"id", "revision", "source"});
            item.products.push_back({product["id"].integer(), product["revision"].integer(),
                                     fingerprint(product["source"])});
        }
    }
    return expected;
}

/// @brief Join a command history to its archived measurement and original plan.
/// @param history Executed command record.
/// @param clocks Availability of the command record.
/// @param[in,out] files Authenticated input collection.
/// @param c Campaign containing the planned parent.
/// @param id Actual maneuvering object.
/// @return Evidence for an already reconstructed trajectory, with no second impulse.
study::Execution measurement(const Field& history, const ArchiveClock& clocks, Files& files,
                             const study::Campaign& c, std::uint64_t id) {
    const auto& path = history["measurement"];
    const auto& observed = files.load(path);
    observed.object({"schema", "producer", "created_utc", "received_utc", "trusted_receipt",
                     "expires_utc", "object", "command_id", "plan_sha256", "epoch_utc"});
    observed["schema"].require("conjkit.execution/v1");
    const auto& measured = archive(files, path, "measurement", observed, c);
    const io::OffsetTable table{c.offsets, c.offsets_end};
    auto epoch = at(observed["epoch_utc"], table);
    auto command = observed["command_id"].integer();
    auto plan = fingerprint(observed["plan_sha256"]);
    if (epoch != at(history["epoch_utc"], table) || epoch > clocks.created ||
        command != history["command_id"].integer() || plan != fingerprint(history["plan_sha256"]) ||
        observed["object"].text() != history["object"].text())
        observed.fail("command_mismatch");
    return {id,
            command,
            epoch,
            measured.created,
            measured.received,
            measured.expires,
            plan,
            files.result.inputs.at(path.text()),
            true};
}

/// @brief Form a deterministic sparse overlay with a verified pre-window history.
/// @param root Validated root mapping.
/// @param files Immutable file collection.
/// @return Owned product snapshot and scenario relationships.
study::Campaign campaign(const Field& root, Files& files) {
    study::Campaign c;
    if (root["mode"].text() == "post_execution")
        c.workflow = study::Workflow::post_execution;
    else if (root["mode"].text() == "historical_replay")
        c.workflow = study::Workflow::historical_replay;
    else
        root["mode"].require("pre_execution");
    root["pairs"].require("affected_by_scenario");
    domain(root, files, c);
    const auto& catalog = files.load(root["snapshot"]);
    catalog.object({"schema", "producer", "created_utc", "received_utc", "trusted_receipt",
                    "expires_utc", "source", "protected", "objects"});
    catalog["schema"].require("conjkit.catalog/v1");
    catalog["source"].require("synthetic");
    archive(files, root["snapshot"], "catalog", catalog, c);
    std::map<std::string, std::size_t> roster;
    std::set<std::uint64_t> ids;
    for (const auto& row : catalog["objects"].list()) {
        row.object({"name", "id", "product", "revision"});
        const auto& name = row["name"].text();
        const auto id = row["id"].integer();
        if (!ids.insert(id).second || !roster.emplace(name, c.catalog.size()).second)
            row.fail("duplicate_object");
        auto p = product(files, row["product"], c, name, id);
        if (p.revision != row["revision"].integer()) row["revision"].fail("revision_mismatch", 3);
        if (name == catalog["protected"].text()) c.protected_id = id;
        c.catalog.push_back(std::move(p));
    }
    if (!c.protected_id || c.catalog.size() < 2) catalog.fail("incomplete_catalog");
    std::set<std::string> names;
    for (const auto& scenario : root["scenarios"].list()) {
        scenario.object(
            {"id", "role", "parent", "overlay", "maneuver_history", "execution_uncertainty"});
        study::Scenario s;
        s.id = scenario["id"].text();
        if (!names.insert(s.id).second) scenario["id"].fail("duplicate_scenario");
        const auto& overlay = scenario["overlay"];
        if (overlay.type != Field::Form::object) overlay.fail("expected_mapping");
        if (c.scenarios.empty()) {
            scenario.object({"id", "role", "overlay"});
            scenario["role"].require("nominal");
            if (!overlay.items.empty()) overlay.fail("invalid_nominal");
        } else {
            s.role = scenario_role(scenario["role"]);
            if (s.role == study::Role::nominal) scenario.fail("invalid_lineage");
            s.parent = scenario["parent"].text();
            if (s.role == study::Role::candidate && s.parent != c.scenarios.front().id)
                scenario["parent"].fail("invalid_lineage");
            const auto& path = scenario["maneuver_history"];
            const auto& history = files.load(path);
            history.object({"schema", "producer", "created_utc", "received_utc", "trusted_receipt",
                            "expires_utc", "id", "parent", "object", "role", "applied", "epoch_utc",
                            "command_id", "measurement", "plan_sha256", "trial_id"});
            history["schema"].require("conjkit.maneuver/v1");
            history["id"].require(s.id);
            history["parent"].require(s.parent);
            const auto& uncertainty = scenario["execution_uncertainty"];
            if (s.role == study::Role::reconstruction) {
                history["role"].require("executed_pre_window");
                uncertainty.require("supplied_reconstruction");
            } else {
                for (const auto* key : {"command_id", "measurement", "plan_sha256"})
                    if (history.keys.contains(key)) history[key].fail("invalid_lineage");
                if (s.role == study::Role::dispersion) {
                    history["role"].require("modeled_dispersion");
                    uncertainty.require("stress_case");
                    history["trial_id"].integer();
                } else {
                    history["role"].require("modeled_pre_window");
                    uncertainty.require("deterministic_for_fixture");
                }
            }
            if (s.role != study::Role::dispersion && history.keys.contains("trial_id"))
                history["trial_id"].fail("invalid_lineage");
            const auto& clocks = archive(files, path, "maneuver", history, c);
            if (!history["applied"].flag() ||
                at(history["epoch_utc"], {c.offsets, c.offsets_end}) >= c.window.begin)
                history.fail("invalid_maneuver_history");
            s.maneuver_history = files.result.inputs.at(path.text());
            if (overlay.keys.empty() || !overlay.keys.contains(history["object"].text()))
                overlay.fail("invalid_overlay");
            if (s.role == study::Role::reconstruction) {
                const auto& name = history["object"].text();
                if (overlay.keys.size() != 1 || !roster.contains(name))
                    overlay.fail("invalid_overlay");
                s.execution = measurement(history, clocks, files, c, c.catalog[roster.at(name)].id);
            }
            for (const auto& [name, index] : overlay.keys) {
                if (!roster.contains(name)) overlay.items[index].fail("unknown_object");
                const auto& original = c.catalog[roster.at(name)];
                auto replacement = product(files, overlay.items[index], c, name, original.id);
                if (replacement.revision <= original.revision ||
                    replacement.created < original.created ||
                    replacement.created < clocks.created ||
                    replacement.received < original.received ||
                    replacement.received < clocks.received)
                    overlay.items[index].fail("invalid_lineage");
                s.overlay.push_back(std::move(replacement));
            }
        }
        c.scenarios.push_back(std::move(s));
    }
    if (c.scenarios.empty()) root["scenarios"].fail("missing_nominal");
    if (root.keys.contains("execution_roster"))
        c.required_executions = executions(root["execution_roster"], files, c);
    if (root.keys.contains("policy")) policy(files.load(root["policy"]));
    if (files.pins.keys.size() != files.result.inputs.size()) files.pins.fail("unused_digest");
    return c;
}

/// @brief Configure the supported sampled Cartesian entry integral.
/// @param options Exact host options, in SI units.
/// @return Native work limits including the count-only interpretation.
rates::Options integration(const Field& options) {
    options.object({"transport", "orbital", "probability", "max_step_s", "max_samples", "max_nodes",
                    "relative_tolerance", "absolute_tolerance", "max_refinements"});
    options["transport"].require("sampled");
    if (options["orbital"].flag()) options["orbital"].fail("unsupported_option");
    options["probability"].require("count_only");
    rates::Options controls{};
    controls.max_step_s = options["max_step_s"].real(true);
    controls.max_samples = options["max_samples"].integer();
    controls.max_nodes = options["max_nodes"].integer();
    if (options.keys.contains("relative_tolerance"))
        controls.relative_tolerance = options["relative_tolerance"].real(true);
    if (options.keys.contains("absolute_tolerance"))
        controls.absolute_tolerance = options["absolute_tolerance"].real();
    if (options.keys.contains("max_refinements"))
        controls.max_refinements =
            options["max_refinements"].integer(1, rates::Options::refinement_limit);
    if (!rates::valid(controls)) options.fail("invalid_options");
    return controls;
}

/// @brief Resolve only the settings authorized by the registry entry.
/// @param entry Exact method and revision.
/// @param o Typed mapping.
/// @return Option variant consumed by the native evaluator.
methods::Options plane_options(const methods::Entry& entry, const Field& o) {
    using enum methods::OptionKind;
    double floor = 0.;
    if (o.keys.contains("minimum_variance_m2")) {
        floor = o["minimum_variance_m2"].real();
        if (!pc::valid_floor(floor)) o["minimum_variance_m2"].fail("negative_variance");
    }
    switch (entry.options) {
    case sampling: {
        o.object({"seed", "trials", "confidence"});
        const auto level = o["confidence"].real(true);
        if (level >= 1.) o["confidence"].fail("invalid_confidence");
        return methods::SampleSettings{o["seed"].integer(0),
                                       o["trials"].integer(1, conjkit::sampling::max_shard_trials),
                                       level};
    }
    case principal: {
        o.object({"mode", "adaptive_fallback", "minimum_variance_m2"});
        pc::PrincipalOptions opts;
        opts.minimum_variance_m2 = floor;
        if (o.keys.contains("mode"))
            opts.mode = int(o["mode"].integer(pc::PrincipalOptions::min_disk_mode,
                                              pc::PrincipalOptions::max_mode));
        if (o.keys.contains("adaptive_fallback"))
            opts.adaptive_fallback = o["adaptive_fallback"].flag();
        return opts;
    }
    case elrod: {
        o.object({"order", "max_order", "minimum_variance_m2"});
        pc::ElrodOptions opts;
        opts.minimum_variance_m2 = floor;
        if (o.keys.contains("order"))
            opts.order =
                o["order"].integer(pc::ElrodOptions::lowest_order, pc::ElrodOptions::highest_order);
        if (o.keys.contains("max_order"))
            opts.max_order =
                o["max_order"].integer(opts.paired_order(), pc::ElrodOptions::highest_order);
        return opts;
    }
    case foster: {
        o.object({"zero_miss", "max_refinements", "relative_tolerance", "minimum_variance_m2"});
        methods::FosterSettings opts;
        opts.minimum_variance_m2 = floor;
        if (o.keys.contains("zero_miss")) {
            if (o["zero_miss"].text() == "plane_axes")
                opts.zero_miss = pc::ZeroMiss::plane_axes;
            else
                o["zero_miss"].require("reject_square");
        }
        if (o.keys.contains("max_refinements"))
            opts.max_refinements =
                o["max_refinements"].integer(1, pc::FosterOptions::refinement_limit);
        if (o.keys.contains("relative_tolerance"))
            opts.relative_tolerance = o["relative_tolerance"].real(true);
        if (!pc::FosterOptions::valid_tolerance(opts.relative_tolerance))
            o["relative_tolerance"].fail("invalid_tolerance");
        return opts;
    }
    default:
        o.object({});
        return {};
    }
}

/// @brief Resolve case-sensitive method names and optional revisions before dispatch.
/// @param row Method request in original order.
/// @param plane True for a fixed encounter plane.
/// @return Typed request or an input diagnostic.
study::Method method(const Field& row, bool plane) {
    row.object({"id", "revision", "required", "domain", "quantity", "options"});
    study::Method out;
    out.required = row["required"].flag();
    const auto registry = methods::registry();
    const auto entry = std::ranges::find(registry, row["id"].text(), &methods::Entry::name);
    if (entry == registry.end()) row["id"].fail("unknown_method");
    if (row.keys.contains("revision") && row["revision"].text() != entry->revision)
        row["revision"].fail("wrong_revision");
    out.request.method = entry->method;
    const bool reference = entry->access == methods::Access::unavailable;
    const auto contract =
        entry->contract(plane ? methods::Source::plane : methods::Source::campaign);
    if (reference && out.required) row["id"].fail("reference_only");
    if (!reference && !contract.supported && (!plane || out.required))
        row["id"].fail("wrong_input");
    if (plane)
        row.object({"id", "revision", "required", "options"});
    else {
        row["domain"].require(wire::domain(contract.domain, true));
        row["quantity"].require(wire::quantity(contract.quantity));
    }
    if (contract.quantity == methods::Quantity::expected_inward_entries)
        out.integration = integration(row["options"]);
    else if (row.keys.contains("options") || entry->options == methods::OptionKind::sampling)
        out.request.options = plane_options(*entry, row["options"]);
    return out;
}

/// @brief Check a fixed two-dimensional Gaussian before any native preparation.
/// @param plane Input plane properties.
/// @return Typed encounter statistics and physical radius.
study::Plane projected(const Field& plane) {
    plane.object({"mean_m", "covariance_m2", "radius_m"});
    const auto& matrix = plane["covariance_m2"].list(2);
    const auto a = vector<2>(matrix[0]), b = vector<2>(matrix[1]);
    const pc::Plane moments{vector<2>(plane["mean_m"]), a[0], a[1], b[1]};
    if (a[1] != b[0] || !pc::condition(moments, 0.))
        plane["covariance_m2"].fail("invalid_covariance");
    return {moments, plane["radius_m"].real(true)};
}
} // namespace

std::expected<Case, Diagnostic> read(std::filesystem::path path) {
    try {
        const auto raw = bytes(path);
        const Document doc(path.string(), raw);
        const auto& root = doc.root;
        Case result;
        result.yaml_digest = digest::sha256(raw);
        auto& spec = result.spec;
        const bool plane = root["source"].text() == "encounter_plane";
        root["schema"].require("conjkit.study/v1");
        if (plane) {
            root.object({"schema", "mode", "source", "plane", "methods", "budget"});
            root["mode"].require("method_comparison");
            spec.source = projected(root["plane"]);
        } else {
            root.object({"schema", "mode", "source", "methods", "budget", "cutoff_utc",
                         "window_utc", "snapshot", "time_offsets", "pairs", "scenarios", "model",
                         "policy", "digests", "execution_roster"});
            root["source"].require("supplied_ephemerides");
            if (!root.keys.contains("digests")) root.fail("missing_digests", 3);
            Files files{path.parent_path(), root["digests"], result};
            spec.source = campaign(root, files);
        }
        if (root.keys.contains("budget")) {
            const auto& work = root["budget"];
            work.object({"max_requests", "max_trials"});
            if (work.keys.contains("max_requests"))
                spec.budget.max_requests = work["max_requests"].integer();
            if (work.keys.contains("max_trials"))
                spec.budget.max_trials = work["max_trials"].integer(0);
        }
        const auto& requests = root["methods"].list();
        if (requests.empty() || requests.size() > spec.budget.max_requests)
            root["methods"].fail("invalid_request_count");
        for (const auto& item : requests) {
            auto resolved = method(item, plane);
            if (std::holds_alternative<methods::SampleSettings>(resolved.request.options) &&
                !spec.budget.max_trials)
                item.fail("missing_trial_budget");
            spec.methods.push_back(std::move(resolved));
        }
        return result;
    } catch (const Diagnostic& diagnostic) {
        return std::unexpected(diagnostic);
    } catch (const std::exception& exception) {
        return std::unexpected(Diagnostic{2, path.string() + " invalid_input " + exception.what()});
    }
}
} // namespace conjkit::case_io
