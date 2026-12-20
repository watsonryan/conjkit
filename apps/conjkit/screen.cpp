/**
 * @file screen.cpp
 * @brief Parse direct and YAML pair screens and dispatch the numerical service.
 * @author Watson
 */
#include "screen.hpp"
#include "json.hpp"
#include "yaml_fields.hpp"
#include <iostream>

namespace conjkit::case_io::pair {
namespace {
using json::fail;
using pair_screen::Method;
using yaml::Field;

/// @brief Command syntax shared by direct and file-based invocations.
constexpr std::string_view usage = R"(conjkit screen A.oem B.oem --screen-radius-m M [options]
conjkit screen A.csv B.csv --screen-radius-m M [options]
conjkit screen encounter.yaml [--json] [--out NEW_DIR]

  --primary-radius-m M         Physical radius of A
  --secondary-radius-m M       Physical radius of B
  --primary-covariance FILE    Separate covariance CSV for A
  --secondary-covariance FILE  Separate covariance CSV for B
  --max-gap-s S                Maximum original sample spacing in seconds (default 60)
  --frame GCRF|EME2000         CSV frame or required OEM frame (CSV default GCRF)
  --pc-method METHOD           disk (default), elrod, foster, principal_circle
  --independent                Assert independent Gaussian errors for local plane Pc
  --compute-pc MODE            when_available (default), required, never
  --min-speed-mps SPEED        Minimum speed for local Pc (default 1)
  --json                       Write the full result to standard output
  --out NEW_DIR                Publish JSON, encounter CSV, range SVG and checksums

Input: OEM 2.0 KVN/XML subset or CSV t_s,x_m,y_m,z_m[,vx_mps,vy_mps,vz_mps].
Use a shared elapsed origin or replace t_s with tai_ns or utc for absolute time.
To mix CSV and OEM, use absolute epochs and matching inertial axes.
Local 2D Pc needs both radii, velocities, covariance support and --independent.
Only the overlap is screened. Exit 4 indicates missing or unresolved required work.
)";

/// @brief Short command names paired with persistent method identifiers.
constexpr std::array names{"disk", "elrod", "foster", "principal_circle"};
/// @brief Stable names used by the installed method registry.
constexpr std::array ids{"conjkit.pc.disk", "conjkit.pc.elrod", "conjkit.pc.foster.circle",
                         "conjkit.pc.principal_circle"};

/// @brief Reject methods that require a different statistical model or output quantity.
/// @param text Short name or registry ID.
/// @return Requested plane method without substitution.
Method method(std::string_view text) {
    for (std::size_t i = 0; i < names.size(); ++i)
        if (text == names[i] || text == ids[i]) return static_cast<Method>(i);
    fail(2, "unsupported screen Pc method, use disk, elrod, foster or principal_circle");
}

/// @brief Translate common inertial axes without rotating inputs.
/// @param name Exact frame designation.
/// @return Recognized frame.
ReferenceFrame frame(std::string_view name) {
    if (name == "GCRF") return ReferenceFrame::gcrf;
    if (name == "EME2000") return ReferenceFrame::eme2000;
    fail(2, "expected GCRF or EME2000");
}

/// @brief Require a positive gap representable in integer nanoseconds.
/// @param seconds Maximum original spacing in SI seconds.
/// @return Exact resolution supported by the trajectory ledger.
std::chrono::nanoseconds gap(double seconds) {
    const double ns = seconds * 1.e9;
    if (!(ns >= 1. && ns <= 0x1p53) || std::round(ns) / 1.e9 != seconds)
        fail(2, "max_gap_s must be a positive whole number of nanoseconds up to 2^53 ns");
    return std::chrono::nanoseconds{std::llround(ns)};
}

/// @brief Bind the probability policy without inventing independence.
/// @param[out] o Application settings.
/// @param policy Whether local Pc availability affects completion.
/// @param selected Optional estimator name.
void policy(Options& o, std::string_view policy, std::string_view selected) {
    if (policy == "never") {
        if (!selected.empty()) fail(2, "pc_method conflicts with compute_pc=never");
        return;
    }
    if (policy != "when_available" && policy != "required")
        fail(2, "compute_pc must be when_available, required or never");
    o.require_pc = policy == "required";
    o.request.method = selected.empty() ? Method::disk : method(selected);
}

/// @brief Load a separate object-radius catalog keyed by unique object ID.
/// @param path Catalog location resolved relative to the case.
/// @return Physical radius in meters for each named object.
std::map<std::string, double> catalog(const std::filesystem::path& path) {
    const yaml::Document doc(path.string(), json::bytes(path));
    doc.root.object({"objects"});
    std::map<std::string, double> radii;
    for (const auto& row : doc.root["objects"].list()) {
        row.object({"id", "radius_m"});
        if (!radii.emplace(row["id"].text(), row["radius_m"].real(true)).second)
            row.fail("duplicate_object_id");
    }
    return radii;
}

/// @brief Decode one strict, two-object configuration. Resolve paths at its directory.
/// @param path Pair YAML document.
/// @param[out] o Settings for the pair.
void configure(const std::filesystem::path& path, Options& o) {
    const yaml::Document doc(path.string(), json::bytes(path));
    const auto& root = doc.root;
    root.object({"objects", "screening", "assessment", "catalog"});
    const auto base = path.parent_path();
    const auto& objects = root["objects"].list(2);
    std::map<std::string, double> radii;
    if (root.keys.contains("catalog")) radii = catalog(base / root["catalog"].text());
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& src = objects[i];
        src.object({"id", "ephemeris", "radius_m", "frame", "covariance"});
        auto& dst = o.objects[i];
        dst.ephemeris = base / src["ephemeris"].text();
        if (src.keys.contains("id")) dst.id = src["id"].text();
        if (src.keys.contains("frame")) dst.frame = frame(src["frame"].text());
        if (src.keys.contains("covariance")) dst.covariance = base / src["covariance"].text();
        if (root.keys.contains("catalog")) {
            if (src.keys.contains("radius_m")) src.fail("radius_specified_twice");
            if (!radii.contains(dst.id)) src.fail("missing_catalog_object");
            dst.radius_m = radii.at(dst.id);
        } else if (src.keys.contains("radius_m"))
            dst.radius_m = src["radius_m"].real(true);
    }
    const auto& s = root["screening"];
    s.object({"shape", "radius_m", "max_gap_s"});
    if (s.keys.contains("shape")) s["shape"].require("sphere");
    o.request.sphere.radius_m = s["radius_m"].real(true);
    if (s.keys.contains("max_gap_s")) o.max_gap = gap(s["max_gap_s"].real(true));
    if (!root.keys.contains("assessment")) return policy(o, "when_available", {});
    const auto& a = root["assessment"];
    a.object({"compute_pc", "pc_method", "dependence", "min_speed_mps"});
    if (a.keys.contains("dependence")) {
        a["dependence"].require("independent");
        o.request.independent = true;
    }
    if (a.keys.contains("min_speed_mps"))
        o.request.minimum_speed_mps = a["min_speed_mps"].real(true);
    policy(o, a.keys.contains("compute_pc") ? a["compute_pc"].text() : "when_available",
           a.keys.contains("pc_method") ? a["pc_method"].text() : "");
}

/// @brief Parse named options once and keep scientific inputs separate from output overrides.
/// @param args Command arguments without the subcommand.
/// @return Fully checked parameters and input paths.
Options parse_options(std::span<const std::string> args) {
    Options o;
    std::vector<std::string> files;
    std::map<std::string, std::string> flags;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& key = args[i];
        if (!key.starts_with("--")) {
            files.push_back(key);
            continue;
        }
        std::string value = "true";
        if (key != "--json" && key != "--independent") {
            if (++i == args.size() || args[i].empty() || args[i].starts_with("--"))
                fail(2, "missing value for " + key);
            value = args[i];
        }
        if (!flags.emplace(key, value).second) fail(2, "duplicate option " + key);
    }
    o.json = flags.erase("--json") != 0;
    if (auto node = flags.extract("--out"); node) o.output = node.mapped();
    if (files.size() == 1) {
        if (!flags.empty())
            fail(2, "put screening options in YAML, unexpected " + flags.begin()->first);
        configure(files.front(), o);
    } else if (files.size() == 2) {
        o.objects[0].ephemeris = files[0];
        o.objects[1].ephemeris = files[1];
        std::string compute = "when_available", selected;
        for (const auto& [key, v] : flags) {
            const auto positive = [&] {
                Field f;
                f.value = v;
                f.path = key;
                return f.real(true);
            };
            if (key == "--screen-radius-m")
                o.request.sphere.radius_m = positive();
            else if (key == "--primary-radius-m")
                o.objects[0].radius_m = positive();
            else if (key == "--secondary-radius-m")
                o.objects[1].radius_m = positive();
            else if (key == "--primary-covariance")
                o.objects[0].covariance = v;
            else if (key == "--secondary-covariance")
                o.objects[1].covariance = v;
            else if (key == "--max-gap-s")
                o.max_gap = gap(positive());
            else if (key == "--frame")
                o.objects[0].frame = o.objects[1].frame = frame(v);
            else if (key == "--min-speed-mps")
                o.request.minimum_speed_mps = positive();
            else if (key == "--pc-method")
                selected = v;
            else if (key == "--compute-pc")
                compute = v;
            else if (key == "--independent")
                o.request.independent = true;
            else
                fail(2, "unknown option " + key);
        }
        if (!flags.contains("--screen-radius-m")) fail(2, "missing --screen-radius-m");
        policy(o, compute, selected);
    } else
        fail(2, "supply two trajectory files or one pair YAML, see conjkit screen --help");
    const auto a = o.objects[0].radius_m, b = o.objects[1].radius_m;
    if (a) o.request.primary = HardBodyRadius{*a};
    if (b) o.request.secondary = HardBodyRadius{*b};
    if (a && b && *a + *b > o.request.sphere.radius_m)
        fail(2, "screening radius must cover the combined hard-body radius");
    if (o.require_pc && !(a && b && o.request.independent))
        fail(2, "required Pc needs both object radii and an explicit independent error model");
    return o;
}
} // namespace

std::string_view method_id(pair_screen::Method method) {
    return ids.at(static_cast<std::size_t>(method));
}

int run(std::span<const std::string> args) {
    if (args.size() == 1 && (args.front() == "--help" || args.front() == "-h")) {
        std::cout << usage;
        return 0;
    }
    auto options = parse_options(args);
    const auto inputs = load_inputs(options.objects, options.max_gap);
    const auto result = pair_screen::evaluate(inputs.ledger, options.request);
    if (!result) fail(2, "invalid pair, physical model or screening parameters");
    const bool complete =
        result->complete && result->contact != pair_screen::Decision::indeterminate &&
        (!options.require_pc ||
         std::ranges::all_of(result->visits, [](const auto& v) { return v.pc.has_value(); }));
    report(options, inputs, *result, complete);
    return complete ? 0 : 4;
}
} // namespace conjkit::case_io::pair
