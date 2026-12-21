/**
 * @file options.cpp
 * @brief Read pair configurations, select estimators and bind hard-body radii.
 * @author Watson
 */
#include "screening/options.hpp"
#include "inputs/trajectory.hpp"
#include "json.hpp"
#include "yaml_fields.hpp"

namespace conjkit::case_io::pair {
namespace {
using json::fail;
using pair_screen::Method;

/// @brief Short command names paired with persistent method identifiers.
constexpr std::array names{"disk", "elrod", "foster", "principal_circle"};
/// @brief Stable names used by the installed method registry.
constexpr std::array ids{"conjkit.pc.disk", "conjkit.pc.elrod", "conjkit.pc.foster.circle",
                         "conjkit.pc.principal_circle"};

} // namespace
/// @brief Reject methods that require a different statistical model or output quantity.
/// @param text Short name or registry ID.
/// @return Requested plane method without substitution.
Method parse_method(std::string_view text) {
    for (std::size_t i = 0; i < names.size(); ++i)
        if (text == names[i] || text == ids[i]) return static_cast<Method>(i);
    fail(2, "unsupported screen Pc method, use disk, elrod, foster or principal_circle");
}

void policy(Options& o, std::string_view policy, std::string_view selected) {
    if (policy == "never") {
        if (!selected.empty()) fail(2, "pc_method conflicts with compute_pc=never");
        return;
    }
    if (policy != "when_available" && policy != "required")
        fail(2, "compute_pc must be when_available, required or never");
    o.require_pc = policy == "required";
    o.request.method = selected.empty() ? Method::disk : parse_method(selected);
}

std::map<std::string, double> read_radii(const std::filesystem::path& path) {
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

void configure_pair(const std::filesystem::path& path, Options& o) {
    const yaml::Document doc(path.string(), json::bytes(path));
    const auto& root = doc.root;
    root.object({"objects", "screening", "assessment", "catalog"});
    const auto base = path.parent_path();
    const auto& objects = root["objects"].list(2);
    std::map<std::string, double> radii;
    if (root.keys.contains("catalog")) radii = read_radii(base / root["catalog"].text());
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

void bind_radii(Options& o) {
    const auto a = o.objects[0].radius_m, b = o.objects[1].radius_m;
    if (a) o.request.primary = HardBodyRadius{*a};
    if (b) o.request.secondary = HardBodyRadius{*b};
    if (a.value_or(0.) + b.value_or(0.) > o.request.sphere.radius_m)
        fail(2, "screening radius must cover the combined hard-body radius");
    if (o.require_pc && !(a && b && o.request.independent))
        fail(2, "required Pc needs --primary-radius-m, --secondary-radius-m and --independent "
                "or equivalent input settings");
}

Options read_pair(const std::filesystem::path& path) {
    Options options;
    configure_pair(path, options);
    bind_radii(options);
    return options;
}

std::string_view method_id(pair_screen::Method method) {
    return ids.at(static_cast<std::size_t>(method));
}
} // namespace conjkit::case_io::pair
