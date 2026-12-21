/**
 * @file reports.cpp
 * @brief Format the method inventory and verified study records for JSON, Markdown and HTML.
 * @author Watson
 */
#include "study/reports.hpp"
#include <set>
#include <sstream>

namespace conjkit::case_io::reports {
using namespace json;

namespace {
/// @brief Stable public names in the order of the corresponding typed registry categories.
constexpr std::array families{"plane",    "correlation", "time_dependent", "composite",
                              "sampling", "scaling",     "credibility",    "ephemeris"};
/// @brief Typed source kinds, independent of YAML source availability.
constexpr std::array input_kinds{
    "unavailable", "plane_and_radius", "density_disk", "marginal_pair", "gaussian",    "arc",
    "flow",        "tracks",           "providers",    "diagnostics",   "plane_study", "samples",
    "orbits",      "encounter",        "product"};
/// @brief Permitted option categories.
constexpr std::array option_kinds{"unavailable", "none",     "principal",  "elrod",
                                  "foster",      "sampling", "specialized"};
/// @brief Quantity names preserve distinctions among estimates, diagnostics, bounds and counts.
constexpr std::array quantities{
    "none",       "disk",        "square",      "equal_area", "sample",  "upper_bound",
    "correction", "replacement", "peak",        "rate",       "count",   "history",
    "trace",      "usage",       "credibility", "trials",     "geometry"};
/// @brief Additional workspace category.
constexpr std::array workspaces{"none", "fixed_local", "dynamic"};
/// @brief Valid kinds of comparisons for this output.
constexpr std::array comparators{"none", "numerical", "counts_and_limits", "inequality",
                                 "decisions"};
/// @brief Dispatch through native C++ or a reference-only identity.
constexpr std::array adapters{"reference", "plane", "ephemeris", "specialized"};

} // namespace

/// @brief Publish the single native method registry, including unavailable external identities.
/// @return Complete capability manifest.
std::string capabilities() {
    List entries;
    for (const auto& e : methods::registry()) {
        List sources;
        for (const auto source : e.sources)
            if (!source.empty()) sources.push_back(q(source));
        entries.push_back(obj({{"id", q(e.name)},
                               {"revision", q(e.revision)},
                               {"native", flag(e.access != methods::Access::unavailable)},
                               {"cli", flag(!sources.empty())},
                               {"adapter", q(adapters.at(unsigned(e.adapter)))},
                               {"family", q(families.at(unsigned(e.family)))},
                               {"sources", list(sources)},
                               {"input_kind", q(input_kinds.at(unsigned(e.input)))},
                               {"request_type", q(e.request_type)},
                               {"option_kind", q(option_kinds.at(unsigned(e.options)))},
                               {"settings", q(e.settings)},
                               {"quantity", q(quantities.at(unsigned(e.output)))},
                               {"workspace", q(workspaces.at(unsigned(e.workspace)))},
                               {"comparator", q(comparators.at(unsigned(e.comparator)))},
                               {"selector_revision", q(e.selector_revision)},
                               {"domain", q(e.domain)},
                               {"provider", q(e.provider)},
                               {"assumptions", q(e.assumptions)},
                               {"budget", q(e.budget)},
                               {"input", std::to_string(unsigned(e.input))},
                               {"output", std::to_string(unsigned(e.output))}}));
    }
    return obj({{"version", q(CONJKIT_VERSION)},
                {"selector_revision", q(sequence::revision)},
                {"methods", list(entries)}});
}

/// @brief Render help and the published inventory from the same typed entries as JSON.
/// @param markdown Include the regeneration instructions for the checked-in document.
std::string method_help(bool markdown) {
    std::ostringstream out;
    if (markdown)
        out << "<!--\n@file method_inventory.md\n"
               "@brief Native method contracts and reference-only identities.\n"
               "@author Watson\n"
               "Regenerate with conjkit methods --markdown > docs/method_inventory.md\n-->\n\n";
    out << "# Method inventory\n\n"
           "Method names and revisions are case-sensitive. A dash in the YAML sources "
           "column means the method requires a C++ client. Types are relative to "
           "`conjkit`. Run `conjkit methods --json` for the full registry.\n\n"
           "## Native calls\n\n"
           "| Method | Revision | C++ request | YAML sources | Quantity | Comparison |\n"
           "| --- | --- | --- | --- | --- | --- |\n";
    for (const auto& e : methods::registry()) {
        if (e.access == methods::Access::unavailable) continue;
        out << "| `" << e.name << "` | `" << e.revision << "` | `" << e.request_type << "` | ";
        if (e.sources[0].empty()) out << "—";
        for (unsigned i = 0; i < e.sources.size(); ++i)
            if (!e.sources[i].empty()) out << (i ? ", `" : "`") << e.sources[i] << "`";
        out << " | " << quantities.at(unsigned(e.output)) << " | "
            << comparators.at(unsigned(e.comparator)) << " |\n";
    }
    out << "\n## Inputs and work limits\n\n"
           "For supplied ephemerides, plane methods evaluate each eligible local minimum. "
           "The entry count covers the requested window. Each selection trace records "
           "the selector revision.\n\n"
           "| Method | Domain | Assumptions | Settings | Provider | Work controls | Selector |\n"
           "| --- | --- | --- | --- | --- | --- | --- |\n";
    for (const auto& e : methods::registry()) {
        if (e.access == methods::Access::unavailable) continue;
        out << "| `" << e.name << "` | " << e.domain << " | " << e.assumptions << " | "
            << e.settings << " | " << e.provider << " | " << e.budget << " | "
            << (e.selector_revision.empty() ? "—" : e.selector_revision) << " |\n";
    }
    out << "\n## Reference identities\n\n"
           "These names identify external implementations. The study API records their "
           "revisions but cannot execute or score them.\n\n"
           "| Name | Revision | Family |\n| --- | --- | --- |\n";
    for (const auto& e : methods::registry())
        if (e.access == methods::Access::unavailable)
            out << "| `" << e.name << "` | `" << e.revision << "` | "
                << families.at(unsigned(e.family)) << " |\n";
    return std::move(out).str();
}

/// @brief Compare a complete declared reference roster against matching mandatory values.
/// @param run Fully reconciled saved outputs.
/// @param reference Independently supplied JSON roster.
/// @return Every failed comparison and the identity of the reference.
Verification verify(const Saved& run, const Value& reference) {
    if (str(reference, "schema") != "conjkit.reference/v1") fail(3, "unknown reference schema");
    std::set<std::string> wanted;
    for (const auto& [tag, row] : run.logical_rows)
        if (boolean(row, "required")) wanted.insert(tag);
    if (wanted.empty()) fail(3, "no mandatory reference roster");
    List differences;
    for (const auto& x : array(reference, "rows")) {
        if (!x.IsObject()) fail(3, "invalid reference row");
        const auto key = logical(x);
        if (!wanted.erase(key)) fail(3, "unexpected reference " + key);
        const auto& r = run.logical_rows.at(key);
        if (str(x, "method") != str(r, "method") || str(x, "revision") != str(r, "revision"))
            fail(3, "incompatible reference method or revision " + key);
        const auto a = real(field(x, "absolute")), b = real(field(x, "relative")),
                   expected = real(field(x, "expected"));
        const auto& y = field(r, "value");
        const bool strict = x.HasMember("strict") && boolean(x, "strict");
        const auto result = study::verify(
            y.IsNumber() ? std::optional<double>{real(y)} : std::nullopt, {expected, a, b, strict});
        if (!result) fail(3, "invalid verification criterion");
        const auto tolerance = result->tolerance;
        if (!result->passed)
            differences.push_back(obj({{"case", key},
                                       {"observed", dump(y)},
                                       {"expected", number(expected)},
                                       {"tolerance", number(tolerance)},
                                       {"strict", flag(strict)}}));
    }
    if (!wanted.empty()) fail(3, "reference roster missing " + *wanted.begin());
    const bool complete = boolean(run.coverage, "complete");
    const bool matched = differences.empty();
    return {matched, complete,
            obj({{"passed", flag(complete && matched)},
                 {"coverage_complete", flag(complete)},
                 {"values_passed", flag(matched)},
                 {"failures", list(differences)},
                 {"reference_sha256", q(hash(dump(reference)))}})};
}

/// @brief Report compatible deltas and explicitly suppress unmatched or changed scientific domains.
/// @param a Earlier verified run.
/// @param b Later verified run.
std::string compare(const Saved& a, const Saved& b) {
    List missing, extra, changes, inputs;
    const auto& ma = field(a.manifest, "resolved");
    const auto& mb = field(b.manifest, "resolved");
    for (const auto& [key, left] : a.logical_rows) {
        const auto found = b.logical_rows.find(key);
        if (found == b.logical_rows.end()) {
            missing.push_back(key);
            continue;
        }
        const auto& right = found->second;
        const auto& x = field(left, "value");
        const auto& y = field(right, "value");
        List changed;
        for (const auto* name : {"method", "revision", "stage", "visit_scope", "status", "domain",
                                 "required", "parent", "primary_revision", "secondary_revision",
                                 "pair_digest", "begin_ns", "end_ns", "value", "segments"})
            if (left.HasMember(name) != right.HasMember(name) ||
                (left.HasMember(name) && left[name] != right[name]))
                changed.push_back(q(name));
        if (field(ma, "requests")[index(left, "ordinal")] !=
            field(mb, "requests")[index(right, "ordinal")])
            changed.push_back(q("options"));
        const bool same =
            str(a.manifest, "configuration_sha256") == str(b.manifest, "configuration_sha256");
        if (!same) changed.push_back(q("configuration"));
        if (changed.empty()) continue;
        Object item{
            {"case", key}, {"fields", list(changed)}, {"before", dump(x)}, {"after", dump(y)}};
        const bool scoped = left.HasMember("visit_scope") && right.HasMember("visit_scope");
        const bool compatible = same && (scoped ? left["visit_scope"] == right["visit_scope"]
                                                : field(left, "visit").IsNull());
        item["compatible"] = flag(compatible);
        item["before_status"] = q(str(left, "status"));
        item["after_status"] = q(str(right, "status"));
        if (!compatible)
            item["reason"] = q(!same ? "configuration_changed" : "incompatible_visit_scope");
        if (compatible && x.IsNumber() && y.IsNumber()) {
            const auto error = std::abs(real(y) - real(x));
            item["absolute"] = number(error);
            item["relative"] = real(x) != 0. && std::isfinite(error / std::abs(real(x)))
                                   ? number(error / std::abs(real(x)))
                                   : "null";
        } else
            item["suppressed"] = "true";
        changes.push_back(obj(item));
    }
    for (const auto& [key, row] : b.logical_rows)
        if (!a.logical_rows.contains(key)) extra.push_back(key);
    const auto& x = field(a.manifest, "inputs");
    const auto& y = field(b.manifest, "inputs");
    if (!x.IsObject() || !y.IsObject()) fail(3, "missing input inventory");
    for (const auto& v : x.GetObject())
        if (!y.HasMember(v.name) || y[v.name] != v.value) inputs.push_back(dump(v.name));
    for (const auto& v : y.GetObject())
        if (!x.HasMember(v.name)) inputs.push_back(dump(v.name));
    const auto pa = parse(a.files.at("assessment.json")), pb = parse(b.files.at("assessment.json"));
    const auto compare_policy = [](const Value& policy) {
        return policy.HasMember("policy_sha256") ? str(policy, "policy_sha256") : std::string{};
    };
    const auto fields = [](const Value& policy) {
        Object result;
        if (policy.HasMember("comparisons"))
            for (const auto& row : array(policy, "comparisons"))
                result.emplace(list({q(str(row, "key")), dump(field(row, "cut"))}), dump(row));
        return result;
    };
    const auto earlier = fields(pa), later = fields(pb);
    List boundaries;
    for (const auto& [id, row] : earlier) {
        const auto found = later.find(id);
        if (found == later.end() || found->second != row)
            boundaries.push_back(obj({{"key", id},
                                      {"before", row},
                                      {"after", found == later.end() ? "null" : found->second}}));
    }
    for (const auto& [id, row] : later)
        if (!earlier.contains(id))
            boundaries.push_back(obj({{"key", id}, {"before", "null"}, {"after", row}}));
    return obj({{"changed", std::to_string(changes.size())},
                {"policy_changed", flag(compare_policy(pa) != compare_policy(pb))},
                {"cut_changes", list(boundaries)},
                {"differences", list(changes)},
                {"missing", list(missing)},
                {"extra", list(extra)},
                {"changed_inputs", list(inputs)}});
}

namespace {
/// @brief Escape untrusted object names and messages in standalone HTML.
/// @param s Original UTF-8 text.
/// @return Safe text for an HTML text node.
std::string html(std::string_view s) {
    std::string out;
    for (char ch : s)
        switch (ch) {
        case '<':
            out += "&lt;";
            break;
        case '>':
            out += "&gt;";
            break;
        case '&':
            out += "&amp;";
            break;
        default:
            out += ch;
        }
    return out;
}
/// @brief Format a compact scientific number only for presentation.
/// @param v Numeric observation or explicit null.
/// @return Display text. Saved values keep their full precision.
std::string display(const Value& v) {
    if (v.IsNull()) return "Unavailable";
    char b[64];
    auto z = std::to_chars(b, b + 64, real(v), std::chars_format::general, 8);
    return {b, z.ptr};
}
} // namespace

/// @brief Render audited saved values offline, without invoking any estimator.
/// @param saved Verified run.
/// @return Standalone HTML document.
std::string render(const Saved& saved) {
    std::ostringstream h;
    h << R"HTML(<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Conjkit | Study review</title>
<style>
body{background:#f6f8fa;color:#162f43;margin:auto;max-width:1060px;padding:4vw;font:16px/1.52 system-ui,sans-serif}
header{border-top:5px solid #006b69;padding-top:16px;letter-spacing:.13em;font-size:.8rem;font-weight:700}
h1{font-size:clamp(1.8rem,4vw,3rem);line-height:1.1;margin:.55em 0}h2{margin:2em 0 .4em;font-size:1.35rem}
small,footer{color:#465c70}footer{margin:3rem 0;overflow-wrap:anywhere}
section{border:1px solid #d1dbe0;background:white;overflow:auto;border-radius:6px}
table{width:100%;text-align:left;border-collapse:collapse;font-size:.91rem;font-variant-numeric:tabular-nums}
th{background:#18364d;color:white;white-space:nowrap}th,td{padding:.8em 1em}
td{border-top:1px solid #dfe5e9}tr:nth-child(even){background:#f4f8f8}
b{color:#006862}.alert{background:#fff2de;color:#863d00;font-weight:600}
p{max-width:78ch}code{font-size:.9em} @media print{body{padding:0;background:white}section{overflow:visible}th{color:black}tr{break-inside:avoid}table{font-size:8pt}}
</style><header>CONJKIT &nbsp; / &nbsp; GROUND RESEARCH</header>)HTML";
    const auto& model = field(saved.manifest, "resolved");
    const bool plane = str(model, "source") == "encounter_plane";
    h << "<h1>" << (plane ? "Encounter plane comparison" : "Supplied trajectory comparison")
      << "</h1>";
    h << (boolean(saved.coverage, "complete")
              ? "<b>Required calculations complete</b>"
              : "<p class=alert>Incomplete coverage. Check the status of each missing result.</p>");
    h << "<p>Combined hard-body radius " << display(field(model, "radius_m"))
      << " m. These estimates cannot establish clearance.</p>";
    if (!plane) {
        h << "<h2>Encounter changes</h2><p>Screen radius " << display(field(model, "screen_m"))
          << " m. Times are nanoseconds since 1970-01-01 00:00:00 TAI. Changes are relative "
             "to the parent scenario. A dash indicates that no visit comparison is available.</p>";
        h << "<section><table><tr><th>Scenario</th><th>Pair</th><th>Visits</th><th>Removed</"
             "th><th>Introduced</th><th>Closest approach bracket (TAI ns)</th></tr>";
        for (const auto& g : array(saved.coverage, "geometry")) {
            const auto visits = array(g, "visits");
            const bool paired = boolean(g, "associated");
            h << (index(g, "introduced") || str(g, "status") != "computed" ? "<tr class=alert>"
                                                                           : "<tr>")
              << "<td>" << html(str(g, "scenario")) << "</td><td>" << html(str(g, "primary")) << "–"
              << html(str(g, "secondary")) << "</td><td>" << visits.Size() << "</td><td>"
              << (paired ? std::to_string(index(g, "removed")) : "—") << "</td><td>"
              << (paired ? std::to_string(index(g, "introduced")) : "—") << "</td><td>";
            if (str(g, "status") != "computed")
                h << html(str(g, "status"));
            else if (visits.Empty())
                h << "No visit";
            for (const auto& v : visits) {
                if (field(v, "minimum_lo_ns").IsNull())
                    h << "Unresolved";
                else
                    h << html(str(v, "minimum_lo_ns")) << " to " << html(str(v, "minimum_hi_ns"));
                h << "<br>";
            }
            h << "</td></tr>";
        }
        h << "</table></section><p>Each inward crossing adds one entry, so the expected count can "
             "exceed one. The count alone cannot determine the probability of at least one "
             "overlap.</p>";
    }
    h << "<h2>Method "
         "results</h2><section><table><tr><th>Study</th><th>Method</th><th>Quantity</th><th>Value</"
         "th><th>Status</th></tr>";
    for (const auto& [key, row] : saved.logical_rows) {
        const auto& v = field(row, "value");
        h << (v.IsNull() ? "<tr class=alert>" : "<tr>") << "<td>";
        if (plane)
            h << "Plane";
        else
            h << html(str(row, "scenario")) << " · " << html(str(row, "primary")) << "–"
              << html(str(row, "secondary"));
        if (!field(row, "visit").IsNull()) h << " · visit " << index(row, "visit") + 1;
        h << "</td><td><code>" << html(str(row, "method")) << "</code></td><td>"
          << html(str(row, "quantity")) << "</td><td>" << display(v) << "</td><td>"
          << html(str(row, "status"));
        if (index(row, "missing")) h << " (" << index(row, "missing") << " missing intervals)";
        h << "</td></tr>";
    }
    h << "</table></section><footer>Scientific SHA-256 &nbsp; "
      << html(str(saved.manifest, "scientific_sha256")) << "</footer></html>";
    return std::move(h).str();
}
} // namespace conjkit::case_io::reports
