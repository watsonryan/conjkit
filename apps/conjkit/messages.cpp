/**
 * @file messages.cpp
 * @brief Read provider CDMs and compare revisions and optional local probability estimates.
 * @author Watson
 */
#include "messages.hpp"
#include "screen_input.hpp"
#include "viewer.hpp"
#include "yaml_fields.hpp"
#include <conjkit/analysis.hpp>
#include <algorithm>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>

namespace conjkit::case_io {
namespace {
namespace fs = std::filesystem;
using json::fail;
using json::flag;
using json::number;
using json::obj;
using json::q;

/// @brief CLI inputs for a single CDM or one ordered history.
struct Options {
    std::optional<fs::path> predictions; ///< Dated references to pair YAML files.
    std::vector<fs::path> files;    ///< Explicit messages or recognized members of a directory.
    std::optional<fs::path> output; ///< New result directory.
    std::optional<double> radius;   ///< Override for the combined hard-body radius in meters.
    std::optional<double> max_gap;  ///< Optional maximum creation gap in seconds.
    double max_shift{60.};          ///< Maximum span of all reported TCA estimates in seconds.
    bool independent{};             ///< Request a local Gaussian estimate with independent errors.
    bool json{};                    ///< Emit machine-readable output.
    bool explain{};                 ///< Include model assumptions.
    bool html{};                    ///< Publish the offline report.
};

/// @brief Show the input and modeling choices before any data is read.
/// @param history Include multi-file and prediction options.
void usage(bool history) {
    if (history)
        std::cout << R"(conjkit history FILES... [options]
conjkit history DIR [options]
conjkit history --predictions MANIFEST.yaml [options]

  --max-tca-shift-s S  Maximum span of all TCAs (default 60 s)
  --max-gap-s S        Flag longer gaps between creation times (default off)
Use one originator and ordered object pair. DIR includes .cdm, .kvn and .xml files.
For orbit predictions, list created_utc and pair under predictions in the manifest.
Each pair YAML supplies its own screen, physical radii and assessment settings.
)";
    else
        std::cout << "conjkit cdm MESSAGE [options]\n";
    std::cout << R"(
Read a CDM 1.0 in KVN or XML. By default, display the provider's evidence.
  --independent        Estimate disk Pc with independent Gaussian errors
  --radius-m M         Combined hard-body radius, overriding any CDM HBR
  --config FILE        Apply reusable settings
  --quiet              Suppress routine text
  --explain            Show assumptions and how to resolve missing inputs
  --json               Write one JSON result to standard output
  --out NEW_DIR        Publish JSON, CSV and checksums
  --html               Include an offline report in the output directory
  --open               Open the report after publication
Local Pc requires a radius, both RTN covariances and matching GCRF or EME2000 states.
Exit 4 preserves the report when requested work is incomplete.
)";
}

/// @brief Check option syntax, then expand a single history directory without recursion.
/// @param history Enable history-specific arguments.
/// @param args Tokens following the command.
/// @return Resolved input paths and modeling choices.
Options parse(bool history, std::span<const std::string> args) {
    Options o;
    std::set<std::string> seen;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& key = args[i];
        if (!key.starts_with("--")) {
            o.files.emplace_back(key);
            continue;
        }
        if (!seen.insert(key).second) fail(2, "duplicate option " + key);
        const auto value = [&]() -> const std::string& {
            if (++i == args.size() || args[i].empty() || args[i].starts_with("--"))
                fail(2, "missing value for " + key);
            return args[i];
        };
        const auto positive = [&] { return yaml::Field{.path = key, .value = value()}.real(true); };
        if (key == "--independent")
            o.independent = true;
        else if (key == "--json")
            o.json = true;
        else if (key == "--explain")
            o.explain = true;
        else if (key == "--html")
            o.html = true;
        else if (key == "--out")
            o.output = value();
        else if (key == "--radius-m")
            o.radius = positive();
        else if (history && key == "--predictions")
            o.predictions = value();
        else if (history && key == "--max-gap-s")
            o.max_gap = positive();
        else if (history && key == "--max-tca-shift-s")
            o.max_shift = positive();
        else
            fail(2, "unknown option " + key);
    }
    if (o.html && !o.output) fail(2, "--html requires --out NEW_DIR");
    if (o.predictions) {
        if (!o.files.empty() || o.independent || o.radius)
            fail(2, "--predictions takes no CDMs, set radii and dependence in each pair YAML");
        return o;
    }
    if (!history && o.files.size() != 1) fail(2, "supply one CDM file");
    if (history && o.files.size() == 1 && fs::is_directory(o.files.front())) {
        const auto folder = o.files.front();
        o.files.clear();
        for (const auto& file : fs::directory_iterator(folder)) {
            if (!file.is_regular_file()) continue;
            auto ext = file.path().extension().string();
            for (auto& c : ext)
                c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            if (ext == ".cdm" || ext == ".kvn" || ext == ".xml") o.files.push_back(file.path());
        }
        std::ranges::sort(o.files);
    }
    if (o.files.empty()) fail(2, "supply CDM files or a directory containing .cdm, .kvn or .xml");
    return o;
}

/// @brief Preserve decimal tokens separately when SI values exceed binary64 range.
/// @param evidence Exact CDM decimal after unit conversion.
/// @return Binary64 value, or no value if conversion would overflow or lose a nonzero value.
std::optional<double> rounded(NumericEvidence evidence) {
    const auto d = std::get<Decimal>(evidence);
    if (!d.coefficient) return 0.;
    std::istringstream input(std::to_string(d.coefficient) + "e" + std::to_string(d.exponent));
    input.imbue(std::locale::classic());
    double value{};
    input >> value;
    // Some implementations set failbit on correctly rounded subnormal results.
    const bool tiny = std::abs(value) <= std::numeric_limits<double>::min();
    if (input.bad() || !input.eof() || (input.fail() && !tiny) || !std::isfinite(value) ||
        value == 0.)
        return {};
    return value;
}

/// @brief One original observation and its separately computed quantities.
struct Row {
    io::Cdm source;                           ///< Provider values in SI plus exact evidence.
    std::optional<double> miss;               ///< Provider distance in meters, rounded for display.
    std::optional<double> provider_pc;        ///< Rounded probability for comparison.
    std::optional<double> radius;             ///< Combined HBR in meters, if known.
    std::optional<double> creation_gap;       ///< Seconds since the preceding update.
    std::optional<double> tca_shift;          ///< Change in reported TCA in seconds.
    bool gap{};                               ///< Creation interval exceeds the requested limit.
    std::string_view status{"provider_only"}; ///< Local estimate status or specific failure.
    std::optional<encounter::Prepared> geometry; ///< Local straight-line solution.
    std::optional<double> local_pc;              ///< Estimated disk probability.
    std::optional<double> difference;            ///< Local minus reported Pc.
};

/// @brief Reject duplicate or contradictory identities before using a CDM as a pair.
/// @param message Original provider fields, including both catalog namespaces.
void check_pair(const io::Cdm& message) {
    const auto identity = [](const io::CdmObject& o) {
        return pair::ObjectIdentity{pair::ProductFormat::cdm,   o.designator, {}, o.catalog,
                                    o.international_designator, o.name};
    };
    const auto& [a, b] = message.objects;
    if (pair::compare_identity(identity(a), identity(b)).match == pair::IdentityMatch::same)
        fail(2, "CDM identifies the same spacecraft in both roles");
}

/// @brief Decode by content, retaining the source path and line for malformed inputs.
/// @param file Input KVN or XML file.
/// @param o Radius override and command options.
/// @param history Require distinct subjects for a revision comparison.
/// @return Decoded provider row before local estimation.
Row read_message(const fs::path& file, const Options& o, bool history) {
    const auto raw = json::bytes(file);
    const auto first = raw.find_first_not_of(" \t\r\n");
    auto message = first != std::string::npos && raw[first] == '<'
                       ? io::parse_provider_cdm_xml(raw)
                       : io::parse_provider_cdm_kvn(raw);
    if (!message)
        fail(2, file.string() + ":" + std::to_string(message.error().line) + " " +
                    message.error().reason);
    if (history || o.independent) {
        try {
            check_pair(*message);
        } catch (const Diagnostic& d) {
            fail(d.code, file.string() + ": " + d.message);
        }
    }
    Row row{.source = std::move(*message)};
    row.miss = rounded(row.source.miss.evidence());
    if (row.source.pc) row.provider_pc = rounded(row.source.pc->evidence());
    row.radius = o.radius ? o.radius : row.source.hbr_m;
    return row;
}

/// @brief Resolve both offsets independently to count intervening leap seconds.
/// @param from Starting UTC label.
/// @param to Ending UTC label.
/// @return Signed elapsed time in seconds.
double elapsed(io::Utc from, io::Utc to) {
    using namespace std::chrono;
    if (from.date == to.date)
        return duration<double>(to.since_midnight - from.since_midnight).count();
    const auto ns = pair::absolute_utc(to).tai_ns - pair::absolute_utc(from).tai_ns;
    return duration<double>(nanoseconds{ns}).count();
}

/// @brief Require one plausible event across the entire sequence, including nonadjacent updates.
/// @param[in,out] rows Messages to sort and annotate with successive timing changes.
/// @param o Limits for TCA drift and update spacing.
void order(std::vector<Row>& rows, const Options& o) {
    std::ranges::sort(rows, {}, [](const Row& r) { return r.source.header.creation_date; });
    const auto& first = rows.front().source;
    auto earliest = first.tca, latest = first.tca;
    for (std::size_t i = 1; i < rows.size(); ++i) {
        auto& row = rows[i];
        const auto& c = row.source;
        const auto& previous = rows[i - 1].source;
        const auto prefix = *c.header.message_id + " ";
        if (first.header.originator != c.header.originator)
            fail(2, prefix + "different originator");
        for (std::size_t k = 0; k < 2; ++k) {
            const auto& a = first.objects[k];
            const auto& b = c.objects[k];
            if (a.catalog != b.catalog || a.designator != b.designator ||
                a.international_designator != b.international_designator)
                fail(2, prefix + "different ordered object pair");
        }
        if (previous.header.creation_date == c.header.creation_date)
            fail(2, prefix + "duplicate or ambiguous creation time with " +
                        *previous.header.message_id);
        earliest = std::min(earliest, c.tca);
        latest = std::max(latest, c.tca);
        if (elapsed(earliest, latest) > o.max_shift)
            fail(2, prefix + "TCA span exceeds --max-tca-shift-s, check for mixed encounters");
        row.creation_gap = elapsed(previous.header.creation_date, c.header.creation_date);
        row.tca_shift = elapsed(previous.tca, c.tca);
        row.gap = o.max_gap && *row.creation_gap > *o.max_gap;
    }
}

/// @brief Minimum relative speed in m/s and maximum absolute TCA correction in seconds.
constexpr encounter::Limits limits{1., 1.};

/// @brief Retain the failed analysis stage without substituting a different region or model.
/// @param error Preparation or analysis error.
/// @return Stable failure label.
std::string_view reason(const analysis::Failure& error) {
    if (auto e = std::get_if<encounter::Error>(&error)) return encounter::error_name(*e);
    switch (std::get<analysis::Error>(error)) {
    case analysis::Error::bad_epoch:
        return "bad_epoch";
    case analysis::Error::unsupported_frame:
        return "unsupported_frame";
    case analysis::Error::missing_covariance:
        return "missing_covariance";
    case analysis::Error::invalid_scale:
        return "invalid_scale";
    case analysis::Error::invalid_radius:
        return "invalid_radius";
    }
    return "analysis_failed";
}

/// @brief Apply the unscaled RTN position blocks and a combined radius to the local model.
/// @param[in,out] row Decoded evidence and the resulting geometry and probability.
/// @return Estimate status, including the reason for any missing result.
std::string_view estimate(Row& row) {
    if (!row.radius) return "missing_radius";
    const auto offset = pair::utc_offset(row.source.tca);
    if (!offset) return "tca_outside_utc_table";
    const analysis::Model model{{1., 1.}, encounter::Independent{}, limits, *row.radius};
    const auto result = analysis::estimate(row.source, *offset, model);
    if (!result) return reason(result.error());
    row.geometry = result->geometry;
    if (!result->disk) return pc::error_name(result->disk.error());
    row.local_pc = result->disk->probability;
    if (row.provider_pc) row.difference = *row.local_pc - *row.provider_pc;
    return "estimated";
}

/// @brief Serialize only known measurements, keeping missing values explicit.
/// @param x Optional numeric evidence.
/// @return JSON number or null.
std::string scalar(std::optional<double> x) {
    return x ? number(*x) : "null";
}

/// @brief Summarize the marginal position scales without assuming inter-object independence.
/// @param body Provider object with an optional covariance.
/// @return Radial, transverse and normal standard deviations in meters.
std::optional<Vec3> sigma(const io::CdmObject& body) {
    if (!body.covariance_si) return {};
    const auto& m = *body.covariance_si;
    return Vec3{std::sqrt(m[0][0]), std::sqrt(m[1][1]), std::sqrt(m[2][2])};
}

/// @brief Restore the provider's coordinate label without transforming the state.
/// @param axes Decoded frame identifier.
/// @return Provider frame name.
std::string_view frame(io::Frame axes) {
    constexpr std::array names{"GCRF",     "EME2000",  "ITRF",    "ITRF2000",
                               "ITRF2008", "ITRF2014", "ITRF2020"};
    return names.at(static_cast<std::size_t>(axes));
}

/// @brief Preserve component order and full binary64 precision.
/// @param values Vector or matrix row in SI units.
/// @return JSON array.
std::string components(std::span<const double> values) {
    json::List out;
    for (auto x : values)
        out.push_back(number(x));
    return json::list(out);
}

/// @brief Use the same projected axes and covariance representation as a pair screen.
/// @param p Projected mean and covariance.
/// @return JSON encounter plane.
std::string plane_json(const pc::Plane& p) {
    return obj({{"mean_m", components(p.mean_m)},
                {"xx_m2", number(p.xx_m2)},
                {"xy_m2", number(p.xy_m2)},
                {"yy_m2", number(p.yy_m2)}});
}

/// @brief Keep the complete input matrix so changes in correlations remain visible.
/// @param body One decoded CDM object.
/// @return JSON object with original identity, state and uncertainty.
std::string object_json(const io::CdmObject& body) {
    const auto scales = sigma(body);
    json::List matrix;
    if (body.covariance_si)
        for (const auto& row : *body.covariance_si)
            matrix.push_back(components(row));
    return obj({{"id", q(body.designator)},
                {"name", q(body.name)},
                {"catalog", q(body.catalog)},
                {"international_designator", q(body.international_designator)},
                {"frame", q(frame(body.frame))},
                {"position_m", components(body.state.position_m)},
                {"velocity_m_s", components(body.state.velocity_m_s)},
                {"covariance_method", q(body.covariance_method)},
                {"provider_scale", scalar(body.covariance_scale)},
                {"covariance_rtn_si", matrix.empty() ? "null" : json::list(matrix)},
                {"sigma_rtn_m", scales ? components(*scales) : "null"}});
}

/// @brief Store provider evidence even when an independent estimate cannot be formed.
/// @param r One CDM and any local result.
/// @return Serialized revision.
std::string row_json(const Row& r) {
    const auto& c = r.source;
    return obj({{"message_id", q(*c.header.message_id)},
                {"originator", q(c.header.originator)},
                {"source_sha256", q(json::hash(c.raw))},
                {"created_utc", q(pair::format_utc(c.header.creation_date))},
                {"tca_utc", q(pair::format_utc(c.tca))},
                {"creation_gap_s", scalar(r.creation_gap)},
                {"gap", flag(r.gap)},
                {"tca_shift_s", scalar(r.tca_shift)},
                {"objects", json::list({object_json(c.objects[0]), object_json(c.objects[1])})},
                {"miss_m", scalar(r.miss)},
                {"miss_token", q(c.miss_token)},
                {"miss_unit", q(c.miss_unit)},
                {"relative_speed_m_s", scalar(c.relative_speed_m_s)},
                {"relative_position_rtn_m",
                 c.relative_position_rtn_m ? components(*c.relative_position_rtn_m) : "null"},
                {"relative_velocity_rtn_m_s",
                 c.relative_velocity_rtn_m_s ? components(*c.relative_velocity_rtn_m_s) : "null"},
                {"provider_hbr_m", scalar(c.hbr_m)},
                {"radius_m", scalar(r.radius)},
                {"provider_pc", scalar(r.provider_pc)},
                {"provider_pc_token", c.pc_token ? q(*c.pc_token) : "null"},
                {"provider_method", c.pc_method ? q(*c.pc_method) : "null"},
                {"status", q(r.status)},
                {"plane", r.geometry ? plane_json(r.geometry->plane) : "null"},
                {"local_miss_m", r.geometry ? number(r.geometry->miss_m) : "null"},
                {"local_relative_speed_m_s", r.geometry ? number(r.geometry->speed_mps) : "null"},
                {"local_tca_offset_s", r.geometry ? number(r.geometry->offset_s) : "null"},
                {"local_pc", scalar(r.local_pc)},
                {"pc_difference", scalar(r.difference)}});
}

/// @brief Serialized numbers or blank fields when evidence is unavailable.
/// @param x Optional numeric evidence.
/// @return CSV scalar.
std::string cell(std::optional<double> x) {
    return x ? number(*x) : "";
}

/// @brief Write a spreadsheet-friendly summary with empty cells for absent values.
/// @param rows Ordered CDMs and local assessments.
/// @return Header and one record per message.
std::string csv(std::span<const Row> rows) {
    std::ostringstream out;
    out << "message_id,created_utc,tca_utc,creation_gap_s,gap,tca_shift_s,miss_m,"
           "relative_speed_m_s,provider_pc,radius_m,local_miss_m,local_pc,pc_difference,status,"
           "primary_sigma_r_m,primary_sigma_t_m,primary_sigma_n_m,"
           "secondary_sigma_r_m,secondary_sigma_t_m,secondary_sigma_n_m\n";
    for (const auto& r : rows) {
        const auto& c = r.source;
        out << std::quoted(*c.header.message_id, '"', '"') << ','
            << pair::format_utc(c.header.creation_date) << ',' << pair::format_utc(c.tca) << ','
            << cell(r.creation_gap) << ',' << flag(r.gap) << ',' << cell(r.tca_shift) << ','
            << cell(r.miss) << ',' << cell(c.relative_speed_m_s) << ',' << c.pc_token.value_or("")
            << ',' << cell(r.radius) << ',' << (r.geometry ? number(r.geometry->miss_m) : "") << ','
            << cell(r.local_pc) << ',' << cell(r.difference) << ',' << r.status;
        for (const auto& body : c.objects) {
            if (const auto s = sigma(body))
                for (double x : *s)
                    out << ',' << number(x);
            else
                out << ",,,";
        }
        out << '\n';
    }
    return out.str();
}

/// @brief Show provider fields and their units before presenting the separate local estimate.
/// @param[out] out Accumulated console summary.
/// @param row One message and its analysis.
/// @param independent Whether the local calculation was requested.
void print(std::ostream& out, const Row& row, bool independent) {
    const auto& c = row.source;
    out << *c.header.message_id << "   " << c.header.originator << "   created "
        << pair::format_utc(c.header.creation_date) << '\n';
    if (row.creation_gap)
        out << "  Update after " << *row.creation_gap << " s"
            << (row.gap ? " (gap exceeds limit)" : "") << "   TCA shift " << *row.tca_shift
            << " s\n";
    out << "  TCA " << pair::format_utc(c.tca) << "   miss "
        << (row.miss ? number(*row.miss) + " m" : c.miss_token + " " + c.miss_unit);
    if (c.relative_speed_m_s) out << "   relative speed " << *c.relative_speed_m_s << " m/s";
    out << "\n  Provider Pc " << c.pc_token.value_or("unavailable");
    if (c.pc_method) out << " (" << *c.pc_method << ')';
    if (c.hbr_m) out << "   provider HBR " << *c.hbr_m << " m";
    out << '\n';
    for (const auto& b : c.objects) {
        out << "  " << b.catalog << ' ' << b.designator << " (" << b.name << ")   "
            << frame(b.frame) << "   ";
        if (const auto s = sigma(b))
            out << "RTN sigma " << (*s)[0] << " / " << (*s)[1] << " / " << (*s)[2] << " m";
        else
            out << "covariance unavailable";
        if (b.covariance_scale) out << "   unapplied scale " << *b.covariance_scale;
        out << '\n';
    }
    if (!independent) return;
    out << "  Local Pc (independent disk) ";
    if (row.local_pc)
        out << *row.local_pc;
    else
        out << "unavailable (" << row.status << ')';
    if (!row.radius)
        out << "   supply --radius-m";
    else
        out << "   radius " << *row.radius << " m";
    if (row.difference) out << "   local minus provider " << *row.difference;
    if (row.geometry)
        out << "\n  Local miss " << row.geometry->miss_m << " m   TCA correction "
            << row.geometry->offset_s << " s   relative speed " << row.geometry->speed_mps
            << " m/s";
    out << '\n';
}

/// @brief Describe just the requested calculations and the evidence needed for interpretation.
/// @param history Include revision association assumptions.
/// @param o Requested model and display options.
/// @return Selected lines of guidance.
std::vector<std::string> explain(bool history, const Options& o) {
    std::vector<std::string> notes;
    if (!o.explain) return notes;
    if (history)
        notes.emplace_back(
            "Updates follow provider creation time. Verify the pair and TCA identify one "
            "encounter. A time gap alone cannot establish a missing revision.");
    if (o.independent) {
        notes.emplace_back(
            "Local disk Pc uses independent Gaussian errors and the supplied RTN position "
            "covariance blocks without additional scaling. Check any provider scale factors.");
        notes.emplace_back(
            "Use matching GCRF or EME2000 states, both covariances and a combined radius. "
            "Straight-line projection requires at least 1 m/s and at most 1 s of TCA correction.");
        notes.emplace_back("Review radius, covariance conventions and methods before interpreting "
                           "local minus provider Pc.");
    } else
        notes.emplace_back("Provider Pc is optional. Request a local estimate with --independent "
                           "and --radius-m M after checking the model assumptions.");
    return notes;
}

/// @brief Keep console and published results consistent even when some revisions lack estimates.
/// @param o Output settings and history limits.
/// @param name Command name used for the output schema and filenames.
/// @param complete Whether every requested comparison succeeded.
/// @param report JSON fields containing the ordered rows and model choices.
/// @param table CSV summary for publication.
/// @param text Human-readable summary.
/// @param notes Interpretation and troubleshooting guidance.
/// @return Zero for a complete report or four for partial work.
int present(const Options& o, const std::string& name, bool complete, json::Object report,
            const std::string& table, const std::string& text,
            const std::vector<std::string>& notes) {
    report["schema"] = q("conjkit." + name + "/v1");
    report["version"] = q(CONJKIT_VERSION);
    report["command"] = q(name);
    report["complete"] = flag(complete);
    if (name == "history") {
        report["max_tca_shift_s"] = number(o.max_shift);
        report["max_gap_s"] = scalar(o.max_gap);
    }
    if (o.explain) {
        json::List encoded;
        for (const auto& note : notes)
            encoded.push_back(q(note));
        report["explanations"] = json::list(encoded);
    }
    const auto data = obj(report) + "\n";
    if (o.output)
        publish_report(*o.output, {{name + ".json", data}, {name + ".csv", table}}, data, o.html);
    if (o.json)
        std::cout << data;
    else {
        std::cout << text;
        if (!complete) std::cout << "Incomplete review\n";
        if (o.explain)
            for (const auto& note : notes)
                std::cout << note << '\n';
        if (o.output) std::cout << "\nResults in " << o.output->string() << '\n';
    }
    return complete ? 0 : 4;
}

/// @brief A dated pair input, with an explicit absolute origin for elapsed-second CSVs.
struct Prediction {
    Instant created;               ///< Creation time of the prediction in TAI.
    std::string file;              ///< Pair YAML path relative to the manifest.
    std::optional<Instant> origin; ///< Absolute epoch of t_s zero for this pair.
};

/// @brief Sort caller-supplied issuance times independently of filename and prediction time.
/// @param file Dated prediction list in YAML.
/// @return Strictly ordered references to pair files.
std::vector<Prediction> manifest(const fs::path& file) {
    const yaml::Document doc(file.string(), json::bytes(file));
    doc.root.object({"predictions"});
    std::vector<Prediction> list;
    for (const auto& item : doc.root["predictions"].list()) {
        item.object({"created_utc", "pair", "origin_utc"});
        Prediction p{pair::absolute_utc(item["created_utc"].text()), item["pair"].text(), {}};
        if (item.keys.contains("origin_utc"))
            p.origin = pair::absolute_utc(item["origin_utc"].text());
        list.push_back(std::move(p));
    }
    if (list.empty()) fail(2, "empty prediction history");
    std::ranges::sort(list, {}, &Prediction::created);
    for (std::size_t i = 1; i < list.size(); ++i)
        if (list[i].created == list[i - 1].created)
            fail(2, "ambiguous prediction creation time for " + list[i].file);
    return list;
}

/// @brief Require a unique, confirmed minimum before comparing prediction times or risks.
/// @param r One pair screening result.
/// @return Empty on a unique association or a specific reason for retaining candidates.
std::string_view obstacle(const pair_screen::Result& r) {
    if (r.visits.size() > 1) return "multiple_visits";
    if (!r.complete) return "incomplete_screen";
    if (r.visits.empty()) return "no_screening_visit";
    const auto& v = r.visits.front();
    if (!v.confirmed) return "unconfirmed_visit";
    if (!v.tca || !v.tca_offset_ns || !v.miss_m)
        return v.tca_reason.empty() ? "unresolved_minimum" : v.tca_reason;
    return {};
}

/// @brief Resolve predictions to a common absolute time, catching elapsed-second overflow.
/// @param t TCA estimate or bracket endpoint in the pair time scale.
/// @param p Dated pair with an optional elapsed-time origin.
/// @return Absolute TAI instant with a verified UTC label.
Instant absolute(Instant t, const Prediction& p) {
    if (p.origin) {
        // The offset table begins after the TAI epoch, so origins are strictly positive.
        if (t.tai_ns > std::numeric_limits<std::int64_t>::max() - p.origin->tai_ns)
            fail(2, "elapsed TCA out of range in " + p.file);
        t.tai_ns += p.origin->tai_ns;
    }
    if (!pair::utc_label(t)) fail(2, "TCA outside the UTC offset table in " + p.file);
    return t;
}

/// @brief Difference between UTC-table-covered instants in SI seconds.
/// @param a Starting TAI epoch.
/// @param b Ending TAI epoch.
/// @return Signed difference in seconds.
double seconds_between(Instant a, Instant b) {
    return std::chrono::duration<double>(std::chrono::nanoseconds{b.tai_ns - a.tai_ns}).count();
}

/// @brief Keep a prediction with no overlapping epochs while rejecting invalid source products.
/// @param a First decoded trajectory.
/// @param b Second decoded trajectory.
/// @param options Pair screening settings.
/// @return A normalized pair, or no value for an empty overlap.
std::optional<pair::Inputs> overlap(const pair::Product& a, const pair::Product& b,
                                    const pair::Options& options) {
    try {
        return pair::normalize_pair(a, b, options.max_gap);
    } catch (const Diagnostic& issue) {
        if (issue.code != 4) throw;
        return {};
    }
}

/// @brief Use the same pair engine as screen, retaining all candidate evidence on ambiguous rows.
/// @param o Manifest source, timing limits and report settings.
/// @return Zero for complete comparisons or four for unavailable work.
int predictions(const Options& o) {
    const auto revisions = manifest(*o.predictions);
    std::optional<Instant> earliest, latest, previous;
    std::array<std::string, 2> ids, source_ids;
    std::vector<pair::IdentityKeys> identities;
    std::ostringstream table, text;
    json::List records;
    bool complete = true;
    text << std::setprecision(10) << "Orbit prediction history   " << revisions.size()
         << " predictions in creation order\n";
    table << "message_id,created_utc,tca_utc,creation_gap_s,gap,tca_shift_s,miss_m,"
             "relative_speed_m_s,radius_m,local_pc,status\n";
    for (std::size_t i = 0; i < revisions.size(); ++i) {
        const auto& p = revisions[i];
        auto options = pair::read_pair(o.predictions->parent_path() / p.file);
        options.explain = o.explain;
        auto& objects = options.objects;
        std::error_code ec;
        if (fs::equivalent(objects[0].ephemeris, objects[1].ephemeris, ec))
            fail(2, "two distinct ephemerides required in " + p.file);
        const auto a = pair::read_product(objects[0], {}), b = pair::read_product(objects[1], {});
        if (a.id.empty() || b.id.empty()) fail(2, "set explicit CSV object IDs in " + p.file);
        const auto inputs = overlap(a, b, options);
        if (a.relative != p.origin.has_value())
            fail(2, "supply origin_utc only for elapsed t_s pairs in " + p.file);
        json::List bodies;
        for (std::size_t k = 0; k < 2; ++k) {
            const auto& body = objects[k];
            const auto& product = k ? b : a;
            const auto original =
                std::visit([](const auto& x) { return x.object_id; }, product.data);
            if (i && (ids[k] != body.id || source_ids[k] != original))
                fail(2, "different ordered object pair in " + p.file);
            if (product.identity.format == pair::ProductFormat::csv)
                identities.push_back({"csv", body.id, {}});
            else
                identities.push_back(product.identity.keys());
            ids[k] = body.id;
            source_ids[k] = original;
            bodies.push_back(obj({{"id", q(body.id)},
                                  {"frame", q(frame(*body.frame))},
                                  {"source_id", q(original)},
                                  {"sigma_rtn_m", "null"}}));
        }
        if (source_ids[0] == source_ids[1]) fail(2, "identical source objects in " + p.file);
        const auto screen = inputs ? pair::evaluate(options, *inputs) : pair_screen::Result{};
        const bool finished = inputs && pair::complete(options, screen);
        const auto created = *pair::utc_label(p.created);
        std::string_view status = inputs ? obstacle(screen) : "no_overlap";
        std::string plane = "null";
        std::optional<double> miss, speed, pc, radius, gap_s, shift;
        std::optional<Instant> tca;
        if (i) gap_s = seconds_between(revisions[i - 1].created, p.created);
        const bool gap = o.max_gap && gap_s && *gap_s > *o.max_gap;
        if (screen.combined) radius = screen.combined->meters;
        if (!finished || !status.empty() || gap) complete = false;
        if (status.empty()) {
            const auto& v = screen.visits.front();
            tca = absolute(pair::display_time(v), p);
            const auto low = absolute(v.tca->earliest(), p), high = absolute(v.tca->latest(), p);
            earliest = std::min(earliest.value_or(low), low);
            latest = std::max(latest.value_or(high), high);
            if (seconds_between(*earliest, *latest) > o.max_shift)
                fail(2, "prediction TCA span exceeds --max-tca-shift-s in " + p.file);
            if (previous) shift = seconds_between(*previous, *tca);
            miss = v.miss_m;
            speed = v.speed_mps;
            if (v.plane) plane = plane_json(*v.plane);
            if (v.pc) pc = v.pc->value;
            status = pc ? "estimated" : (v.pc_reason.empty() ? "geometry_only" : v.pc_reason);
        }
        previous = tca;
        const auto utc = tca ? *pair::utc_label(*tca) : "";
        records.push_back(obj(
            {{"message_id", q(p.file)},
             {"created_utc", q(created)},
             {"origin_utc", p.origin ? q(*pair::utc_label(*p.origin)) : "null"},
             {"tca_utc", tca ? q(utc) : "null"},
             {"creation_gap_s", scalar(gap_s)},
             {"gap", flag(gap)},
             {"tca_shift_s", scalar(shift)},
             {"objects", json::list(bodies)},
             {"miss_m", scalar(miss)},
             {"local_miss_m", scalar(miss)},
             {"relative_speed_m_s", scalar(speed)},
             {"radius_m", scalar(radius)},
             {"provider_pc", "null"},
             {"local_pc", scalar(pc)},
             {"status", q(status)},
             {"plane", plane},
             {"screen", inputs ? pair::serialize(options, *inputs, screen, finished) : "null"}}));
        table << std::quoted(p.file, '"', '"') << ',' << created << ',' << utc << ',' << cell(gap_s)
              << ',' << flag(gap) << ',' << cell(shift) << ',' << cell(miss) << ',' << cell(speed)
              << ',' << cell(radius) << ',' << cell(pc) << ',' << status << '\n';
        text << created << "   " << p.file << "   " << a.id << " / " << b.id << "   " << status;
        if (gap) text << "   gap exceeds limit";
        if (tca) text << "\n  TCA " << utc << "   miss " << *miss << " m";
        if (shift) text << "   TCA shift " << *shift << " s";
        if (pc) text << "   local Pc " << *pc;
        text << '\n';
    }
    // Resolve identifiers across all revisions. A later file may link earlier local IDs.
    const auto groups = pair::identity_groups(identities);
    for (std::size_t i = 0; i < groups.size(); ++i)
        if (groups[i] != i % 2)
            fail(2, "cannot verify the same ordered object pair in " + revisions[i / 2].file);
    return present(o, "history", complete,
                   {{"source", q("predictions")}, {"rows", json::list(records)}}, table.str(),
                   text.str(),
                   {"Creation times come from the manifest. Each pair YAML defines the screening "
                    "radius, motion inputs and probability model.",
                    "Only a single confirmed visit with a resolved minimum enters the comparison. "
                    "Check each saved screen for other candidates or coverage gaps."});
}
} // namespace

int messages(std::string_view command, std::span<const std::string> args) {
    const bool history = command == "history";
    if (args.size() == 1 && (args.front() == "--help" || args.front() == "-h")) {
        usage(history);
        return 0;
    }
    const auto o = parse(history, args);
    if (o.predictions) return predictions(o);
    std::vector<Row> rows;
    rows.reserve(o.files.size());
    for (const auto& file : o.files)
        rows.push_back(read_message(file, o, history));
    if (history) order(rows, o);
    bool complete = true;
    json::List records;
    for (auto& r : rows) {
        if (o.independent) r.status = estimate(r);
        if (r.gap || (o.independent && !r.local_pc)) complete = false;
        records.push_back(row_json(r));
    }
    json::Object result{{"source", q("cdm")},
                        {"rows", json::list(records)},
                        {"independent", flag(o.independent)},
                        {"radius_m", scalar(o.radius)},
                        {"local_method", o.independent ? q("conjkit.pc.disk") : "null"}};
    if (o.independent) {
        result["min_speed_mps"] = number(limits.min_speed_mps);
        result["max_abs_offset_s"] = number(limits.max_abs_offset_s);
        result["covariance_factors"] = "[1,1]";
    }
    std::ostringstream text;
    if (!o.json) {
        text << std::setprecision(10);
        if (history) text << "CDM history   " << rows.size() << " messages in creation order\n";
        for (const auto& r : rows)
            print(text, r, o.independent);
    }
    return present(o, std::string(command), complete, std::move(result), o.output ? csv(rows) : "",
                   text.str(), explain(history, o));
}
} // namespace conjkit::case_io
