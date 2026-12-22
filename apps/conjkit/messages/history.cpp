/**
 * @file history.cpp
 * @brief Order CDM revisions and compare dated orbit predictions for one conjunction.
 * @author Watson
 */
#include "messages/messages.hpp"
#include "messages/revisions.hpp"
#include "inputs/identity.hpp"
#include "inputs/trajectory.hpp"
#include "inputs/types.hpp"
#include "screening/options.hpp"
#include "screening/report.hpp"
#include "screening/screen.hpp"
#include "viewer/viewer.hpp"
#include "json.hpp"
#include "yaml_fields.hpp"
#include <conjkit/io/products.hpp>
#include <conjkit/pair_screen.hpp>
#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

namespace conjkit::case_io {
namespace {
namespace fs = std::filesystem;
using json::fail;
using json::flag;
using json::number;
using json::obj;
using json::q;

using revision::cell;
using revision::frame;
using revision::Options;
using revision::plane_json;
using revision::Report;
using revision::Row;
using revision::scalar;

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
        if (!seen.insert(key).second) fail(Exit::usage, "duplicate option " + key);
        const auto value = [&]() -> const std::string& {
            if (++i == args.size() || args[i].empty() || args[i].starts_with("--"))
                fail(Exit::usage, "missing value for " + key);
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
            fail(Exit::usage, "unknown option " + key);
    }
    if (o.html && !o.output) fail(Exit::usage, "--html requires --out NEW_DIR");
    if (o.predictions) {
        if (!o.files.empty() || o.independent || o.radius)
            fail(Exit::usage,
                 "--predictions takes no CDMs, set radii and dependence in each pair YAML");
        return o;
    }
    if (!history && o.files.size() != 1) fail(Exit::usage, "supply one CDM file");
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
    if (o.files.empty())
        fail(Exit::usage, "supply CDM files or a directory containing .cdm, .kvn or .xml");
    return o;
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
            fail(Exit::usage, prefix + "different originator");
        for (std::size_t k = 0; k < 2; ++k) {
            const auto& a = first.objects[k];
            const auto& b = c.objects[k];
            if (a.catalog != b.catalog || a.designator != b.designator ||
                a.international_designator != b.international_designator)
                fail(Exit::usage, prefix + "different ordered object pair");
        }
        if (previous.header.creation_date == c.header.creation_date)
            fail(Exit::usage, prefix + "duplicate or ambiguous creation time with " +
                                  *previous.header.message_id);
        earliest = std::min(earliest, c.tca);
        latest = std::max(latest, c.tca);
        if (elapsed(earliest, latest) > o.max_shift)
            fail(Exit::usage,
                 prefix + "TCA span exceeds --max-tca-shift-s, check for mixed encounters");
        row.creation_gap = elapsed(previous.header.creation_date, c.header.creation_date);
        row.tca_shift = elapsed(previous.tca, c.tca);
        row.gap = o.max_gap && *row.creation_gap > *o.max_gap;
    }
}

/// @brief Keep console and published results consistent even when some revisions lack estimates.
/// @param o Output settings and history limits.
/// @param name Command name used for the output schema and filenames.
/// @param result Report fields, summaries and completeness status.
/// @return Zero for a complete report or four for partial work.
Exit present(const Options& o, const std::string& name, Report result) {
    auto& [complete, report, table, text, notes] = result;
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
    return complete ? Exit::success : Exit::incomplete;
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
    if (list.empty()) fail(Exit::usage, "empty prediction history");
    std::ranges::sort(list, {}, &Prediction::created);
    for (std::size_t i = 1; i < list.size(); ++i)
        if (list[i].created == list[i - 1].created)
            fail(Exit::usage, "ambiguous prediction creation time for " + list[i].file);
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
        return v.tca_reason == pair_screen::Reason::none ? "unresolved_minimum"
                                                         : reason_name(v.tca_reason);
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
            fail(Exit::usage, "elapsed TCA out of range in " + p.file);
        t.tai_ns += p.origin->tai_ns;
    }
    if (!pair::utc_label(t)) fail(Exit::usage, "TCA outside the UTC offset table in " + p.file);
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
        if (issue.code != Exit::incomplete) throw;
        return {};
    }
}

/// @brief Use the same pair engine as screen, retaining all candidate evidence on ambiguous rows.
/// @param o Manifest source, timing limits and report settings.
/// @return Ordered predictions, including candidates without a unique closest approach.
Report predictions(const Options& o) {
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
            fail(Exit::usage, "two distinct ephemerides required in " + p.file);
        const auto a = pair::read_product(objects[0], {}), b = pair::read_product(objects[1], {});
        if (a.id.empty() || b.id.empty())
            fail(Exit::usage, "set explicit CSV object IDs in " + p.file);
        const auto inputs = overlap(a, b, options);
        if (a.relative != p.origin.has_value())
            fail(Exit::usage, "supply origin_utc only for elapsed t_s pairs in " + p.file);
        json::List bodies;
        for (std::size_t k = 0; k < 2; ++k) {
            const auto& body = objects[k];
            const auto& product = k ? b : a;
            const auto original =
                std::visit([](const auto& x) { return x.object_id; }, product.data);
            if (i && (ids[k] != body.id || source_ids[k] != original))
                fail(Exit::usage, "different ordered object pair in " + p.file);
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
        if (source_ids[0] == source_ids[1])
            fail(Exit::usage, "identical source objects in " + p.file);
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
                fail(Exit::usage, "prediction TCA span exceeds --max-tca-shift-s in " + p.file);
            if (previous) shift = seconds_between(*previous, *tca);
            miss = v.miss_m;
            speed = v.speed_mps;
            if (v.plane) plane = plane_json(*v.plane);
            if (v.pc) pc = v.pc->value;
            status = pc                                         ? "estimated"
                     : v.pc_reason == pair_screen::Reason::none ? "geometry_only"
                                                                : reason_name(v.pc_reason);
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
            fail(Exit::usage,
                 "cannot verify the same ordered object pair in " + revisions[i / 2].file);
    return {complete,
            {{"source", q("predictions")}, {"rows", json::list(records)}},
            table.str(),
            text.str(),
            {"Creation times come from the manifest. Each pair YAML defines the screening "
             "radius, motion inputs and probability model.",
             "Only a single confirmed visit with a resolved minimum enters the comparison. "
             "Check each saved screen for other candidates or coverage gaps."}};
}
} // namespace

Exit messages(std::string_view command, std::span<const std::string> args) {
    const bool history = command == "history";
    if (args.size() == 1 && (args.front() == "--help" || args.front() == "-h")) {
        usage(history);
        return Exit::success;
    }
    const auto o = parse(history, args);
    if (o.predictions) return present(o, "history", predictions(o));
    std::vector<Row> rows;
    rows.reserve(o.files.size());
    for (const auto& file : o.files)
        rows.push_back(revision::read_message(file, o, history));
    if (history) order(rows, o);
    return present(o, std::string(command), revision::cdm_report(rows, o, history));
}
} // namespace conjkit::case_io
