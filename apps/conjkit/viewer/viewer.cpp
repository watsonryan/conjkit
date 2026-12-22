/**
 * @file viewer.cpp
 * @brief Verify saved products and embed self-contained data in an offline HTML report.
 * @author Watson
 */
#include "viewer/viewer.hpp"
#include "fleet/report.hpp"
#include "study/reports.hpp"
#include "resources.hpp"
#include <conjkit/scaling.hpp>
#include <array>
#include <cerrno>
#include <iostream>
#if defined(__APPLE__) || defined(__linux__)
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef __APPLE__
#include <crt_externs.h>
#endif
#endif

namespace conjkit::case_io {
namespace {
using namespace json;

/// @brief Add a fixed-mean sweep of the actual projected covariance for the selected encounter.
/// @param[in,out] visit Visit or CDM record with projected moments.
/// @param radius Combined hard-body radius in meters.
/// @param pool Allocator of the containing JSON document.
void sweep_visit(Value& visit, double radius, Document::AllocatorType& pool) {
    if (!visit.IsObject() || !visit.HasMember("plane") || visit["plane"].IsNull()) return;
    const auto& p = visit["plane"];
    const auto mean = array(p, "mean_m");
    if (mean.Size() != 2) fail(Exit::input, "invalid plane mean");
    const pc::Plane model{{real(mean[0]), real(mean[1])},
                          real(field(p, "xx_m2")),
                          real(field(p, "xy_m2")),
                          real(field(p, "yy_m2"))};
    std::array<double, 33> factors{};
    for (std::size_t i = 0; i < factors.size(); ++i)
        factors[i] = std::exp2(double(i) / 4. - 4.);
    std::array<scaling::Sample, 33> samples{};
    const auto study = scaling::sweep(model, HardBodyRadius{radius}, factors, samples);
    if (!study) return;
    if (study->nominal) {
        Value sigma(rapidjson::kArrayType);
        for (const auto value : study->nominal->sigma_m)
            sigma.PushBack(value, pool);
        visit.AddMember("principal_sigma_m", sigma, pool);
    }
    Value curve(rapidjson::kArrayType);
    for (const auto& sample : samples) {
        Value row(rapidjson::kArrayType);
        row.PushBack(sample.multiplier, pool);
        if (sample.estimate)
            row.PushBack(sample.estimate->probability, pool);
        else
            row.PushBack(Value{}, pool);
        curve.PushBack(row, pool);
    }
    visit.AddMember("sweep", curve, pool);
}

/// @brief Prepare all usable encounter planes for one pair.
/// @param[in,out] pair Pair report to augment where the projected covariance is available.
/// @param pool Allocator of the containing JSON document.
void sensitivity(Value& pair, Document::AllocatorType& pool) {
    if (!pair.IsObject() || !pair.HasMember("visits") || !pair.HasMember("combined_radius_m") ||
        pair["combined_radius_m"].IsNull())
        return;
    const auto radius = real(pair["combined_radius_m"]);
    if (!pair["visits"].IsArray()) fail(Exit::input, "invalid encounter list");
    for (auto& visit : pair["visits"].GetArray())
        sweep_visit(visit, radius, pool);
}

/// @brief Encode JSON inside a non-executable script element, escaping all HTML delimiters.
/// @param payload Serialized scientific report.
/// @return Standalone HTML document with embedded report data.
std::string interactive(const std::string& payload) {
    auto doc = parse(payload);
    if (!doc.IsObject()) fail(Exit::input, "expected results object");
    if (doc.HasMember("schema") && str(doc, "schema") == "conjkit.trajectory-mc/v1") {
        const auto& interval = field(doc, "interval");
        if (!interval.IsNull() &&
            (!boolean(doc, "iid") || !interval.IsArray() || interval.Size() != 2))
            fail(Exit::input, "invalid trial confidence interval");
        for (const auto& trial : array(doc, "results")) {
            const auto& hit = field(trial, "hit");
            if (!hit.IsNull() && !hit.IsBool()) fail(Exit::input, "invalid trial outcome");
        }
    } else if (doc.HasMember("results")) {
        if (!doc["results"].IsArray()) fail(Exit::input, "invalid results list");
        for (auto& row : doc["results"].GetArray()) {
            if (!row.IsObject()) fail(Exit::input, "invalid catalog record");
            for (auto key : {"nominal", "proposed"})
                if (row.HasMember(key)) sensitivity(row[key], doc.GetAllocator());
        }
    } else if (doc.HasMember("rows")) {
        if (!doc["rows"].IsArray()) fail(Exit::input, "invalid message list");
        for (auto& row : doc["rows"].GetArray()) {
            if (!row.IsObject()) fail(Exit::input, "invalid message record");
            if (row.HasMember("screen") && row["screen"].IsObject())
                sensitivity(row["screen"], doc.GetAllocator());
            else if (row.HasMember("radius_m") && row["radius_m"].IsNumber())
                sweep_visit(row, real(row["radius_m"]), doc.GetAllocator());
        }
    } else
        sensitivity(doc, doc.GetAllocator());
    std::string data;
    for (const char c : dump(doc)) {
        if (c == '<')
            data += "\\u003c";
        else if (c == '>')
            data += "\\u003e";
        else if (c == '&')
            data += "\\u0026";
        else
            data += c;
    }
    std::string html = resources::viewer;
    const std::string marker = "__CONJKIT_DATA__";
    html.replace(html.find(marker), marker.size(), data);
    return html;
}
} // namespace

void publish_report(const json::Path& directory, json::Object files, const std::string& data,
                    bool html) {
    Publication tx(directory);
    if (html) files.emplace("index.html", interactive(data));
    tx.commit(files);
}

std::string render_report(const json::Path& directory) {
    if (std::filesystem::exists(directory / "fleet.json") ||
        std::filesystem::exists(directory / "benchmark.json"))
        return tracss::render(tracss::load_summary(directory));
    if (std::filesystem::exists(directory / "manifest.json"))
        return reports::render(load(directory));
    const auto sums = parse(bytes(directory / "checksums.json"));
    if (!sums.IsObject()) fail(Exit::input, "invalid checksum inventory");
    // Only read known filenames. Do not interpret a manifest key as a path.
    for (auto name : {"screen", "pc", "catalog", "comparison", "cdm", "history"}) {
        const auto file = std::string(name) + ".json";
        if (!sums.HasMember(file.c_str())) continue;
        const bool trajectory = file == "pc.json" && sums.HasMember("summary.csv");
        const bool pair = file == "screen.json" || (file == "pc.json" && !trajectory);
        const bool messages = file == "cdm.json" || file == "history.json";
        const auto csv = pair       ? "encounters.csv"
                         : messages ? std::string(name) + ".csv"
                                    : "summary.csv";
        std::vector<std::string> names{file, csv};
        if (pair) names.push_back("range.svg");
        if (sums.HasMember("index.html")) names.push_back("index.html");
        if (sums.MemberCount() != names.size())
            fail(Exit::input, "unexpected report checksum inventory");
        std::string data;
        for (const auto& path : names) {
            auto content = bytes(directory / path);
            if (hash(content) != str(sums, path.c_str()))
                fail(Exit::input, "checksum mismatch for " + path);
            if (path == file) data = std::move(content);
        }
        const auto type = trajectory                  ? "trajectory-mc"
                          : file == "catalog.json"    ? "catalog-screen"
                          : file == "comparison.json" ? "compare-trajectories"
                                                      : name;
        if (str(parse(data), "schema") != "conjkit."s + type + "/v1")
            fail(Exit::input, "unsupported report schema");
        return interactive(data);
    }
    fail(Exit::input, "unrecognized report directory");
}

void open_report(const json::Path& document) {
#if defined(__APPLE__) || defined(__linux__)
    auto file = std::filesystem::absolute(document).string();
#if defined(__APPLE__)
    std::string program = "/usr/bin/open";
    auto env = *_NSGetEnviron();
#else
    std::string program = "xdg-open";
    auto env = environ;
#endif
    char* arguments[]{program.data(), file.data(), nullptr};
    pid_t child{};
    if (posix_spawnp(&child, program.c_str(), nullptr, nullptr, arguments, env) == 0) {
        int status{};
        pid_t result;
        do
            result = waitpid(child, &status, 0);
        while (result < 0 && errno == EINTR);
        if (result == child && WIFEXITED(status) && !WEXITSTATUS(status)) return;
    }
#endif
    json::fail(Exit::output, "saved report, could not open " + document.string());
}
Exit render_command(std::span<const std::string> args) {
    const auto size = args.size();
    if (size == 4 && args[2] == "--out") {
        auto html = render_report(args[1]);
        Publication(args[3]).commit({{"index.html", std::move(html)}}, false);
        return Exit::success;
    }
    if (size == 2 && args[1] == "--help") {
        std::cout << "conjkit render DIR --out NEW_DIR [--open]     Render a saved study, "
                     "trajectory or CDM report\n";
        return Exit::success;
    }
    fail(Exit::usage, "invalid arguments, use conjkit --help");
}
} // namespace conjkit::case_io
