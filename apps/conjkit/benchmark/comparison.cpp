/**
 * @file comparison.cpp
 * @brief Compare saved fleet events to a plain or gzip-compressed CSieve answer key.
 * @author Watson
 */
#include "benchmark/comparison.hpp"
#include "fleet/report.hpp"
#include "inputs/identity.hpp"
#include "benchmark/tracss.hpp"
#include <conjkit/digest.hpp>
#include <zlib.h>
#include <algorithm>
#include <array>
#include <memory>
#include <streambuf>

namespace conjkit::case_io::tracss {
namespace {
using namespace json;

/// @brief Recover the eligible source paths before matching any reference rows.
/// @param fleet Verified fleet summary.
/// @param events Saved detections, used to reconstruct older inventories when possible.
/// @return Distinct relative paths grouped by the normalized TraCSS ID.
AlternativeFiles alternative_files(const Value& fleet, std::span<const Event> events) {
    AlternativeFiles paths;
    if (fleet.HasMember("alternative_files")) {
        const auto& inventory = field(fleet, "alternative_files");
        if (!inventory.IsObject()) fail(Exit::input, "invalid fleet alternatives");
        for (const auto& entry : inventory.GetObject()) {
            const auto id = text(entry.name);
            if (id.empty() || id != pair::decimal_id(id) || !entry.value.IsArray() ||
                entry.value.Size() < 2)
                fail(Exit::input, "invalid fleet alternative ID or file list");
            auto& files = paths[id];
            for (const auto& value : entry.value.GetArray()) {
                const auto file = text(value);
                if (file.empty() || !files.insert(file).second)
                    fail(Exit::input, "invalid fleet alternative path");
            }
        }
        return paths;
    }
    // Earlier reports have no record of the names of trajectories without events.
    std::size_t seen{};
    for (const auto& event : events)
        for (unsigned side = 0; side < 2; ++side)
            seen += paths[std::string(pair::decimal_id(event.ids[side]))]
                        .insert(event.files[side])
                        .second;
    const auto count = index(fleet, "sources");
    if (count > index(fleet, "objects") && seen != count)
        fail(Exit::input, "rerun fleet to identify alternative trajectories without events");
    std::erase_if(paths, [](const auto& item) { return item.second.size() < 2; });
    return paths;
}

/// @brief Read either CSV encoding through zlib and hash each pass over the original CSV bytes.
class Reference final : public std::streambuf {
    std::unique_ptr<gzFile_s, decltype(&gzclose)> file_; ///< Owns the input descriptor.
    std::array<char, 65536> buffer_;                     ///< Decompressed CSV chunk.
    digest::Sha256 hash_;                                ///< Running checksum of the current pass.
    std::optional<digest::Hash> first_; ///< First-pass identity for checking the second pass.

    /// @brief Decompress the next chunk and check the gzip trailer for truncation.
    /// @return First character, or EOF for clean end of file.
    int_type underflow() override {
        const auto size = gzread(file_.get(), buffer_.data(), buffer_.size());
        if (size <= 0) {
            int err{};
            gzerror(file_.get(), &err);
            if (size < 0 || err != Z_OK) fail(Exit::input, "corrupt or truncated TraCSS key");
            return traits_type::eof();
        }
        hash_.update(std::as_bytes(std::span(buffer_.data(), std::size_t(size))));
        setg(buffer_.data(), buffer_.data(), buffer_.data() + size);
        return traits_type::to_int_type(*gptr());
    }

    /// @brief Restart after matching so the scores can be written in reference order.
    /// @param pos Only a rewind to the beginning is supported.
    /// @return Stream position after a successful rewind, or a failure indication.
    pos_type seekpos(pos_type pos, std::ios_base::openmode) override {
        if (pos != pos_type(0) || gzrewind(file_.get()) != 0) return pos_type(-1);
        first_ = hash_.finish();
        hash_ = {};
        setg(nullptr, nullptr, nullptr);
        return 0;
    }

  public:
    /// @brief Open one user-selected answer key.
    /// @param path Local CSV or gzip stream.
    explicit Reference(const Path& path)
        : file_(std::filesystem::is_regular_file(path) ? gzopen(path.string().c_str(), "rb")
                                                       : nullptr,
                gzclose) {
        if (!file_) fail(Exit::input, "cannot open TraCSS reference " + path.string());
    }

    /// @brief Verify both passes read identical bytes.
    /// @return SHA-256 of the decompressed CSV.
    std::string checksum() const {
        if (!first_ || *first_ != hash_.finish())
            fail(Exit::input, "TraCSS key changed during comparison");
        return digest::hex(*first_);
    }
};

/// @brief Retain the availability count and absolute error statistics for one observable.
struct Errors {
    std::size_t count{}; ///< Number of valid observations.
    double maximum{};    ///< Largest magnitude.
    double mean{};       ///< Running mean magnitude.
    double squares{};    ///< Sum of squares scaled by the current maximum squared.
    /// @brief Accumulate a finite measurement while avoiding overflow in its square.
    /// @param value Signed or unsigned error.
    void add(double value) {
        const auto x = std::abs(value);
        mean += (x - mean) / double(++count);
        if (x == 0) return;
        if (x > maximum) {
            const auto scale = maximum / x;
            squares = squares * scale * scale + 1;
            maximum = x;
        } else {
            const auto scale = x / maximum;
            squares += scale * scale;
        }
    }
    /// @brief Retain null statistics for an empty comparison.
    /// @return Serialized JSON metric.
    std::string summary() const {
        return obj(
            {{"count", std::to_string(count)},
             {"mean_abs", count ? number(mean) : "null"},
             {"max_abs", count ? number(maximum) : "null"},
             {"rms", count ? number(maximum * std::sqrt(squares / double(count))) : "null"}});
    }
};

/// @brief Escape a text cell with RFC 4180 quoting.
/// @param value Unescaped identifier or diagnostic.
/// @return One CSV field.
std::string cell(std::string_view value) {
    if (value.find_first_of(",\"\r\n") == std::string_view::npos) return std::string(value);
    std::string result = "\"";
    for (const char ch : value) {
        result += ch;
        if (ch == '"') result += ch;
    }
    return result + '"';
}

/// @brief Report fields sharing an identical name in CSV and aggregated JSON.
constexpr std::array names{"dt_ms",
                           "miss_error_m",
                           "speed_error_mps",
                           "position_error_1_m",
                           "velocity_error_1_mps",
                           "covariance_error_1_m2",
                           "covariance_relative_error_1",
                           "position_error_2_m",
                           "velocity_error_2_mps",
                           "covariance_error_2_m2",
                           "covariance_relative_error_2",
                           "pc_abs_error",
                           "pc_rel_error"};
/// @brief Diagnostic Pc boundaries, inclusive on the upper side.
constexpr std::array cutoffs{1e-8, 1e-7, 1e-6, 1e-4};
} // namespace

json::Object benchmark_fleet(const Settings& settings,
                             const std::function<void(std::string_view)>& out) {
    std::vector<Event> events;
    const auto summary = load_summary(settings.folder, &events);
    const auto fleet = parse(summary);
    if (boolean(fleet, "relative") || str(fleet, "frame") != "EME2000")
        fail(Exit::usage, "TraCSS comparison requires UTC fleet inputs in EME2000");
    Reference bytes(settings.reference);
    std::istream key(&bytes);
    std::array<Errors, names.size()> errors{};
    std::array<std::size_t, cutoffs.size()> local_only{}, reference_only{};
    std::size_t matched{}, missing{}, extra{}, criteria_mismatches{}, flips{}, no_local{},
        no_reference{};
    List sample;
    std::string header = "status,conj_id,obj1,obj2";
    for (const auto name : names)
        header += "," + std::string(name);
    out(header + ",criteria_match,reference_pc,actual_pc,pc_threshold_flip,pc_reason,reference_tai_"
                 "ns,actual_tai_ns,combined_radius_m,reference_file_1,reference_file_2,"
                 "actual_file_1,actual_file_2,reference_criteria_1,reference_criteria_2,"
                 "actual_criteria_1,actual_criteria_2\n");
    const auto alternatives = alternative_files(fleet, events);
    compare(key, events, alternatives, settings.tolerance, settings.scale, [&](const Row& row) {
        const auto *a = row.actual, *r = row.reference;
        const auto& ids = r ? r->ids : a->ids;
        const auto status = !r ? "extra" : !a ? "missing" : "matched";
        std::array<std::optional<double>, names.size()> values{};
        constexpr std::optional<double> no_pc;
        const auto& actual = a ? a->pc : no_pc;
        const auto& reference = r ? r->pc : no_pc;
        bool flip = false;
        if (!r)
            ++extra;
        else if (!a)
            ++missing;
        else {
            ++matched;
            if (!row.criteria_match) ++criteria_mismatches;
            if (!reference)
                ++no_reference;
            else if (!actual)
                ++no_local;
            else {
                for (std::size_t i = 0; i < cutoffs.size(); ++i) {
                    const auto above = *actual >= cutoffs[i];
                    if (above == (*reference >= cutoffs[i])) continue;
                    flip = true;
                    ++(above ? local_only : reference_only)[i];
                }
                if (flip) ++flips;
            }
            values = {row.dt_ms,
                      row.miss_error_m,
                      row.speed_error_mps,
                      row.position_error_m[0],
                      row.velocity_error_mps[0],
                      row.covariance_error_m2[0],
                      row.covariance_relative_error[0],
                      row.position_error_m[1],
                      row.velocity_error_mps[1],
                      row.covariance_error_m2[1],
                      row.covariance_relative_error[1],
                      row.pc_abs_error,
                      row.pc_rel_error};
        }
        std::string line =
            std::string(status) + "," + cell(row.conj_id) + "," + cell(ids[0]) + "," + cell(ids[1]);
        for (std::size_t i = 0; i < values.size(); ++i) {
            line += ',';
            if (values[i]) {
                errors[i].add(*values[i]);
                line += number(*values[i]);
            }
        }
        line += "," + (r && a ? flag(row.criteria_match) : "") + "," +
                (reference ? number(*reference) : "") + "," + (actual ? number(*actual) : "") +
                "," + (actual && reference ? flag(flip) : "") + "," +
                (a ? cell(reason_name(a->pc_reason)) : "") + "," +
                (r ? std::to_string(r->tca.tai_ns) : "") + "," +
                (a ? std::to_string(a->tca.tai_ns) : "") + "," +
                (a && a->combined_radius_m ? number(*a->combined_radius_m) : "");
        for (const auto* e : {r, a})
            for (unsigned side = 0; side < 2; ++side)
                line += "," + (e ? cell(e->files[side]) : "");
        for (const auto* e : {r, a})
            for (unsigned side = 0; side < 2; ++side)
                line += "," + (e ? flag(e->criteria[side]) : "");
        line += '\n';
        out(line);
        if (sample.size() < 100)
            sample.push_back(obj({{"status", q(status)},
                                  {"conj_id", q(row.conj_id)},
                                  {"obj1", q(ids[0])},
                                  {"obj2", q(ids[1])},
                                  {"dt_ms", values[0] ? number(*values[0]) : "null"},
                                  {"miss_error_m", values[1] ? number(*values[1]) : "null"},
                                  {"reference_pc", reference ? number(*reference) : "null"},
                                  {"actual_pc", actual ? number(*actual) : "null"}}));
    });
    Object metrics;
    for (std::size_t i = 0; i < names.size(); ++i)
        metrics[names[i]] = errors[i].summary();
    List thresholds;
    for (std::size_t i = 0; i < cutoffs.size(); ++i)
        thresholds.push_back(obj({{"threshold", number(cutoffs[i])},
                                  {"above_only_local", std::to_string(local_only[i])},
                                  {"above_only_reference", std::to_string(reference_only[i])}}));
    return {{"schema", q("conjkit.benchmark.v1")},
            {"start", q(str(fleet, "start"))},
            {"stop", q(str(fleet, "stop"))},
            {"require_full_coverage", flag(boolean(fleet, "require_full_coverage"))},
            {"clipped", std::to_string(index(fleet, "clipped"))},
            {"outside_window", std::to_string(index(fleet, "outside_window"))},
            {"excluded_od_age", std::to_string(index(fleet, "excluded_od_age"))},
            {"no_overlap_pairs",
             fleet.HasMember("no_overlap_pairs") ? dump(field(fleet, "no_overlap_pairs")) : "null"},
            {"sample", list(sample)},
            {"metrics", obj(metrics)},
            {"thresholds", list(thresholds)},
            {"reference_csv_sha256", q(bytes.checksum())},
            {"fleet_summary_sha256", q(digest::hex(digest::sha256(summary)))},
            {"match_window_s", number(settings.tolerance)},
            {"covariance_units", settings.scale ? q(*settings.scale == 1 ? "m2" : "km2") : "null"},
            {"matched", std::to_string(matched)},
            {"missing", std::to_string(missing)},
            {"extra", std::to_string(extra)},
            {"criteria_mismatches", std::to_string(criteria_mismatches)},
            {"pc_compared", std::to_string(matched - no_local - no_reference)},
            {"pc_missing_local", std::to_string(no_local)},
            {"pc_missing_reference", std::to_string(no_reference)},
            {"pc_threshold_flips", std::to_string(flips)},
            {"complete", flag(boolean(fleet, "complete") && !no_local)}};
}
} // namespace conjkit::case_io::tracss
