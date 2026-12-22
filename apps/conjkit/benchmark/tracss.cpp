/**
 * @file tracss.cpp
 * @brief Read TraCSS CSieve reference rows and compare independent fleet events in SI.
 * @author Watson
 */
#include "benchmark/tracss.hpp"
#include "json.hpp"
#include "inputs/trajectory.hpp"

#include <conjkit/encounter.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <tuple>
#include <unordered_set>

namespace conjkit::case_io::tracss {
namespace {
using json::fail;
/// @brief A field borrowed until the next CSV record.
using Text = std::string_view;
/// @brief Omitted column or unmatched row.
constexpr auto absent = Text::npos;
/// @brief Two source identifiers in canonical object order.
using Names = std::array<Text, 2>;

/// @brief Remove surrounding padding, including the CR from CRLF input.
/// @param field Original cell contents.
/// @return Unpadded field.
Text trim(Text field) {
    const auto begin = field.find_first_not_of(" \r\t");
    return begin == absent ? Text{}
                           : field.substr(begin, field.find_last_not_of(" \r\t") - begin + 1);
}

/// @brief Decode one record at a time. Quoting may include commas and doubled quotes.
struct Csv {
    std::string line;        ///< Owns the bytes referenced by cells.
    std::vector<Text> cells; ///< Current row, in header order.
    std::size_t number{};    ///< Physical line number for diagnostics.

    /// @brief Reject a record without silently skipping it.
    /// @param message Diagnostic detail for the current line.
    [[noreturn]] void invalid(Text message) const {
        fail(Exit::usage, "TraCSS CSV line " + std::to_string(number) + " " + std::string(message));
    }

    /// @brief Split the next nonblank line without assuming fixed column order.
    /// @param input Uncompressed CSV bytes.
    /// @return True for a complete row or false at normal EOF.
    bool read(std::istream& input) {
        cells.clear();
        do {
            if (!std::getline(input, line)) {
                if (!input.eof() || input.bad()) fail(Exit::input, "cannot read TraCSS CSV");
                return false;
            }
            if (++number == 1 && line.starts_with("\xef\xbb\xbf")) line.erase(0, 3);
            if (line.find('\0') != absent) invalid("unexpected NUL");
        } while (trim(line).empty());
        std::size_t i{};
        for (;;) {
            while (i < line.size() && (line[i] == ' ' || line[i] == '\t'))
                ++i;
            if (i < line.size() && line[i] == '"') {
                const auto start = ++i;
                auto out = start;
                for (;;) {
                    if (i == line.size()) invalid("unterminated quoted field");
                    const char c = line[i++];
                    if (c == '"') {
                        if (i == line.size() || line[i] != '"') break;
                        ++i;
                    }
                    line[out++] = c;
                }
                cells.push_back(trim(Text(line).substr(start, out - start)));
                while (i < line.size() && (line[i] == ' ' || line[i] == '\t' || line[i] == '\r'))
                    ++i;
                if (i < line.size() && line[i] != ',') invalid("text after quoted field");
            } else {
                const auto start = i;
                while (i < line.size() && line[i] != ',') {
                    if (line[i] == '"') invalid("misplaced quote");
                    ++i;
                }
                cells.push_back(trim(Text(line).substr(start, i - start)));
            }
            if (i == line.size()) return true;
            ++i;
        }
    }

    /// @brief Read a cell, distinguishing missing values from numeric zero.
    /// @param index Header index, or absent.
    /// @return Empty text for NULL, blank or omitted columns.
    Text get(std::size_t index) const {
        if (index == absent) return {};
        const auto value = cells[index];
        return value == "NULL" || value == "null" ? Text{} : value;
    }

    /// @brief Require a finite decimal value and convert to SI.
    /// @param index Header index.
    /// @param scale Unit conversion factor.
    /// @return Value in requested units.
    double real(std::size_t index, double scale = 1) const {
        const auto text = get(index);
        if (text.empty() || text.find_first_not_of("0123456789.+-eE") != absent)
            invalid("expected decimal in column " + std::to_string(index + 1));
        // Convert under the classic locale. The process locale may write a decimal comma.
        std::istringstream in{std::string(text)};
        in.imbue(std::locale::classic());
        double parsed{};
        in >> parsed;
        const bool tiny = parsed != 0. && std::abs(parsed) <= std::numeric_limits<double>::min();
        const double value = parsed * scale;
        const auto mantissa = text.substr(0, text.find_first_of("eE"));
        if (in.bad() || !in.eof() || (in.fail() && !tiny) || !std::isfinite(value) ||
            (parsed == 0. && mantissa.find_first_of("123456789") != absent))
            invalid("invalid or out-of-range number in column " + std::to_string(index + 1));
        return value;
    }
};

/// @brief Map upper-triangle coordinates and Cartesian components by name.
struct Columns {
    std::map<std::string, std::size_t, std::less<>> fields; ///< Case-insensitive ASCII names.
    std::size_t run;                                        ///< Optional screening run identifier.
    std::size_t conjunction;                                ///< Unique ID within this run.
    std::size_t epoch;                                      ///< UTC closest approach.
    std::size_t miss;                                       ///< Minimum distance in km.
    std::size_t speed;                                      ///< Relative speed in km/s.
    std::size_t pc;                                         ///< Optional probability of collision.
    std::array<std::size_t, 2> ids;                         ///< Satellite designators.
    std::array<std::size_t, 2> files;                       ///< Optional ephemeris file names.
    std::array<std::size_t, 2> criteria;                    ///< Directional screening flags.
    std::array<std::array<std::size_t, 6>, 2> state{};      ///< Cartesian X,Y,Z,VX,VY,VZ.
    std::array<std::array<std::size_t, 6>, 2> cov{};        ///< UVW position triangle by row.

    /// @brief Locate a Table 5 column and allow optional fields to be absent.
    /// @param name Lowercase column name.
    /// @param required Whether this field must be present.
    /// @return Index or absent for an omitted optional column.
    std::size_t index(Text name, bool required = true) const {
        const auto it = fields.find(name);
        if (it != fields.end()) return it->second;
        if (required) fail(Exit::usage, "missing TraCSS column " + std::string(name));
        return absent;
    }

    /// @brief Bind the names in Table 5. Partial coordinate blocks are ambiguous.
    /// @param header Input header.
    explicit Columns(const Csv& header) {
        for (auto name : header.cells) {
            std::string key(name);
            for (auto& c : key)
                if (c >= 'A' && c <= 'Z') c += 'a' - 'A';
            if (key.empty() || !fields.emplace(key, fields.size()).second)
                header.invalid("missing or duplicate column name");
        }
        run = index("run_id", false);
        conjunction = index("conj_id");
        epoch = index("epoch");
        miss = index("min_range");
        speed = index("vrel");
        pc = index("prob", false);
        constexpr std::array axes{"x", "y", "z", "vx", "vy", "vz"};
        constexpr std::array numeric{"11", "12", "13", "22", "23", "33"};
        constexpr std::array zero{"00", "01", "02", "11", "12", "22"};
        constexpr std::array xyz{"xx", "xy", "xz", "yy", "yz", "zz"};
        constexpr std::array uvw{"uu", "uv", "uw", "vv", "vw", "ww"};
        for (unsigned n = 0; n < 2; ++n) {
            const auto id = std::to_string(n + 1);
            ids[n] = index("obj" + id);
            files[n] = index("obj" + id + "_file", false);
            criteria[n] = index("met_criteria" + id, false);
            const auto prefix = "c" + id + "_";
            const auto& suffix = index(prefix + "00", false) != absent   ? zero
                                 : index(prefix + "xx", false) != absent ? xyz
                                 : index(prefix + "uu", false) != absent ? uvw
                                                                         : numeric;
            for (unsigned j = 0; j < 6; ++j) {
                state[n][j] = index(axes[j] + id, false);
                cov[n][j] = index(prefix + suffix[j], false);
            }
            for (const auto* block : {&state[n], &cov[n]}) {
                const auto missing = std::ranges::count(*block, absent);
                if (missing != 0 && missing != 6)
                    header.invalid("partial state or covariance columns");
            }
        }
        if ((files[0] == absent) != (files[1] == absent) ||
            (criteria[0] == absent) != (criteria[1] == absent))
            header.invalid(
                "provide both object files and both directional flags or omit each pair");
    }
};

/// @brief Parse the UTC epoch independently of the lower-resolution Julian date.
/// @param token ISO calendar or ordinal timestamp, optionally with a space in place of T.
/// @return TAI nanoseconds.
Instant epoch(Text token) {
    if (token.ends_with("+00:00"))
        token.remove_suffix(6);
    else if (token.ends_with("+0000"))
        token.remove_suffix(5);
    else if (token.ends_with("+00"))
        token.remove_suffix(3);
    std::string value(token);
    if (value.size() > 10 && value[10] == ' ') value[10] = 'T';
    return pair::absolute_utc(value);
}

/// @brief Decode the observable fields for one reference event.
/// @param csv Current row.
/// @param col Header indices.
/// @param scale UVW covariance multiplier to m² when known.
/// @param[out] state_present Per-object state availability.
/// @return Inertial SI reference data.
Event decode(const Csv& csv, const Columns& col, std::optional<double> scale,
             std::array<bool, 2>& state_present) {
    Event result{};
    result.tca = epoch(csv.get(col.epoch));
    result.miss_m = csv.real(col.miss, 1000);
    result.speed_mps = csv.real(col.speed, 1000);
    if (result.miss_m < 0 || result.speed_mps < 0) csv.invalid("negative miss distance or speed");
    if (!csv.get(col.pc).empty()) {
        result.pc = csv.real(col.pc);
        if (*result.pc < 0 || *result.pc > 1) csv.invalid("probability outside [0,1]");
    }
    for (unsigned n = 0; n < 2; ++n) {
        result.ids[n] = csv.get(col.ids[n]);
        result.files[n] = csv.get(col.files[n]);
        const auto criteria = col.criteria[n] == absent ? Text{"1"} : csv.get(col.criteria[n]);
        if (criteria != "0" && criteria != "1") csv.invalid("expected 0 or 1 for met_criteria");
        result.criteria[n] = criteria == "1";
        auto& state = result.states[n];
        const auto populated = [&](auto& block) {
            const auto count =
                std::ranges::count_if(block, [&](auto index) { return !csv.get(index).empty(); });
            if (count != 0 && count != 6)
                csv.invalid("incomplete state or UVW position covariance");
            return count == 6;
        };
        if ((state_present[n] = populated(col.state[n]))) {
            for (unsigned j = 0; j < 3; ++j) {
                state.position_m[j] = csv.real(col.state[n][j], 1000);
                state.velocity_mps[j] = csv.real(col.state[n][j + 3], 1000);
            }
        }
        if (populated(col.cov[n]) && scale) {
            Covariance3 uvw{};
            unsigned k{};
            for (unsigned i = 0; i < 3; ++i)
                for (unsigned j = i; j < 3; ++j)
                    uvw[j][i] = uvw[i][j] = csv.real(col.cov[n][k++], *scale);
            if (!state_present[n]) continue;
            const auto inertial = encounter::inertial_covariance(
                {state, result.tca, encounter::Frame::eme2000, encounter::Basis::rtn, uvw});
            // The key can contain invalid covariances. Preserve the event with no score.
            if (!inertial) continue;
            result.covariances[n] = *inertial;
        }
    }
    if (!result.criteria[0] && !result.criteria[1]) csv.invalid("neither primary met its criteria");
    return result;
}

/// @brief Use file leaves for archives whose original directory prefixes have changed.
/// @param path Portable or Windows path as text, never opened.
/// @return Final component.
Text basename(Text path) {
    const auto split = path.find_last_of("/\\");
    return split == absent ? path : path.substr(split + 1);
}

/// @brief All eligible alternatives by normalized ID, final component and relative path.
using FileIndex = std::map<Text, std::map<Text, std::set<Text>>>;

/// @brief Permit a changed directory prefix only for a unique file name.
/// @param sources Alternative paths indexed from the screened roster.
/// @param id Normalized satellite designator.
/// @param path Relative fleet path or a reference file name.
/// @param csv Source row for a reference file, absent for a fleet detection.
/// @return Exact relative path for ambiguous names, otherwise the final component.
Text source_key(const FileIndex& sources, Text id, Text path, const Csv* csv = nullptr) {
    const auto name = basename(path);
    if (csv && name.empty()) csv->invalid("missing trajectory file name");
    const auto object = sources.find(id);
    if (object == sources.end()) return name;
    const auto group = object->second.find(name);
    if (group != object->second.end() && group->second.contains(path))
        return group->second.size() > 1 ? path : name;
    if (!csv) fail(Exit::input, "fleet event path absent from its alternative files");
    if (group != object->second.end() && group->second.size() > 1)
        csv->invalid("ambiguous ephemeris name, use the exact fleet path");
    return name;
}

/// @brief A searchable view over a fleet row, without copying the state or covariance.
struct Detection {
    Names ids;         ///< Numeric formatting removed, sorted to canonicalize orientation.
    Names files;       ///< File keys accounting for non-detecting trajectories.
    Instant time;      ///< Closest approach.
    std::size_t index; ///< Original output index.
    /// @brief Compare identity, source, epoch and input ordinal.
    /// @return Lexicographic ordering.
    auto operator<=>(const Detection&) const = default;
};

/// @brief Construct an ordered fleet-side identity.
/// @param event Unordered pair with its source file names.
/// @param index Original event ordinal.
/// @param sources Eligible source alternatives, including files with no events.
/// @return Borrowed key in canonical orientation.
Detection identify(const Event& event, std::size_t index, const FileIndex& sources) {
    Names ids{pair::decimal_id(event.ids[0]), pair::decimal_id(event.ids[1])};
    Names files{event.files[0], event.files[1]};
    if (ids[0] == ids[1] || ids[0].empty() || ids[1].empty())
        fail(Exit::input, "fleet event requires two distinct satellite IDs");
    if (ids[1] < ids[0]) {
        std::swap(ids[0], ids[1]);
        std::swap(files[0], files[1]);
    }
    for (unsigned n = 0; n < 2; ++n)
        files[n] = source_key(sources, ids[n], files[n]);
    return {ids, files, event.tca, index};
}

/// @brief Half-open interval of eligible fleet indices for one reference minimum.
struct Candidates {
    std::size_t begin;     ///< First eligible fleet index.
    std::size_t end;       ///< One past the last eligible index.
    Instant time;          ///< Reference epoch.
    std::size_t reference; ///< Ordinal in original file order.
};

/// @brief Locate candidates using identity and TCA alone, without looking at Pc or separation.
/// @param detections Fleet records ordered by pair, source and epoch.
/// @param sources Eligible source alternatives, including files with no events.
/// @param csv Current reference record.
/// @param col Parsed column indices.
/// @param ns Inclusive time window on either side of the reference, in ns.
/// @param ordinal Reference ordinal.
/// @return All eligible events, including an empty range for a missed conjunction.
Candidates candidates(std::span<const Detection> detections, const FileIndex& sources,
                      const Csv& csv, const Columns& col, std::int64_t ns, std::size_t ordinal) {
    Names ids{pair::decimal_id(csv.get(col.ids[0])), pair::decimal_id(csv.get(col.ids[1]))};
    Names files{csv.get(col.files[0]), csv.get(col.files[1])};
    if (ids[0] == ids[1] || ids[0].empty() || ids[1].empty())
        csv.invalid("expected two distinct satellite IDs");
    if (ids[1] < ids[0]) {
        std::swap(ids[0], ids[1]);
        std::swap(files[0], files[1]);
    }
    auto range = std::ranges::equal_range(detections, ids, {}, &Detection::ids);
    if (col.files[0] != absent) {
        for (unsigned n = 0; n < 2; ++n)
            files[n] = source_key(sources, ids[n], files[n], &csv);
        range = std::ranges::equal_range(range, files, {}, &Detection::files);
    } else if (sources.contains(ids[0]) || sources.contains(ids[1]))
        csv.invalid("ephemeris names required for this pair");
    const auto t = epoch(csv.get(col.epoch));
    const auto first =
        std::ranges::lower_bound(range, Instant{t.tai_ns - ns}, {}, &Detection::time);
    const auto end = std::ranges::upper_bound(range, Instant{t.tai_ns + ns}, {}, &Detection::time);
    return {std::size_t(first - detections.begin()), std::size_t(end - detections.begin()), t,
            ordinal};
}

/// @brief Maximize count first, then minimize total absolute timing error.
struct Score {
    std::size_t matches{}; ///< Number of distinct associations.
    std::uint64_t cost{};  ///< Summed absolute offsets in nanoseconds.
    /// @brief Prefer larger cardinality and then smaller cost.
    /// @param other Competing prefix.
    /// @return True for a strict improvement.
    bool better(Score other) const {
        return matches != other.matches ? matches > other.matches : cost < other.cost;
    }
};

/// @brief Resolve one connected set of overlapping time windows.
/// @details Absolute time cost on a line admits an optimal noncrossing assignment. Replacing
/// two crossed edges by ordered ones preserves eligibility and cannot increase their sum.
/// @param detections Sorted fleet records.
/// @param requests Eligible ranges in chronological order, all for one pair and source.
/// @param end One past the last potentially matching detection in this component.
/// @param[out] assignment Fleet ordinal for each matched reference ordinal.
void align(std::span<const Detection> detections, std::span<const Candidates> requests,
           std::size_t end, std::vector<std::size_t>& assignment) {
    const auto begin = requests.front().begin;
    const auto width = end - begin;
    if (width == 1 && requests.size() == 1) {
        assignment[requests.front().reference] = detections[begin].index;
        return;
    }
    // Bound the memory needed for pathological duplicate or over-wide time windows.
    if (requests.size() > 32'000'000 / width)
        fail(Exit::usage,
             "too many overlapping TraCSS candidates for one pair, narrow --match-window-s");
    std::vector<char> path(width * requests.size());
    std::vector<Score> prefix(width + 1);
    for (std::size_t i = 0; i < requests.size(); ++i) {
        const auto& ref = requests[i];
        Score previous{};
        for (std::size_t j = 0; j < width; ++j) {
            auto& best = prefix[j + 1];
            auto& move = path[i * width + j];
            Score match = previous;
            previous = best;
            if (prefix[j].better(best)) {
                best = prefix[j];
                move = 'L';
            }
            const auto k = begin + j;
            if (k < ref.begin || k >= ref.end) continue;
            const auto delta = std::uint64_t(std::abs(detections[k].time.tai_ns - ref.time.tai_ns));
            if (delta > std::numeric_limits<std::uint64_t>::max() - match.cost)
                fail(Exit::usage, "TraCSS association timing cost overflow");
            ++match.matches;
            match.cost += delta;
            if (match.better(best)) {
                best = match;
                move = 'M';
            }
        }
    }
    auto i = requests.size(), j = width;
    while (i && j) {
        const auto move = path[(i - 1) * width + j - 1];
        if (move == 'M') assignment[requests[i - 1].reference] = detections[begin + j - 1].index;
        if (move != 'L') --i;
        if (move) --j;
    }
}

/// @brief Index identities and times in a first pass over the key, grouping only competing rows.
/// @param input CSV after its header.
/// @param col Header columns.
/// @param events Fleet events.
/// @param alternatives Screened paths with multiple sources per identifier.
/// @param ns Inclusive matching tolerance in ns.
/// @return Fleet ordinal or absent, in reference order.
std::vector<std::size_t> associate(std::istream& input, const Columns& col,
                                   std::span<const Event> events,
                                   const AlternativeFiles& alternatives, std::int64_t ns) {
    FileIndex sources;
    for (const auto& [id, paths] : alternatives)
        for (const auto& path : paths)
            sources[id][basename(path)].insert(path);
    std::vector<Detection> sorted;
    sorted.reserve(events.size());
    for (const auto& event : events)
        sorted.push_back(identify(event, sorted.size(), sources));
    std::ranges::sort(sorted);
    std::vector<Candidates> eligible;
    std::unordered_set<std::string> ids;
    std::string run;
    Csv csv;
    csv.number = 1;
    while (csv.read(input)) {
        if (csv.cells.size() != col.fields.size()) csv.invalid("column count differs from header");
        if (col.run != absent) {
            if (ids.empty()) run = csv.get(col.run);
            if (run.empty() || run != csv.get(col.run)) csv.invalid("missing or mixed run_id");
        }
        const auto id = csv.get(col.conjunction);
        if (id.empty() || !ids.emplace(id).second) csv.invalid("missing or duplicate conj_id");
        auto range = candidates(sorted, sources, csv, col, ns, ids.size() - 1);
        if (range.begin != range.end) eligible.push_back(range);
    }
    if (ids.empty()) fail(Exit::usage, "TraCSS reference contains no event rows");
    std::vector<std::size_t> assignment(ids.size(), absent);
    std::ranges::sort(eligible, {},
                      [](const Candidates& c) { return std::tuple{c.begin, c.time, c.reference}; });
    for (std::size_t i = 0; i < eligible.size();) {
        auto end = eligible[i].end, next = i + 1;
        while (next < eligible.size() && eligible[next].begin < end) {
            end = std::max(end, eligible[next].end);
            ++next;
        }
        align(sorted, std::span(eligible).subspan(i, next - i), end, assignment);
        i = next;
    }
    return assignment;
}

/// @brief Compute the Euclidean distance between two states' three-component blocks.
/// @param a First vector.
/// @param b Second vector.
/// @return Difference norm in the original units.
double difference(Vec3 a, Vec3 b) {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

/// @brief Populate only supported metrics, leaving unavailable quantities empty.
/// @param[in,out] row A matched reference and fleet event in the same object order.
void score(Row& row) {
    const auto& a = *row.actual;
    const auto& r = *row.reference;
    row.dt_ms = double(a.tca.tai_ns - r.tca.tai_ns) * 1e-6;
    row.miss_error_m = a.miss_m - r.miss_m;
    row.speed_error_mps = a.speed_mps - r.speed_mps;
    row.criteria_match = a.criteria == r.criteria;
    if (a.pc && r.pc) {
        row.pc_abs_error = std::abs(*a.pc - *r.pc);
        if (*r.pc > 0) {
            const auto ratio = *row.pc_abs_error / *r.pc;
            if (std::isfinite(ratio)) row.pc_rel_error = ratio;
        }
    }
    for (unsigned n = 0; n < 2; ++n) {
        if (!row.reference_states[n]) continue;
        row.position_error_m[n] = difference(a.states[n].position_m, r.states[n].position_m);
        row.velocity_error_mps[n] = difference(a.states[n].velocity_mps, r.states[n].velocity_mps);
        if (!a.covariances[n] || !r.covariances[n]) continue;
        const auto actual = position_block(*a.covariances[n]);
        const auto& reference = std::get<Covariance3>(*r.covariances[n]);
        double error{}, norm{};
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                const auto value = reference[i][j];
                norm = std::hypot(norm, value);
                error = std::hypot(error, actual[i][j] - value);
            }
        row.covariance_error_m2[n] = error;
        if (norm > 0 && std::isfinite(error / norm))
            row.covariance_relative_error[n] = error / norm;
    }
}
} // namespace

void compare(std::istream& input, std::span<const Event> events,
             const AlternativeFiles& alternatives, double tolerance_s,
             std::optional<double> covariance_scale, const std::function<void(const Row&)>& emit) {
    if (!(tolerance_s >= 0 && tolerance_s * 1e9 <= 0x1p53) ||
        std::round(tolerance_s * 1e9) / 1e9 != tolerance_s)
        fail(Exit::usage,
             "--match-window-s must be a nonnegative whole number of nanoseconds up to 2^53 ns");
    if (covariance_scale && *covariance_scale != 1 && *covariance_scale != 1e6)
        fail(Exit::usage, "expected a reference covariance scale of 1 or 1e6");
    Csv csv;
    if (!csv.read(input)) fail(Exit::usage, "empty TraCSS reference");
    const Columns col(csv);
    auto assignments = associate(input, col, events, alternatives, std::llround(tolerance_s * 1e9));
    input.clear();
    input.seekg(0);
    csv.number = 0;
    if (!input || !csv.read(input)) fail(Exit::input, "cannot rewind TraCSS CSV");
    std::vector<bool> used(events.size());
    std::size_t i{};
    while (csv.read(input)) {
        if (i >= assignments.size() || csv.cells.size() != col.fields.size())
            fail(Exit::input, "TraCSS key changed during comparison");
        Row row{};
        row.conj_id = csv.get(col.conjunction);
        const auto reference = decode(csv, col, covariance_scale, row.reference_states);
        row.reference = &reference;
        const auto index = assignments[i++];
        Event actual;
        if (index != absent) {
            used[index] = true;
            actual = events[index];
            if (pair::decimal_id(actual.ids[0]) != pair::decimal_id(reference.ids[0])) {
                std::swap(actual.ids[0], actual.ids[1]);
                std::swap(actual.files[0], actual.files[1]);
                std::swap(actual.criteria[0], actual.criteria[1]);
                std::swap(actual.states[0], actual.states[1]);
                std::swap(actual.covariances[0], actual.covariances[1]);
            }
            row.actual = &actual;
            score(row);
        }
        emit(row);
    }
    if (i != assignments.size()) fail(Exit::input, "TraCSS key shortened during comparison");
    for (std::size_t j = 0; j < events.size(); ++j) {
        if (used[j]) continue;
        Row row{};
        row.actual = &events[j];
        emit(row);
    }
}
} // namespace conjkit::case_io::tracss
