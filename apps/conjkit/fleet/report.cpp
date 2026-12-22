/**
 * @file report.cpp
 * @brief Preserve Cartesian minima and verify all payloads before offline comparison or rendering.
 * @author Watson
 */
#include "fleet/report.hpp"
#include "covariance_json.hpp"
#include "resources.hpp"
#include <algorithm>

namespace conjkit::case_io::tracss {
namespace {
using namespace json;

/// @brief Recover a packed Cartesian matrix without inferring missing velocity uncertainty.
/// @param values Lower triangle in row order, or null when covariance was unavailable.
/// @param dimension Recorded dimension, absent in archived fleet inventories.
/// @return The covariance supported by the record, if present.
std::optional<CartesianCovariance> unpack(const Value& values, const Value* dimension) {
    if (values.IsNull() && (!dimension || dimension->IsNull())) return {};
    if (!values.IsArray() || (values.Size() != 6 && values.Size() != 21))
        fail(Exit::input, "expected six or 21 lower triangular covariance entries");
    const auto size = values.Size() == 6 ? 3u : 6u;
    if (dimension && (!dimension->IsUint() || dimension->GetUint() != size))
        fail(Exit::input, "fleet covariance dimension disagrees with its entries");
    const auto matrix = [&](auto result) {
        unsigned k{};
        for (unsigned i = 0; i < result.size(); ++i)
            for (unsigned j = 0; j <= i; ++j)
                result[j][i] = result[i][j] = real(values[k++]);
        return result;
    };
    if (size == 3) return matrix(Covariance3{});
    const auto state = matrix(Covariance6{});
    // Old writers padded every position matrix with 15 zeroes. A zero tail is ambiguous.
    if (!dimension && std::all_of(state.begin() + 3, state.end(), [](const auto& row) {
            return std::ranges::all_of(row, [](double value) { return value == 0.; });
        }))
        return position_block(state);
    return state;
}

/// @brief Decode a single inventory record from a saved fleet run.
/// @param line UTF-8 JSON record with states in SI and time in integer nanoseconds.
/// @return One minimum with its original directional flags and optional covariances.
Event decode(const std::string& line) {
    const auto d = parse(line);
    Event e;
    e.tca = {ns(d, "tca_ns")};
    e.miss_m = real(field(d, "miss_m"));
    e.speed_mps = real(field(d, "speed_mps"));
    if (!field(d, "pc").IsNull()) e.pc = real(field(d, "pc"));
    const auto why = pair_screen::find_reason(str(d, "pc_reason"));
    if (!why) fail(Exit::input, "unknown pc_reason in a fleet record");
    e.pc_reason = *why;
    const auto& radius = field(d, "combined_radius_m");
    if (!radius.IsNull()) e.combined_radius_m = real(radius);
    if ((e.combined_radius_m && *e.combined_radius_m <= 0.) || (e.pc && !e.combined_radius_m))
        fail(Exit::input, "invalid or missing radius for fleet Pc");
    if (e.miss_m < 0 || e.speed_mps < 0 || (e.pc && (*e.pc < 0 || *e.pc > 1)))
        fail(Exit::input, "invalid fleet geometry or Pc");
    for (auto k : {"ids", "files", "criteria", "states", "covariances"})
        if (array(d, k).Size() != 2) fail(Exit::input, "expected a fleet object pair");
    const auto* dimensions =
        d.HasMember("covariance_dimensions") ? &d["covariance_dimensions"] : nullptr;
    if (dimensions && (!dimensions->IsArray() || dimensions->Size() != 2))
        fail(Exit::input, "expected one covariance dimension per fleet object");
    for (unsigned i = 0; i < 2; ++i) {
        e.ids[i] = text(array(d, "ids")[i]);
        e.files[i] = text(array(d, "files")[i]);
        const auto& c = array(d, "criteria")[i];
        const auto& x = array(d, "states")[i];
        if (!c.IsBool() || !x.IsArray() || x.Size() != 6 || e.files[i].empty() || e.ids[i].empty())
            fail(Exit::input, "invalid fleet object record");
        e.criteria[i] = c.GetBool();
        for (unsigned j = 0; j < 3; ++j) {
            e.states[i].position_m[j] = real(x[j]);
            e.states[i].velocity_mps[j] = real(x[3 + j]);
        }
        e.covariances[i] =
            unpack(array(d, "covariances")[i], dimensions ? &(*dimensions)[i] : nullptr);
    }
    if (e.ids[0] == e.ids[1] || (!e.criteria[0] && !e.criteria[1]))
        fail(Exit::input, "invalid fleet pair");
    return e;
}

/// @brief Verify a streamed artifact without keeping a second copy of its contents.
/// @param file Fixed payload name selected by the command.
/// @param expected Expected digest in lower-case hexadecimal.
/// @param events Optional destination when decoding a fleet for comparison.
void verify_stream(const Path& file, const std::string& expected, std::vector<Event>* events) {
    std::ifstream input(file, std::ios::binary);
    if (!input || !std::filesystem::is_regular_file(file))
        fail(Exit::input, "missing " + file.string());
    digest::Sha256 digest;
    if (events) {
        std::string line;
        while (std::getline(input, line)) {
            if (input.eof()) fail(Exit::input, "unterminated fleet row");
            events->push_back(decode(line));
            line += '\n';
            digest.update(std::as_bytes(std::span(line)));
        }
    } else {
        std::array<char, 65536> block;
        while (input.read(block.data(), block.size()) || input.gcount())
            digest.update(std::as_bytes(std::span(block.data(), std::size_t(input.gcount()))));
    }
    if (!input.eof() || input.bad() || digest::hex(digest.finish()) != expected)
        fail(Exit::input, "checksum mismatch for " + file.filename().string());
}
} // namespace

std::string encode(const Event& e) {
    List states, covariances, dimensions;
    for (unsigned i = 0; i < 2; ++i) {
        List x;
        for (double v : e.states[i].position_m)
            x.push_back(number(v));
        for (double v : e.states[i].velocity_mps)
            x.push_back(number(v));
        states.push_back(list(x));
        List p;
        if (e.covariances[i])
            std::visit(
                [&](const auto& matrix) {
                    dimensions.push_back(std::to_string(matrix.size()));
                    for (unsigned r = 0; r < matrix.size(); ++r)
                        for (unsigned c = 0; c <= r; ++c)
                            p.push_back(number(matrix[r][c]));
                },
                *e.covariances[i]);
        else
            dimensions.push_back("null");
        covariances.push_back(p.empty() ? "null" : list(p));
    }
    return obj({{"ids", list({q(e.ids[0]), q(e.ids[1])})},
                {"files", list({q(e.files[0]), q(e.files[1])})},
                {"criteria", list({flag(e.criteria[0]), flag(e.criteria[1])})},
                {"tca_ns", integer(e.tca.tai_ns)},
                {"miss_m", number(e.miss_m)},
                {"speed_mps", number(e.speed_mps)},
                {"pc", e.pc ? number(*e.pc) : "null"},
                {"covariance", covariance_json(e.covariance_audit)},
                {"pc_reason", q(reason_name(e.pc_reason))},
                {"combined_radius_m", e.combined_radius_m ? number(*e.combined_radius_m) : "null"},
                {"states", list(states)},
                {"covariance_dimensions", list(dimensions)},
                {"covariances", list(covariances)}});
}

std::string load_summary(const Path& folder, std::vector<Event>* events) {
    const auto index_doc = parse(bytes(folder / "checksums.json"));
    if (!index_doc.IsObject()) fail(Exit::input, "invalid report inventory");
    const bool fleet = index_doc.HasMember("fleet.json");
    if (events && !fleet) fail(Exit::input, "expected a fleet inventory");
    const auto name = fleet ? "fleet.json" : "benchmark.json";
    const auto rows = fleet ? "results.jsonl" : "comparison.csv";
    const auto data = bytes(folder / name);
    if (hash(data) != str(index_doc, name)) fail(Exit::input, "summary checksum mismatch");
    const auto d = parse(data);
    if (str(d, "schema") != (fleet ? "conjkit.fleet.v1" : "conjkit.benchmark.v1"))
        fail(Exit::input, "unexpected fleet report schema");
    const bool html = index_doc.HasMember("index.html");
    if (index_doc.MemberCount() != (html ? 3u : 2u)) fail(Exit::input, "unexpected report entry");
    if (html) verify_stream(folder / "index.html", str(index_doc, "index.html"), nullptr);
    verify_stream(folder / rows, str(index_doc, rows), events);
    if (events &&
        (!field(d, "events").IsUint64() || field(d, "events").GetUint64() != events->size()))
        fail(Exit::input, "fleet inventory count mismatch");
    return data;
}

std::string render(const std::string& data) {
    std::string html = resources::fleet;
    constexpr std::string_view token = "__FLEET_DATA__";
    std::string safe;
    for (char ch : data) {
        if (ch == '<')
            safe += "\\u003c";
        else if (ch == '>')
            safe += "\\u003e";
        else if (ch == '&')
            safe += "\\u0026";
        else
            safe += ch;
    }
    html.replace(html.find(token), token.size(), safe);
    return html;
}
} // namespace conjkit::case_io::tracss
