/**
 * @file readers.cpp
 * @brief Decode CSV and OCM trajectories through the installed readers and check their errors.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/io/readers.hpp>

#include <chrono>
#include <clocale>
#include <cstddef>
#include <fstream>
#include <iterator>
#include <string>
#include <string_view>

namespace {
using namespace conjkit;
using namespace std::chrono;

/// @brief Two offsets around the leap second at the end of 2016.
constexpr std::array offsets{io::Offset{2016y / January / 1, 36s},
                             io::Offset{2017y / January / 1, 37s}};
/// @brief Pinned conversions for every epoch in these fixtures.
constexpr io::OffsetTable table{offsets, 2027y / January / 1};

/// @brief Compare a rejected input with its expected line and reason.
/// @tparam T Decoded product type.
/// @param result Outcome of a reader.
/// @param line One-based source line, or zero for a whole-file fault.
/// @param reason Exact diagnostic.
/// @return True when the reader failed at that line for that reason.
template <class T>
bool rejected(const io::Parsed<T>& result, std::size_t line, std::string_view reason) {
    if (!result && (result.error().line != line || result.error().reason != reason))
        std::fprintf(stderr, "  line %zu: %s\n", result.error().line,
                     result.error().reason.c_str());
    return !result && result.error().line == line && result.error().reason == reason;
}

/// @brief Convert elapsed, TAI and UTC time text without rounding through binary64.
void epochs() {
    using io::Clock;
    CHECK(io::parse_epoch(Clock::elapsed_s, "1.5", table) == Instant{1'500'000'000});
    CHECK(io::parse_epoch(Clock::elapsed_s, "-0.000000001", table) == Instant{-1});
    CHECK(io::parse_epoch(Clock::tai_ns, "42", table) == Instant{42});
    CHECK(rejected(io::parse_epoch(Clock::elapsed_s, "1.0000000001", table), 0,
                   "expected decimal seconds with up to nine fractional digits"));
    CHECK(rejected(io::parse_epoch(Clock::tai_ns, "4.2", table), 0,
                   "invalid or out-of-range timestamp"));
    const auto midnight = io::resolve({2017y / January / 1, 0ns}, table);
    CHECK(midnight && io::parse_epoch(Clock::utc, "2017-01-01T00:00:00", table) == *midnight);
    CHECK(rejected(io::parse_epoch(Clock::utc, "2030-01-01T00:00:00", table), 0,
                   "expected valid UTC in [2016-01-01, 2027-01-01)"));

    // The label of a positive leap second keeps the earlier date and offset.
    const io::Utc leap{2016y / December / 31, 86400s};
    const auto instant = io::resolve(leap, table);
    CHECK(instant && midnight && instant->tai_ns + 1'000'000'000 == midnight->tai_ns);
    const auto label = instant ? io::utc_label(*instant, table) : std::nullopt;
    CHECK(label && label->date == leap.date && label->since_midnight == leap.since_midnight);
    CHECK(!io::utc_label(Instant{0}, table));
}

/// @brief Read state series, inline covariance and separate covariance files.
void csv() {
    const auto frame = ReferenceFrame::eme2000;
    const auto positions = io::parse_csv_trajectory(
        "# elapsed positions\nt_s,x_m,y_m,z_m\n0,7000000,0,0\n10,7000000,75000,0\n", frame, table);
    CHECK(positions && positions->elapsed && positions->segment.frame == frame &&
          positions->segment.profile == trajectory::Profile::linear &&
          positions->segment.samples.size() == 2 && positions->segment.covariances.empty());
    CHECK(positions && positions->segment.samples[1].epoch == Instant{10'000'000'000} &&
          positions->segment.samples[1].state.position_m[1] == 75000.);

    const auto states = io::parse_csv_trajectory(
        "utc,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\r\n"
        "2017-01-01T00:00:00,7e6,0,0,0,7500,0,1,2,3,4,5,6\r\n"
        "2017-01-01T00:00:10,7e6,75e3,0,0,7500,0,1,2,3,4,5,6\r\n",
        frame, table);
    CHECK(states && !states->elapsed &&
          states->segment.profile == trajectory::Profile::unspecified &&
          states->segment.samples[0].state.velocity_mps[1] == 7500. &&
          states->segment.covariances.size() == 2);
    if (states) {
        const auto* block = std::get_if<Covariance3>(&states->segment.covariances[1].matrix_si);
        CHECK(block && (*block)[0][1] == 2. && (*block)[1][0] == 2. && (*block)[2][2] == 6.);
        CHECK(states->segment.samples[0].epoch == *io::resolve({2017y / January / 1, 0ns}, table));
    }

    CHECK(rejected(io::parse_csv_trajectory("t_s,x_m,y_m,z_m\n0,1,2\n", frame, table), 2,
                   "missing CSV field"));
    CHECK(rejected(io::parse_csv_trajectory("t_s,x_m,y_m,z_m\n1,1,2,3\n1,1,2,3\n", frame, table), 3,
                   "epochs must increase strictly"));
    CHECK(rejected(io::parse_csv_trajectory("t_s,x_m,y_m,z_m\n0,1,2,3\n", frame, table), 0,
                   "needs at least two states"));
    CHECK(rejected(io::parse_csv_trajectory("seconds,x_m,y_m,z_m\n", frame, table), 1,
                   "expected t_s, tai_ns or utc as first column"));

    const auto sidecar = io::parse_csv_covariance(
        "tai_ns,c11,c21,c22,c31,c32,c33,c41,c42,c43,c44,c51,c52,c53,c54,c55,c61,c62,c63,c64,c65,"
        "c66\n5,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21\n",
        frame, table);
    CHECK(sidecar && !sidecar->elapsed && sidecar->rows.size() == 1 &&
          sidecar->rows[0].epoch == Instant{5} && sidecar->rows[0].frame == frame);
    if (sidecar) {
        const auto* full = std::get_if<Covariance6>(&sidecar->rows[0].matrix_si);
        CHECK(full && (*full)[5][5] == 21. && (*full)[3][0] == 7. && (*full)[0][3] == 7.);
    }
    CHECK(rejected(io::parse_csv_covariance("t_s,x_m,y_m,z_m\n", frame, table), 1,
                   "expected six position covariance or 21 lower triangle columns"));
    CHECK(rejected(
        io::parse_csv_covariance("t_s,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\n", frame, table), 0,
        "needs covariance data"));
}

/// @brief Decode the bundled message and reject unsupported structure by line.
/// @param path Bundled OCM with three states and RSW position covariance.
void ocm(const char* path) {
    std::ifstream in(path, std::ios::binary);
    const std::string bytes{std::istreambuf_iterator<char>{in}, {}};
    const auto message = io::parse_ocm_kvn(bytes, table);
    CHECK(message && message->trajectory.object_id == "001" &&
          message->trajectory.producer == "Example" && message->frame == ReferenceFrame::eme2000);
    if (!message) return;
    const auto zero = io::resolve({2025y / January / 1, 12h + 1ns}, table);
    CHECK(zero && message->trajectory.created == Instant{zero->tai_ns - 1});
    CHECK(message->trajectory.segments.size() == 1);
    const auto& segment = message->trajectory.segments.front();
    CHECK(segment.profile == trajectory::Profile::unspecified && segment.samples.size() == 3 &&
          segment.covariances.size() == 3);
    CHECK(zero && segment.samples[1].epoch == Instant{zero->tai_ns + 4'000'000'000} &&
          segment.samples[1].state.position_m[1] == 30000. &&
          segment.samples[1].state.velocity_mps[1] == 7500.);
    // Usable limits come from the relative and absolute tags of the trajectory block.
    CHECK(zero && message->first == Instant{zero->tai_ns + 1'000'000'000} &&
          message->last == Instant{zero->tai_ns + 9'000'000'000});
    CHECK(zero && message->od_epoch == Instant{zero->tai_ns - 2});
    const auto* block = std::get_if<Covariance3>(&segment.covariances[2].matrix_si);
    CHECK(block && (*block)[0][0] == 36. && (*block)[1][1] == 36. && (*block)[0][1] == 0.);

    CHECK(rejected(io::parse_ocm_kvn("CCSDS_OCM_VERS = 2.0\nMETA_START\n", table), 2,
                   "expected OCM 3.0 META_START"));
    CHECK(rejected(io::parse_ocm_kvn(bytes.substr(0, bytes.find("TRAJ_STOP")), table), 24,
                   "incomplete OCM TRAJ"));
    auto radial = bytes;
    radial.replace(radial.find("0 7000 0 0 0 7.5 0"), 18, "0 7000 0 0 7.5 0 0");
    CHECK(rejected(io::parse_ocm_kvn(radial, table), 31, "undefined OCM orbital frame"));
    auto late = bytes;
    late.replace(late.find("OD_EPOCH = -0.000000002"), 23, "OD_EPOCH = 2030-01-01T00:00:00");
    CHECK(rejected(io::parse_ocm_kvn(late, table), 37,
                   "expected valid UTC in [2016-01-01, 2027-01-01)"));
}
} // namespace

/// @brief Require the same decoded numbers whatever the process locale writes as a decimal mark.
/// @param path Bundled OCM with three states and RSW position covariance.
void decimal_mark(const char* path) {
    std::ifstream in(path, std::ios::binary);
    const std::string bytes{std::istreambuf_iterator<char>{in}, {}};
    const auto expected = io::parse_ocm_kvn(bytes, table);
    CHECK(expected.has_value());
    // A host application may select a locale whose decimal mark is a comma. Skip the
    // comparison only where no such locale is installed.
    const char* selected = nullptr;
    for (const char* name : {"de_DE.UTF-8", "de_DE", "fr_FR.UTF-8", "fr_FR"})
        if (!selected && std::setlocale(LC_NUMERIC, name)) selected = name;
    if (!selected) return;
    const auto decoded = io::parse_ocm_kvn(bytes, table);
    std::setlocale(LC_NUMERIC, "C");
    CHECK(decoded && expected &&
          decoded->trajectory.segments.front().samples.size() ==
              expected->trajectory.segments.front().samples.size());
    if (!decoded || !expected) return;
    const auto& a = decoded->trajectory.segments.front().samples;
    const auto& b = expected->trajectory.segments.front().samples;
    for (std::size_t i = 0; i < a.size() && i < b.size(); ++i)
        CHECK(a[i].state.position_m == b[i].state.position_m &&
              a[i].state.velocity_mps == b[i].state.velocity_mps);
}

/// @brief Run the reader checks against the bundled orbit message.
/// @param argc Two arguments including the program.
/// @param argv Program name and the bundled OCM path.
/// @return Nonzero on any failure or a missing path.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    epochs();
    csv();
    ocm(argv[1]);
    decimal_mark(argv[1]);
    return finish();
}
