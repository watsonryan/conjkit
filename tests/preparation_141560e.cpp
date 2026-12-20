/**
 * @file preparation_141560e.cpp
 * @brief Compare prepared and individually bound scopes across four catalog sizes.
 * @author Watson
 */
#include <conjkit/io/trajectory.hpp>
#include "../examples/ground_cases.hpp"
#include "reporting/check.hpp"
#include <fstream>
#include <iterator>

namespace {
using namespace ground_cases;
/// @brief Eight intervals on either side of a known encounter, with one changed primary.
/// @param count Total number of synthetic objects.
/// @param revision Archive version of object 1, also the scenario ID.
/// @return Four-study compatible ledger with immutable secondary sources.
trajectory::Ledger catalog(unsigned count, unsigned revision) {
    const auto model = digest::sha256("exact synthetic linear states");
    std::vector<io::Oem> objects(count);
    std::vector<trajectory::Source> sources;
    for (unsigned i = 1; i <= count; ++i) {
        auto& body = objects[i - 1];
        body.header = {{2024y / February / 28, 90s}, "CONJKIT", {}, {}};
        body.object_id = i == 1   ? "2024-001A"
                         : i == 2 ? "2024-001B"
                                  : "secondary-" + std::to_string(i);
        const double speed = i == 1 ? 7500. : -7500.;
        const double radius =
            i == 1 ? (revision == 1 ? 7000000. : 6998500.) : 7000250. + 100. * (i - 2);
        auto& s = body.segments.emplace_back();
        s.frame = io::Frame::gcrf;
        s.interpolation = "LINEAR";
        s.degree = 1;
        for (int u = -4; u <= 4; ++u)
            s.samples.push_back({{2024y / February / 29, 1s + milliseconds(10 * u)},
                                 {{radius, speed * .01 * u, 0.}, {0., speed, 0.}}});
        s.start = s.samples.front().epoch;
        s.stop = s.samples.back().epoch;
        sources.push_back(
            {body, i, i == 1 ? revision : 1, {}, schedule::ErrorBounds{1.e-6, 1.e-6}, model});
    }
    return trajectory::normalize(sources, table,
                                 {{epoch - 40000000}, {epoch + 40000000}, io::Frame::gcrf, 10ms, 8})
        .value();
}

/// @brief Time the same set of immutable scope queries with fresh and cached bindings.
/// @param bytes Synthetic CDM template.
/// @param n Total object count.
void compare(const std::string& bytes, unsigned n) {
    const auto nominal = catalog(n, 1), plan = catalog(n, 2), spread = catalog(n, 3),
               actual = catalog(n, 4);
    using enum rescreen::Role;
    const std::array required{
        rescreen::RequiredTrajectory{2, candidate, {}, plan.identity()},
        rescreen::RequiredTrajectory{3, dispersion, 2, spread.identity()},
        rescreen::RequiredTrajectory{4, reconstruction, 2, actual.identity()}};
    const std::array variants{rescreen::Replacement{2, plan}, rescreen::Replacement{3, spread},
                              rescreen::Replacement{4, actual}};
    const auto source = message(bytes, {}, 250);
    constexpr Instant now{epoch - 1000000000}, expires{epoch + 1000000000};
    const auto model = digest::sha256("synthetic controls 400 m sphere");
    manifest::Run snapshot{now, expires, {}};
    for (unsigned k = 1; k <= unsigned(manifest::Kind::policy); ++k) {
        const auto kind = manifest::Kind(k);
        auto hash = model;
        if (kind == manifest::Kind::ephemeris) hash = nominal.identity();
        if (kind == manifest::Kind::covariance) hash = digest::sha256(source);
        snapshot.inputs.push_back({kind, 1, 0, now, {epoch - 40000000}, {epoch + 40000000}, hash});
    }
    const auto profile = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    const std::array messages{ground::Delivery{71,
                                               7,
                                               source,
                                               {{1, 2, 42, 1, {}, now, true, false, false},
                                                ScreenEvidence{profile, Match::yes},
                                                now,
                                                37s,
                                                37s},
                                               profile}};
    const screen::Sphere sphere{400.};
    const std::vector<std::optional<schedule::Sweep>> volumes(8, schedule::Sweep{sphere, sphere});
    std::vector<ground::Duty> duties;
    for (unsigned i = 2; i <= n; ++i)
        duties.push_back({i, i + 499});
    ground::Request input{snapshot, {nominal, volumes, model, {1e-6, 40, 4095}, 1},
                          duties,   1,
                          required, variants,
                          messages, 71,
                          table,    {encounter::Independent{}, {1.e-4}, 1.e-6, expires},
                          1};
    input.policy.enclosure_provenance = model;
    freeze(snapshot, input);
    const auto size = manifest::encode(snapshot)->size();
    std::vector<evidence::Scope> one;
    const auto start = steady_clock::now();
    for (const auto& duty : duties)
        for (unsigned scenario = 1; scenario <= 4; ++scenario) {
            auto scope = ground::scope(input, duty.event, scenario);
            CHECK(scope);
            if (!scope) return;
            one.push_back(*scope);
        }
    const auto repeated = duration<double, std::milli>(steady_clock::now() - start).count();
    std::array<double, 11> samples{};
    ground::PreparationStats stats{};
    for (auto& elapsed : samples) {
        const auto begin = steady_clock::now();
        auto index = ground::prepare(input);
        CHECK(index);
        if (!index) return;
        stats = index->stats();
        CHECK(stats.binds == 1 && stats.manifest_bytes == size &&
              stats.receipt_bytes == source.size());
        std::size_t k = 0;
        for (const auto& duty : duties)
            for (unsigned scenario = 1; scenario <= 4; ++scenario) {
                auto scope = index->scope(duty.event, scenario);
                CHECK(scope && *scope == one[k] && scope->identity.primary_revision == scenario &&
                      scope->identity.secondary == duty.secondary &&
                      scope->identity.secondary_revision == 1);
                ++k;
            }
        elapsed = duration<double, std::milli>(steady_clock::now() - begin).count();
        CHECK(k == 4 * (n - 1) && index->stats() == stats);
        CHECK(!index->scope(1, 1) && !index->scope(501, 5));
    }
    std::ranges::sort(samples);
    std::printf("{\"id\":\"scale.preparation\",\"objects\":%u,\"queries\":%zu,\"fresh_ms\":%.4f,"
                "\"median_ms\":%.4f,\"p95_ms\":%.4f,\"binds\":%zu,\"manifest_bytes\":%zu,\"receipt_"
                "bytes\":%zu}\n",
                n, one.size(), repeated, samples[5], samples.back(), stats.binds,
                stats.manifest_bytes, stats.receipt_bytes);
    const auto frozen = ground::prepare(input);
    if (!frozen) {
        CHECK(false);
        return;
    }
    input.duties = {};
    duties.clear();
    snapshot.inputs.clear();
    CHECK(frozen->scope(501, 1) == one.front() && !ground::prepare(input));
}
} // namespace

/// @brief Check complete scope identity and work accounting for each test size.
/// @param argc Program name and CDM path.
/// @param argv Synthetic input path.
/// @return Nonzero on failed checks.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    const std::string bytes{std::istreambuf_iterator<char>(input), {}};
    if (bytes.empty()) return 2;
    for (unsigned n : {16, 32, 64, 128})
        compare(bytes, n);
    return finish();
}
