/**
 * @file analysis.cpp
 * @brief Verify independent recovery of local projections and public replay from one CDM.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/analysis.hpp>
#include <array>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <utility>

using namespace conjkit;
using namespace std::chrono_literals;

/// @brief Detect a lost position correlation even when every scaled variance stays positive.
/// @param source Synthetic two-object CDM with positive diagonal position blocks.
/// @param model Explicit independent-error model for the synthetic encounter.
void scaling_range(io::Cdm source, analysis::Model model) {
    const std::unexpected range{analysis::Failure{encounter::Error::numerical_range}};
    model.covariance_factors[1] = 1e-150;
    CHECK(analysis::estimate(source, 37s, model));
    if (!source.objects[1].covariance_si) return;
    auto& covariance = *source.objects[1].covariance_si;
    covariance[0][2] = covariance[2][0] = -1e-200;
    CHECK(analysis::estimate(source, 37s, model) == range);
    model.covariance_factors[1] = std::numeric_limits<double>::max();
    CHECK(analysis::estimate(source, 37s, model) == range);
    model.covariance_factors[1] = 1.;
    covariance[0][0] = std::numeric_limits<double>::infinity();
    CHECK(analysis::estimate(source, 37s, model) ==
          std::unexpected(analysis::Failure{encounter::Error::bad_covariance}));
}

/// @brief Generate equivalent documents with opposite RTN normals and distinct source variances.
/// @return KVN followed by XML, each carrying two independent factor assignments.
std::pair<std::string, std::string> provider_pair() {
    std::string kvn = "CCSDS_CDM_VERS = 1.0\n";
    std::string xml = R"(<cdm id="CCSDS_CDM_VERS" version="1.0"><header>)";
    const auto put = [&](std::string key, std::string value, std::string unit = {}) {
        kvn += key + " = " + value + (unit.empty() ? "" : " [" + unit + "]") + "\n";
        xml += "<" + key + (unit.empty() ? "" : " units=\"" + unit + "\"") + ">" + value + "</" +
               key + ">";
    };
    put("CREATION_DATE", "2024-02-28T00:00:00");
    put("ORIGINATOR", "TEST");
    put("MESSAGE_ID", "ASYMMETRIC");
    xml += "</header><body><relativeMetadataData>";
    put("TCA", "2024-02-29T00:00:00");
    put("MISS_DISTANCE", "2", "m");
    xml += "</relativeMetadataData>";
    constexpr std::array names{"R", "T", "N", "RDOT", "TDOT", "NDOT"};
    for (unsigned i = 0; i < 2; ++i) {
        const auto id = std::to_string(i + 1);
        const auto factor = "COVARIANCE_SCALE_FACTOR = " + std::to_string(i + 2);
        xml += "<segment><metadata><COMMENT>" + factor + "</COMMENT>";
        put("OBJECT", "OBJECT" + id);
        kvn += "COMMENT " + factor + "\n";
        put("OBJECT_DESIGNATOR", id);
        put("CATALOG_NAME", "TEST");
        put("OBJECT_NAME", "BODY" + id);
        put("INTERNATIONAL_DESIGNATOR", i ? "2001-001A" : "2001-001B");
        put("EPHEMERIS_NAME", "NONE");
        put("COVARIANCE_METHOD", "CALCULATED");
        put("MANEUVERABLE", "NO");
        put("REF_FRAME", "GCRF");
        xml += "</metadata><data><stateVector>";
        put("X", i ? "7000002" : "7000000", "m");
        put("Y", "0", "m");
        put("Z", "0", "m");
        put("X_DOT", "0", "m/s");
        put("Y_DOT", i ? "-7500" : "7500", "m/s");
        put("Z_DOT", "0", "m/s");
        xml += "</stateVector><covarianceMatrix>";
        const std::array diagonal{i ? 4 : 9, 1, i ? 16 : 25, 1, 1, 1};
        for (unsigned j = 0; j < names.size(); ++j)
            for (unsigned k = 0; k <= j; ++k) {
                const int value = j == k ? diagonal[j] : j == 2 && k == 0 ? (i ? 1 : 3) : 0;
                put("C" + std::string(names[j]) + "_" + names[k], std::to_string(value),
                    j < 3   ? "m**2"
                    : k < 3 ? "m**2/s"
                            : "m**2/s**2");
            }
        xml += "</covarianceMatrix></data></segment>";
    }
    return {kvn, xml + "</body></cdm>"};
}

/// @brief Recover the original X,Z covariance from the two rotated projected axes.
/// @param p Prepared relative plane perpendicular to the test velocities.
/// @param expected Independent XX, XZ and ZZ entries in square meters.
void compare_geometry(const encounter::Prepared& p, std::array<double, 3> expected) {
    const auto& x = p.first_axis;
    const auto& y = p.second_axis;
    const auto entry = [&](int i, int j) {
        return p.plane.xx_m2 * x[i] * x[j] + p.plane.yy_m2 * y[i] * y[j] +
               p.plane.xy_m2 * (x[i] * y[j] + y[i] * x[j]);
    };
    CHECK(std::abs(entry(0, 0) - expected[0]) < 1e-12);
    CHECK(std::abs(entry(0, 2) - expected[1]) < 1e-12);
    CHECK(std::abs(entry(2, 2) - expected[2]) < 1e-12);
}

/// @brief Verify assignments remain unapplied until an explicit modeling choice is made.
void provider_scaling() {
    const auto [kvn, xml] = provider_pair();
    const auto from_kvn = io::parse_provider_cdm_kvn(kvn);
    const auto from_xml = io::parse_provider_cdm_xml(xml);
    CHECK(from_kvn && from_kvn->raw == kvn);
    CHECK(from_xml && from_xml->raw == xml);
    for (const auto* record : {&from_kvn, &from_xml}) {
        if (!*record) continue;
        const auto& cdm = **record;
        CHECK(cdm.objects[0].covariance_scale == 2 && cdm.objects[1].covariance_scale == 3);
        CHECK(cdm.objects[0].covariance_si->at(0)[0] == 9 &&
              cdm.objects[1].covariance_si->at(0)[0] == 4);
        analysis::Model model{{1., 1.}, encounter::Independent{}, {1., 5.}, 1.};
        const auto raw = analysis::estimate(cdm, 37s, model);
        CHECK(raw);
        if (raw) compare_geometry(raw->geometry, {13, 2, 41});
        // The normal of OBJECT2 points along negative Z. Its XZ term changes sign.
        model.covariance_factors = {cdm.objects[0].covariance_scale.value_or(0),
                                    cdm.objects[1].covariance_scale.value_or(0)};
        const auto scaled = analysis::estimate(cdm, 37s, model);
        CHECK(scaled);
        if (scaled) compare_geometry(scaled->geometry, {30, 3, 98});
        using enum analysis::Scale;
        model.scaling = {provider_covariance, provider_covariance};
        const std::unexpected invalid{analysis::Failure{analysis::Error::invalid_scale}};
        CHECK(analysis::estimate(cdm, 37s, model) == invalid);
        model.covariance_factors = {1., 1.};
        const auto provider = analysis::estimate(cdm, 37s, model);
        CHECK(provider && provider->scaling[1].convention == provider_covariance &&
              provider->scaling[1].factor == 3.);
        if (provider) compare_geometry(provider->geometry, {30, 3, 98});
        model.scaling = {provider_sigma, provider_sigma};
        const auto sigma = analysis::estimate(cdm, 37s, model);
        CHECK(sigma && sigma->scaling[0].convention == provider_sigma &&
              sigma->scaling[0].input == 2. && sigma->scaling[0].factor == 4. &&
              sigma->scaling[1].input == 3. && sigma->scaling[1].factor == 9.);
        if (sigma) compare_geometry(sigma->geometry, {72, 3, 244});
        auto incomplete = cdm;
        incomplete.objects[0].covariance_scale.reset();
        CHECK(analysis::estimate(incomplete, 37s, model) == invalid);
        incomplete.objects[0].covariance_scale = std::numeric_limits<double>::max();
        CHECK(analysis::estimate(incomplete, 37s, model) == invalid);
        CHECK(cdm.objects[0].covariance_si->at(0)[0] == 9 &&
              cdm.objects[1].covariance_si->at(0)[0] == 4);
    }
}

/// @brief Read the synthetic conjunction and check the effects of missing and incompatible data.
/// @param argc Number of command-line arguments.
/// @param argv Program and synthetic CDM path.
/// @return Zero on success, nonzero for invalid input or a failed check.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream file(argv[1], std::ios::binary);
    if (!file) return 2;
    const std::string bytes{std::istreambuf_iterator<char>(file), {}};
    auto cdm = io::parse_cdm_kvn(bytes);
    CHECK(cdm);
    if (!cdm) return finish();
    const auto p = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    const analysis::Delivery delivery{{.primary = 11,
                                       .secondary = 12,
                                       .message_id = 29,
                                       .cdm_received = true,
                                       .can_received = true},
                                      ScreenEvidence{p, Match::yes},
                                      Instant{1709078437000000000LL},
                                      37s,
                                      37s};
    const analysis::Model model{{1., 1.}, encounter::Independent{}, {1., 5.}, 30.};
    auto e = analysis::observation(*cdm, delivery);
    CHECK(e && e->observation.can_received && e->observation.created_at &&
          e->tca->earliest().tai_ns == 1709164837000000000LL);
    if (!e) return finish();
    const auto reply = reporting::replay(*e, p);
    CHECK(reply && reply->emergency.match == Match::yes);
    auto local = analysis::estimate(*cdm, 37s, model);
    CHECK(local && local->geometry.miss_m == 137 && local->geometry.speed_mps == 15000);
    CHECK(local && local->disk && local->disk->probability < 1e-4 &&
          std::abs(local->disk->probability / 7.33832755e-5 - 1) < 1e-9);
    CHECK(local && local->square && local->square->probability > 1e-4);
    CHECK(cdm->raw == bytes && cdm->pc_token == "1.00E-04");
    scaling_range(*cdm, model);
    provider_scaling();
    auto bad = model;
    bad.dependence = encounter::Dependence{};
    CHECK(analysis::estimate(*cdm, 37s, bad) ==
          std::unexpected(analysis::Failure{encounter::Error::missing_dependence}));
    bad = model;
    bad.covariance_factors[0] = 0;
    CHECK(analysis::estimate(*cdm, 37s, bad) ==
          std::unexpected(analysis::Failure{analysis::Error::invalid_scale}));
    bad = model;
    bad.combined_radius_m = -10;
    CHECK(!analysis::estimate(*cdm, 37s, bad));
    CHECK(!analysis::estimate(*cdm, -1s, model));
    auto missing = delivery;
    missing.screened_at.reset();
    auto no_epoch = analysis::observation(*cdm, missing);
    CHECK(no_epoch && !no_epoch->screened_at &&
          reporting::replay(*no_epoch, p)->routine.match == Match::unknown);
    cdm->objects[0].frame = io::Frame::itrf;
    CHECK(!analysis::estimate(*cdm, 37s, model));
    cdm->objects[0].frame = io::Frame::gcrf;
    cdm->objects[1].covariance_si.reset();
    CHECK(!analysis::estimate(*cdm, 37s, model));
    CHECK(analysis::observation(*cdm, delivery)->observation.can_received);
    return finish();
}
