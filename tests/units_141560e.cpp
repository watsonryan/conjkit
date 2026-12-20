/**
 * @file units_141560e.cpp
 * @brief Test exact knot linkage and explicitly bounded independent estimates in ground replay.
 * @author Watson
 */
#include "../examples/ground_cases.hpp"
#include "reporting/check.hpp"

#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>

namespace {
using namespace ground_cases;
/// @brief Test the same nominal knot with two physically equivalent CDM spellings.
/// @param bytes Synthetic CDM template.
void shared(const std::string& bytes) {
    const Case kilometers{.primary_cdm_x = "7000.000002 [km]", .primary_oem_km = "7000.000002"};
    auto meters = kilometers;
    meters.primary_cdm_x = "7000000.002 [m]";
    const auto a = run(bytes, kilometers);
    const auto b = run(bytes, meters);
    CHECK(a && a->ready_for_review());
    CHECK(b && b->ready_for_review());
    if (a && b) {
        CHECK(a->calculation.trace.pc == b->calculation.trace.pc);
        CHECK(a->campaign.identity != b->campaign.identity);
        CHECK(a->local.scope.model != b->local.scope.model);
    }
    auto shifted = meters;
    shifted.primary_cdm_x = "7000000.002000001 [m]";
    CHECK(run(bytes, shifted) == std::unexpected(ground::Error::message));
    auto revision = meters;
    revision.stale_revision = true;
    CHECK(run(bytes, revision) == std::unexpected(ground::Error::inventory));
}

/// @brief Check exact-state rejection and both neighbors of inclusive residual limits.
/// @param bytes Synthetic CDM template.
void independent(const std::string& bytes) {
    constexpr double delta = 0.125;
    const auto below = std::nextafter(delta, 0.);
    const auto above = std::nextafter(delta, 1.);
    Case position{.primary_cdm_x = "7000000.125 [m]"};
    CHECK(run(bytes, position) == std::unexpected(ground::Error::message));
    position.association = ground::IndependentAssociation{below, 0.};
    CHECK(run(bytes, position) == std::unexpected(ground::Error::message));
    position.association->position_limit_m = delta;
    const auto edge = run(bytes, position);
    CHECK(edge);
    position.association->position_limit_m = above;
    const auto accepted = run(bytes, position);
    CHECK(accepted);
    if (edge && accepted) CHECK(edge->local.scope.model != accepted->local.scope.model);

    auto changed = bytes;
    replace(changed, "7500 [m/s]", "7500.125 [m/s]");
    CHECK(run(changed) == std::unexpected(ground::Error::message));
    Case velocity{.association = ground::IndependentAssociation{0., below}};
    CHECK(run(changed, velocity) == std::unexpected(ground::Error::message));
    velocity.association->velocity_limit_m_s = above;
    CHECK(run(changed, velocity));

    auto diagonal = bytes;
    replace(diagonal, "Y = 0 [m]", "Y = 0.125 [m]");
    CHECK(run(diagonal, position) == std::unexpected(ground::Error::message));
    for (double invalid :
         {-1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        for (auto policy : {ground::IndependentAssociation{invalid, 0.},
                            ground::IndependentAssociation{0., invalid}})
            CHECK(run(bytes, {.association = policy}) == std::unexpected(ground::Error::inventory));
    }
}

/// @brief Reject mismatched epochs or frames before either form of association.
/// @param bytes Synthetic CDM template.
void context(const std::string& bytes) {
    auto shifted = bytes;
    replace(shifted, "TCA = 2024-02-29T00:00:00", "TCA = 2024-02-29T00:00:00.000000001");
    auto rotated = bytes;
    replace(rotated, "REF_FRAME = GCRF", "REF_FRAME = EME2000");
    for (auto options : {Case{}, Case{.association = ground::IndependentAssociation{1., 1.}}}) {
        CHECK(run(shifted, options) == std::unexpected(ground::Error::message));
        CHECK(run(rotated, options) == std::unexpected(ground::Error::message));
    }
}
} // namespace

/// @brief Exercise complete replay through the installed ground API.
/// @param argc Argument count.
/// @param argv Executable and path to the public synthetic CDM.
/// @return Zero only if the controls and the declared association rules pass.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1], std::ios::binary);
    if (!input) return 3;
    const std::string bytes{std::istreambuf_iterator<char>(input), {}};
    shared(bytes);
    independent(bytes);
    context(bytes);
    return finish();
}
