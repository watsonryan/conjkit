/**
 * @file catalog.cpp
 * @brief Verify the published method descriptions and the pinned reference identities.
 * @author Watson
 */
#include <conjkit/catalog.hpp>
#include "reporting/check.hpp"

#include <array>
#include <string_view>
#include <utility>

namespace {
using namespace conjkit;
using namespace conjkit::catalog;
using methods::Method;

/// @brief Require one complete description for each executable method, in registry order.
void descriptions_follow_the_registry() {
    const auto registry = methods::registry();
    const auto described = descriptions();
    CHECK(described.size() == registry.size() && described.size() == 34);
    if (described.size() != registry.size()) return;
    for (std::size_t i = 0; i < registry.size(); ++i) {
        const auto& d = described[i];
        CHECK(d.method == registry[i].method && description(d.method) == &d);
        CHECK(!d.request_type.empty() && !d.settings.empty() && !d.domain.empty() &&
              !d.assumptions.empty() && !d.budget.empty());
        const bool plane = registry[i].adapter == methods::Adapter::plane;
        CHECK((d.input == Input::plane_and_radius) == plane);
        CHECK((d.input == Input::tracks) == (registry[i].adapter == methods::Adapter::ephemeris));
        if (plane)
            CHECK(d.workspace == Workspace::fixed_local && d.request_type == "methods::Request" &&
                  d.domain == "local_plane" && d.assumptions == "projected Gaussian covariance");
    }
    CHECK(!description(Method::unknown) && !description(static_cast<Method>(255)));
}

/// @brief Check the comparison and work storage that the inventory publishes per method.
void published_contracts() {
    for (auto method : {Method::sequence_run, Method::multistep_run}) {
        const auto* d = description(method);
        CHECK(d && d->comparator == Comparator::decisions && d->family == Family::composite);
    }
    for (auto method : {Method::sample_disk, Method::sdmc_run, Method::simulation_run}) {
        const auto* d = description(method);
        CHECK(d && d->comparator == Comparator::counts_and_limits && d->family == Family::sampling);
    }
    for (auto method : {Method::hall_two, Method::rates_hall_2d}) {
        const auto* d = description(method);
        CHECK(d && d->comparator == Comparator::numerical && d->family == Family::time_dependent);
    }
    const auto* bound = description(Method::global_bound);
    CHECK(bound && bound->comparator == Comparator::inequality && bound->budget == "fixed" &&
          bound->settings == "none");
    const auto* sample = description(Method::sample_disk);
    CHECK(sample && sample->settings == "required seed, trials and confidence" &&
          sample->budget == "trials");
    const auto* tracks = description(Method::ephemeris_pc_evaluate);
    CHECK(tracks && tracks->request_type == "study::Campaign" &&
          tracks->workspace == Workspace::dynamic && tracks->domain == "finite_window" &&
          tracks->assumptions == "independent tracks with covariance support");
    const auto* hall = description(Method::hall_three);
    CHECK(hall && hall->input == Input::encounter && hall->request_type == "adapters::Hall" &&
          hall->assumptions == "common epoch and validated dependence");
}

/// @brief Ensure each reference name resolves exactly and never to an executable method.
void reference_identities() {
    constexpr std::array names{std::pair{"Pc2D_Foster", Family::plane},
                               std::pair{"PcElrod", Family::plane},
                               std::pair{"PcCircle", Family::plane},
                               std::pair{"PcCircleWithConjData", Family::plane},
                               std::pair{"Pc_CovXCorr", Family::correlation},
                               std::pair{"UsageViolationPc2D", Family::correlation},
                               std::pair{"Pc2D_Hall", Family::time_dependent},
                               std::pair{"Pc3D_Hall", Family::time_dependent},
                               std::pair{"PcMultiStep", Family::composite},
                               std::pair{"PcMultiStepWithSDMC", Family::composite},
                               std::pair{"PcMultiStepWithPlots", Family::composite},
                               std::pair{"Pc_SDMC", Family::sampling},
                               std::pair{"Pc_MC_Kep2body_parallel", Family::sampling},
                               std::pair{"MC_Pc_limits", Family::sampling},
                               std::pair{"FrisbeeMaxPc", Family::scaling},
                               std::pair{"PcDilution", Family::scaling},
                               std::pair{"DilutionMaxPc", Family::scaling},
                               std::pair{"Uc2D_Credibility", Family::credibility},
                               std::pair{"Uc3D_Credibility", Family::credibility},
                               std::pair{"EphPc", Family::ephemeris},
                               std::pair{"EphemerisPc", Family::ephemeris}};
    CHECK(cara_revision == "4d1d54e69f8c425084c6b9dba0ff76ed9201badd");
    const auto pinned = references();
    CHECK(pinned.size() == names.size());
    if (pinned.size() != names.size()) return;
    for (std::size_t i = 0; i < names.size(); ++i) {
        const auto& [name, family] = names[i];
        CHECK(pinned[i].name == name && pinned[i].revision == cara_revision &&
              pinned[i].family == family);
        const auto found = find_reference(name, cara_revision);
        CHECK(found && *found == &pinned[i]);
        const auto native = find_reference(name, methods::native_revision);
        CHECK(!native && native.error() == methods::LookupError::wrong_revision);
        // A reference name never selects a native substitute.
        const auto substitute = methods::find(name, cara_revision);
        CHECK(!substitute && substitute.error() == methods::LookupError::unknown_method);
    }
    const auto bad_case = find_reference("pc2d_foster", cara_revision);
    CHECK(!bad_case && bad_case.error() == methods::LookupError::unknown_method);
    const auto bad_revision = find_reference("Pc2D_Foster", cara_revision.substr(0, 7));
    CHECK(!bad_revision && bad_revision.error() == methods::LookupError::wrong_revision);
    for (const auto& entry : methods::registry()) {
        const auto reference = find_reference(entry.name, entry.revision);
        CHECK(!reference && reference.error() == methods::LookupError::unknown_method);
    }
}

/// @brief Check the stable identifiers and the two integer codes the inventory publishes.
void published_names() {
    CHECK(name(Family::plane) == "plane" && name(Family::time_dependent) == "time_dependent" &&
          name(Family::ephemeris) == "ephemeris");
    CHECK(name(Input::plane_and_radius) == "plane_and_radius" && name(Input::product) == "product");
    CHECK(name(Workspace::fixed_local) == "fixed_local" && name(Workspace::dynamic) == "dynamic");
    CHECK(name(Comparator::numerical) == "numerical" &&
          name(Comparator::counts_and_limits) == "counts_and_limits" &&
          name(Comparator::inequality) == "inequality" &&
          name(Comparator::decisions) == "decisions");
    CHECK(name(methods::OptionKind::none) == "none" &&
          name(methods::OptionKind::specialized) == "specialized");
    CHECK(name(methods::Output::disk) == "disk" && name(methods::Output::geometry) == "geometry");
    CHECK(name(methods::Adapter::plane) == "plane" &&
          name(methods::Adapter::ephemeris) == "ephemeris" &&
          name(methods::Adapter::specialized) == "specialized");
    CHECK(name(static_cast<Family>(200)) == "unknown" && name(static_cast<Input>(0)) == "unknown" &&
          name(static_cast<methods::Output>(0)) == "unknown");
    CHECK(static_cast<unsigned>(Input::plane_and_radius) == 1 &&
          static_cast<unsigned>(Input::product) == 14);
    CHECK(static_cast<unsigned>(methods::Output::disk) == 1 &&
          static_cast<unsigned>(methods::Output::geometry) == 16);
}
} // namespace

/// @brief Run the catalog checks.
/// @return Zero if every check passes.
int main() {
    descriptions_follow_the_registry();
    published_contracts();
    reference_identities();
    published_names();
    return finish();
}
