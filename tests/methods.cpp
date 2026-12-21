/**
 * @file methods.cpp
 * @brief Verify versioned ground method requests, ordering and explicit failures.
 * @author Watson
 */
#include <conjkit/methods.hpp>
#include "reporting/check.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <string_view>
#include <utility>

namespace {
using namespace conjkit::methods;
namespace pc = conjkit::pc;
namespace sampling = conjkit::sampling;
namespace scaling = conjkit::scaling;

/// @brief Gaussian with a one-meter standard deviation in either direction.
constexpr pc::Plane unit{{0., 0.}, 1., 0., 1.};
/// @brief Known correlated plane with distinct square diagnostics.
constexpr pc::Plane correlated{{3., -1.}, 4., .5, 1.};
/// @brief Independent fixed-workload hit fixture.
constexpr SampleSettings draws{0x123456789abcdef0ULL, 8192, .99};

/**
 * @brief Read a successful result only when the required type was returned.
 * @tparam T Expected native evidence type.
 * @param row Method response.
 * @return Typed evidence or null when unavailable.
 */
template <class T> const T* value(const Record& row) {
    return row.outcome ? std::get_if<T>(&*row.outcome) : nullptr;
}

/**
 * @brief Test both the domain and reason for a failure.
 * @tparam E Expected error domain.
 * @param row Method response.
 * @param reason Expected native or registry fault.
 * @return True only for that exact error.
 */
template <class E> bool failed(const Record& row, E reason) {
    if (row.outcome) return false;
    const auto* error = std::get_if<E>(&row.outcome.error());
    return error && *error == reason;
}

/// @brief Ensure each reference name resolves exactly and cannot invoke a native substitute.
void external_requests() {
    constexpr std::string_view sha = "4d1d54e69f8c425084c6b9dba0ff76ed9201badd";
    constexpr std::array names{"Pc2D_Foster",
                               "PcElrod",
                               "PcCircle",
                               "PcCircleWithConjData",
                               "Pc_CovXCorr",
                               "UsageViolationPc2D",
                               "Pc2D_Hall",
                               "Pc3D_Hall",
                               "PcMultiStep",
                               "PcMultiStepWithSDMC",
                               "PcMultiStepWithPlots",
                               "Pc_SDMC",
                               "Pc_MC_Kep2body_parallel",
                               "MC_Pc_limits",
                               "FrisbeeMaxPc",
                               "PcDilution",
                               "DilutionMaxPc",
                               "Uc2D_Credibility",
                               "Uc3D_Credibility",
                               "EphPc",
                               "EphemerisPc"};
    std::array<Request, names.size()> plan{};
    for (std::size_t i = 0; i < names.size(); ++i) {
        const auto method = find(names[i], sha);
        CHECK(method);
        if (!method) continue;
        const auto* entry = describe(*method);
        CHECK(entry && entry->name == names[i] && entry->revision == sha);
        CHECK(entry && entry->access == Access::unavailable && entry->output == Output::none &&
              entry->workspace == Workspace::none && entry->comparator == Comparator::none);
        CHECK(!find(names[i], native_revision));
        plan[i].method = *method;
    }
    plan.front().options = FosterSettings{};
    std::array<Record, names.size()> rows{};
    const auto result = evaluate(unit, 1., plan, {plan.size(), 0}, rows);
    CHECK(result && result->used == plan.size() && result->attempted == 0 &&
          result->succeeded == 0 && result->trials == 0);
    for (std::size_t i = 0; i < rows.size(); ++i)
        CHECK(rows[i].request.method == plan[i].method && failed(rows[i], Error::unsupported));
    const auto bad_case = find("pc2d_foster", sha);
    CHECK(!bad_case && bad_case.error() == LookupError::unknown_method);
    const auto bad_rev = find("Pc2D_Foster", sha.substr(0, 7));
    CHECK(!bad_rev && bad_rev.error() == LookupError::wrong_revision);
    CHECK(!describe(static_cast<Method>(255)));
}

/// @brief Verify unique revision keys and that native identifiers describe executable studies.
void native_registry() {
    const std::array methods{
        Request{Method::elrod}, Request{Method::elrod, pc::ElrodOptions{.order = 33}},
        Request{Method::principal_equal_area_square}, Request{Method::elrod, FosterSettings{}}};
    std::array<Record, 4> rows{};
    auto report = evaluate(unit, 1., methods, {4, 0}, rows);
    CHECK(report && report->attempted == 3 && report->succeeded == 3);
    CHECK(value<pc::ElrodEstimate>(rows[0]) && value<pc::ElrodEstimate>(rows[1]));
    CHECK(value<pc::Estimate>(rows[2]) && failed(rows[3], Error::wrong_options));
    constexpr std::array names{
        std::pair{"conjkit.pc.disk", Method::disk},
        std::pair{"conjkit.pc.elrod", Method::elrod},
        std::pair{"conjkit.pc.principal_circle", Method::principal_circle},
        std::pair{"conjkit.pc.principal_equal_area_square", Method::principal_equal_area_square},
        std::pair{"conjkit.pc.principal_square", Method::principal_square},
        std::pair{"conjkit.pc.foster.circle", Method::foster_circle},
        std::pair{"conjkit.pc.foster.square", Method::foster_square},
        std::pair{"conjkit.pc.foster.equal_area_square", Method::foster_equal_area_square},
        std::pair{"conjkit.sampling.disk", Method::sample_disk},
        std::pair{"conjkit.scaling.global_bound", Method::global_bound}};
    for (const auto& [name, expected] : names) {
        const auto id = find(name, native_revision);
        CHECK(id && *id == expected && !find(name, cara_revision));
        if (!id) continue;
        const auto* entry = describe(*id);
        CHECK(entry && entry->access == Access::ground_study &&
              entry->input == Input::plane_and_radius &&
              entry->workspace == Workspace::fixed_local);
        CHECK(entry && entry->output != Output::none && entry->comparator != Comparator::none &&
              entry->options != OptionKind::unavailable);
    }
    constexpr std::array specialized{"conjkit.uncertainty.correlate",
                                     "conjkit.uncertainty.frisbee",
                                     "conjkit.uncertainty.maximum",
                                     "conjkit.rates.instantaneous",
                                     "conjkit.rates.hall_2d",
                                     "conjkit.rates.integrate",
                                     "conjkit.ephemeris_pc.evaluate",
                                     "conjkit.sequence.run",
                                     "conjkit.sequence.applicability",
                                     "conjkit.credibility.disk",
                                     "conjkit.credibility.sphere",
                                     "conjkit.credibility.maximum",
                                     "conjkit.orbital_sampling.sample",
                                     "conjkit.bfmc.read",
                                     "conjkit.hall.assess",
                                     "conjkit.hall.two_dimensional",
                                     "conjkit.hall.three_dimensional",
                                     "conjkit.sdmc.run",
                                     "conjkit.simulation.run",
                                     "conjkit.multistep.run",
                                     "conjkit.uncertainty.dcp",
                                     "conjkit.uncertainty.dilution",
                                     "conjkit.credibility.peak",
                                     "conjkit.diagnostics.circle"};
    for (const auto name : specialized) {
        auto id = find(name, native_revision);
        CHECK(id);
        if (!id) continue;
        const auto* e = describe(*id);
        CHECK(e && e->access == Access::ground_study && e->input != Input::unavailable &&
              e->input != Input::plane_and_radius && e->workspace != Workspace::none);
        const std::array plan{Request{*id}};
        std::array<Record, 1> output{};
        auto r = evaluate(unit, 1., plan, {1, 0}, output);
        CHECK(r && r->attempted == 0 && failed(output[0], Error::wrong_input));
    }
    CHECK(native_revision == "conjkit-study-v2");
    CHECK(!find("conjkit.pc.disk", "conjkit-study-v1"));
    for (auto method : {Method::sequence_run, Method::multistep_run}) {
        const auto* entry = describe(method);
        CHECK(entry && entry->output == Output::trace &&
              entry->comparator == Comparator::decisions);
    }
    for (auto method : {Method::sample_disk, Method::sdmc_run, Method::simulation_run}) {
        const auto* entry = describe(method);
        CHECK(entry && entry->output == Output::sample &&
              entry->comparator == Comparator::counts_and_limits);
    }
    for (auto method : {Method::hall_two, Method::rates_hall_2d}) {
        const auto* entry = describe(method);
        CHECK(entry && entry->output == Output::count &&
              entry->comparator == Comparator::numerical);
    }
    const auto entries = registry();
    unsigned plane = 0, campaign = 0, selectors = 0;
    for (const auto& e : entries) {
        CHECK(!e.accepts("") && !e.accepts("Encounter_Plane") && !e.accepts("unknown"));
        CHECK(e.request_type.empty() == (e.access == Access::unavailable));
        CHECK(e.settings.empty() == (e.access == Access::unavailable));
        CHECK(e.selector_revision.empty() == (e.output != Output::trace));
        CHECK(e.accepts("encounter_plane") == (e.adapter == Adapter::plane));
        CHECK(e.accepts("supplied_ephemerides") ==
              (e.adapter == Adapter::plane || e.adapter == Adapter::ephemeris));
        plane += e.accepts("encounter_plane");
        campaign += e.accepts("supplied_ephemerides");
        selectors += !e.selector_revision.empty();
    }
    CHECK(plane == 10 && campaign == 11 && selectors == 2);
    for (std::size_t i = 0; i < entries.size(); ++i) {
        const auto& entry = entries[i];
        CHECK(describe(entry.method) == &entry);
        CHECK(find(entry.name, entry.revision) == entry.method);
    }
}

/// @brief Keep disk comparisons separate from counts, bounds, sample fractions and squares.
void contracts() {
    using enum Method;
    for (auto m : {disk, principal_circle, elrod, foster_circle, principal_square, foster_square,
                   principal_equal_area_square, foster_equal_area_square}) {
        const auto& entry = *describe(m);
        CHECK(entry.is_disk() ==
              (m == disk || m == principal_circle || m == elrod || m == foster_circle));
        const auto fixed = entry.contract(Source::plane);
        const auto visit = entry.contract(Source::campaign);
        CHECK(fixed.supported && !fixed.local() && fixed.quantity == Quantity::plane_pc);
        CHECK(visit.supported && visit.local() && visit.quantity == Quantity::plane_pc);
    }
    for (auto m : {sample_disk, global_bound}) {
        const auto& entry = *describe(m);
        const auto result = entry.contract(Source::campaign);
        CHECK(!entry.is_disk() && result.local() && result.supported);
        CHECK(result.quantity ==
              (m == sample_disk ? Quantity::sample_fraction : Quantity::upper_bound));
    }
    const auto& history = *describe(ephemeris_pc_evaluate);
    const auto count = history.contract(Source::campaign);
    CHECK(count.supported && !count.local() && count.quantity == Quantity::expected_inward_entries);
    CHECK(!history.contract(Source::plane).supported);
    CHECK(describe(hall_three)->contract(Source::local_encounter).supported);
    CHECK(!describe(hall_three)->contract(Source::campaign).supported);
    CHECK(!describe(diagnostics_circle)->contract(Source::local_encounter).supported);
    CHECK(describe(sdmc_run)->contract(Source::generated_ensemble).supported);
    CHECK(!describe(sdmc_run)->contract(Source::imported_evidence).supported);
    CHECK(describe(bfmc_read)->contract(Source::imported_evidence).supported);
    CHECK(!describe(Pc2D_Foster)->contract(Source::plane).supported);
}

/// @brief Validate physical settings before any expensive study work.
void option_boundaries() {
    using enum Method;
    CHECK(!valid_plane_request({principal_circle, pc::PrincipalOptions{0}}));
    CHECK(valid_plane_request({principal_circle, pc::PrincipalOptions{65536}}));
    CHECK(!valid_plane_request({principal_circle, pc::PrincipalOptions{65537}}));
    CHECK(valid_plane_request({elrod, pc::ElrodOptions{5, 6}}));
    CHECK(!valid_plane_request({elrod, pc::ElrodOptions{5, 5}}));
    CHECK(!valid_plane_request({elrod, pc::ElrodOptions{65536, 65537}}));
    CHECK(!valid_plane_request({elrod, FosterSettings{}}));
    CHECK(valid_plane_request({foster_circle, FosterSettings{.max_refinements = 9}}));
    CHECK(!valid_plane_request({foster_circle, FosterSettings{.max_refinements = 10}}));
    CHECK(!valid_plane_request({foster_circle, FosterSettings{.relative_tolerance = 1.}}));
    const Request floor{elrod, pc::ElrodOptions{.minimum_variance_m2 = 0.25}};
    CHECK(floor.minimum_variance_m2() == 0.25);
    const Request no_floor{foster_circle, FosterSettings{.minimum_variance_m2 = -0.}};
    CHECK(!std::signbit(no_floor.minimum_variance_m2()));
    CHECK(Request{disk}.minimum_variance_m2() == 0.);
    CHECK(!valid_plane_request({sample_disk}));
    CHECK(valid_plane_request({sample_disk, draws}));
    CHECK(
        !valid_plane_request({sample_disk, SampleSettings{1, sampling::max_shard_trials + 1, .9}}));
}

/// @brief Exercise every native route in one deliberately unsorted plan with repeated rows.
void ordered_study() {
    using enum Method;
    constexpr std::array plan{Request{foster_square},      Request{disk},
                              Request{sample_disk, draws}, Request{foster_equal_area_square},
                              Request{principal_square},   Request{global_bound},
                              Request{foster_circle},      Request{disk}};
    std::array<Record, plan.size() + 1> rows{};
    static_assert(noexcept(evaluate(correlated, 1.5, plan, {8, 8192}, rows)));
    const auto result = evaluate(correlated, 1.5, plan, {8, 8192}, rows);
    CHECK(result && result->used == plan.size() && result->attempted == 8 &&
          result->succeeded == 8 && result->trials == 8192);
    for (std::size_t i = 0; i < plan.size(); ++i)
        CHECK(rows[i].outcome && rows[i].request.method == plan[i].method);
    CHECK(failed(rows.back(), Error::unwritten));
    const auto* square = value<pc::FosterEstimate>(rows[0]);
    CHECK(square && square->region == pc::FosterRegion::square &&
          std::abs(square->probability - .11946001190614038) < 1e-13);
    const auto* equal = value<pc::FosterEstimate>(rows[3]);
    CHECK(equal && equal->region == pc::FosterRegion::equal_area_square &&
          std::abs(equal->probability - .090963310439671894) < 1e-13);
    const auto* circle = value<pc::FosterEstimate>(rows[6]);
    CHECK(circle && circle->region == pc::FosterRegion::circle &&
          std::abs(circle->probability - .09191080184716927) < 1e-13);
    const auto* original = value<pc::Estimate>(rows[1]);
    const auto* repeat = value<pc::Estimate>(rows[7]);
    CHECK(original && repeat && original->evaluations > 0 &&
          original->evaluations == repeat->evaluations &&
          original->probability == repeat->probability &&
          std::abs(original->probability - .09191080184716927) < 1e-13);
    const auto* principal = value<pc::Estimate>(rows[4]);
    const auto direct = pc::principal_square(correlated, 1.5);
    CHECK(principal && direct && principal->probability == direct->probability);
    const auto* bound = value<scaling::Bound>(rows[5]);
    const auto envelope = scaling::global_bound(correlated, 1.5);
    CHECK(bound && envelope && bound->probability_upper == envelope->probability_upper &&
          bound->source == envelope->source);
    const auto* settings = std::get_if<SampleSettings>(&rows[2].request.options);
    CHECK(settings && settings->seed == draws.seed && settings->trials == draws.trials &&
          settings->confidence == draws.confidence);
}

/// @brief Retain failures from different kernels and respect each explicit option.
void mixed_status() {
    using enum Method;
    constexpr std::array plan{
        Request{principal_square},
        Request{disk},
        Request{foster_circle, FosterSettings{pc::ZeroMiss::plane_axes, 1}},
        Request{disk, draws},
        Request{sample_disk},
        Request{static_cast<Method>(255)},
        Request{foster_square, draws},
        Request{sample_disk, FosterSettings{}},
        Request{sample_disk, SampleSettings{1, sampling::max_shard_trials + 1, .95}},
        Request{global_bound, FosterSettings{}},
        Request{global_bound}};
    std::array<Record, plan.size()> rows{};
    const auto r = evaluate({{1., 0.}, 1., 0., 1.}, 1., plan, {plan.size(), 2'000'000}, rows);
    CHECK(r && r->used == plan.size() && r->attempted == 5 && r->succeeded == 2 && r->trials == 0);
    CHECK(failed(rows[0], pc::Error::ambiguous_axes));
    CHECK(value<pc::Estimate>(rows[1]));
    CHECK(failed(rows[2], pc::FosterError::no_convergence));
    for (auto i : {3, 4, 6, 7, 9})
        CHECK(failed(rows[i], Error::wrong_options));
    CHECK(failed(rows[5], Error::unknown_method));
    CHECK(failed(rows[8], sampling::Error::work_limit));
    CHECK(value<scaling::Bound>(rows[10]));

    constexpr std::array zero{Request{foster_square},
                              Request{foster_square, FosterSettings{pc::ZeroMiss::plane_axes}},
                              Request{sample_disk, draws}, Request{global_bound}};
    const auto centered = evaluate(unit, 1., zero, {4, 8192}, rows);
    CHECK(centered && centered->attempted == 4 && centered->succeeded == 3 &&
          centered->trials == 8192);
    CHECK(failed(rows[0], pc::FosterError::undefined_axis));
    const auto* square = value<pc::FosterEstimate>(rows[1]);
    CHECK(square && std::abs(square->probability - .4660649426743923) < 1e-13);
    const auto* sample = value<Sample>(rows[2]);
    CHECK(sample && sample->counts.trials == 8192 && sample->counts.hits == 3273 &&
          sample->fraction == 3273. / 8192 && sample->limits.confidence == .99 &&
          sample->limits.lower < -std::expm1(-.5) && sample->limits.upper > -std::expm1(-.5));
    auto strict = zero;
    strict[0].options = FosterSettings{.covariance_policy = pc::CovariancePolicy::strict};
    strict[1].options = FosterSettings{.zero_miss = pc::ZeroMiss::plane_axes,
                                       .covariance_policy = pc::CovariancePolicy::strict};
    const auto malformed = evaluate({{1., 0.}, 1., 1., 1.}, 1., strict, {4, 8192}, rows);
    CHECK(malformed && malformed->attempted == 4 && !malformed->succeeded && !malformed->trials);
    CHECK(failed(rows[0], pc::FosterError::covariance));
    CHECK(failed(rows[1], pc::FosterError::covariance));
    CHECK(failed(rows[2], sampling::Error::covariance));
    CHECK(failed(rows[3], scaling::Error::covariance));
    CHECK(!rows[0].covariance_audit() && !rows[3].covariance_audit());
}

/// @brief Deny over-budget rows without reducing the fixed sample size or dropping later rows.
void budget() {
    using enum Method;
    constexpr SampleSettings maximum{9, std::numeric_limits<std::uint64_t>::max(), .95};
    constexpr SampleSettings small{7, 10, .95};
    constexpr std::array plan{Request{sample_disk, small}, Request{sample_disk, maximum},
                              Request{sample_disk, draws}, Request{sample_disk, small},
                              Request{sample_disk, small}, Request{global_bound}};
    std::array<Record, plan.size()> rows{};
    const auto r = evaluate({{100., 0.}, 1., 0., 1.}, 1., plan, {plan.size(), 20}, rows);
    CHECK(r && r->used == 6 && r->attempted == 3 && r->succeeded == 3 && r->trials == 20);
    for (auto i : {1, 2, 4})
        CHECK(failed(rows[i], Error::trial_budget));
    for (auto i : {0, 3}) {
        const auto* sample = value<Sample>(rows[i]);
        CHECK(sample && sample->counts.trials == 10 && sample->counts.hits == 0 &&
              sample->fraction == 0. && sample->limits.lower == 0. &&
              std::abs(sample->limits.upper - .25886555089305224) < 1e-14);
    }
    CHECK(value<scaling::Bound>(rows[5]));

    auto fault = evaluate(unit, 1., {}, {0, 0}, rows);
    CHECK(!fault && fault.error() == PlanError::empty_plan);
    fault = evaluate(unit, 1., plan, {5, 20}, rows);
    CHECK(!fault && fault.error() == PlanError::request_budget);
    fault = evaluate(unit, 1., plan, {6, 20}, std::span{rows}.first(5));
    CHECK(!fault && fault.error() == PlanError::insufficient_storage);
    const auto* previous = value<Sample>(rows[0]);
    CHECK(previous && previous->counts.hits == 0 && value<scaling::Bound>(rows[5]));
}

/// @brief Preserve completed trials and fail the requested estimate if its limits are invalid.
void confidence_failure() {
    constexpr std::array plan{
        Request{Method::sample_disk, SampleSettings{draws.seed, draws.trials, 1.}},
        Request{Method::sample_disk, draws}};
    std::array<Record, 2> rows{};
    const auto r = evaluate(unit, 1., plan, {2, 8192}, rows);
    CHECK(r && r->attempted == 1 && r->succeeded == 0 && r->trials == 8192);
    const auto* limits =
        rows[0].outcome ? nullptr : std::get_if<LimitFailure>(&rows[0].outcome.error());
    CHECK(limits && limits->cause == sampling::Error::invalid_input &&
          limits->counts.trials == 8192 && limits->counts.hits == 3273);
    CHECK(failed(rows[1], Error::trial_budget));
}

/// @brief Preserve an unavailable method between two successful rows.
void unsupported_middle() {
    constexpr std::array plan{Request{Method::disk}, Request{Method::Pc2D_Foster},
                              Request{Method::foster_circle}};
    std::array<Record, 3> rows{};
    const auto r = evaluate(unit, 1., plan, {3, 0}, rows);
    CHECK(r && r->used == 3 && r->attempted == 2 && r->succeeded == 2);
    CHECK(value<pc::Estimate>(rows[0]) && failed(rows[1], Error::unsupported) &&
          value<pc::FosterEstimate>(rows[2]));
}
} // namespace

/**
 * @brief Exercise the static registry and ordered ground comparisons.
 * @return Nonzero on any failed check.
 */
int main() {
    // Each registry category has one stable name, and the views partition the catalog.
    static_assert(name(Family::plane) == "plane" && name(Family::ephemeris) == "ephemeris");
    static_assert(name(Input::unavailable) == "unavailable" && name(Input::product) == "product");
    static_assert(name(OptionKind::principal) == "principal" &&
                  name(OptionKind::specialized) == "specialized");
    static_assert(name(Output::none) == "none" && name(Output::geometry) == "geometry");
    static_assert(name(Workspace::fixed_local) == "fixed_local" &&
                  name(Workspace::dynamic) == "dynamic");
    static_assert(name(Comparator::counts_and_limits) == "counts_and_limits" &&
                  name(Comparator::decisions) == "decisions");
    static_assert(name(Adapter::reference) == "reference" &&
                  name(Adapter::specialized) == "specialized");
    std::size_t runnable{}, pinned{}, planar{};
    for (const auto& entry : executable())
        runnable += entry.executable() && entry.access == Access::ground_study;
    for (const auto& entry : references())
        pinned += !entry.executable() && entry.access == Access::unavailable;
    for (const auto& entry : supporting(Source::plane))
        planar += entry.contract(Source::plane).supported;
    CHECK(runnable == 34 && pinned == 21 && runnable + pinned == registry().size());
    CHECK(planar > 0 && planar < runnable);
    external_requests();
    native_registry();
    contracts();
    option_boundaries();
    ordered_study();
    mixed_status();
    budget();
    confidence_failure();
    unsupported_middle();
    return finish();
}
