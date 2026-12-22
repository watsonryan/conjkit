/**
 * @file adapters.cpp
 * @brief Compare named native study requests with direct kernel calls on fixed synthetic cases.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include <conjkit/adapters.hpp>
#include <conjkit/study.hpp>
#include <array>
#include <cmath>
#include <set>
#include <string>
#include <string_view>

namespace {
using namespace conjkit;
namespace a = conjkit::adapters;
using namespace std::literals;

/// @brief Frozen v2 roster independent of registry storage, ordering and enumerator values.
constexpr std::array<std::string_view, 34> native{"conjkit.pc.disk",
                                                  "conjkit.pc.principal_circle",
                                                  "conjkit.pc.elrod",
                                                  "conjkit.pc.principal_equal_area_square",
                                                  "conjkit.pc.principal_square",
                                                  "conjkit.pc.foster.circle",
                                                  "conjkit.pc.foster.square",
                                                  "conjkit.pc.foster.equal_area_square",
                                                  "conjkit.sampling.disk",
                                                  "conjkit.scaling.global_bound",
                                                  "conjkit.ephemeris_pc.evaluate",
                                                  "conjkit.hall.assess",
                                                  "conjkit.hall.two_dimensional",
                                                  "conjkit.hall.three_dimensional",
                                                  "conjkit.multistep.run",
                                                  "conjkit.diagnostics.circle",
                                                  "conjkit.rates.instantaneous",
                                                  "conjkit.rates.hall_2d",
                                                  "conjkit.rates.integrate",
                                                  "conjkit.sequence.run",
                                                  "conjkit.sequence.applicability",
                                                  "conjkit.orbital_sampling.sample",
                                                  "conjkit.sdmc.run",
                                                  "conjkit.simulation.run",
                                                  "conjkit.bfmc.read",
                                                  "conjkit.uncertainty.correlate",
                                                  "conjkit.uncertainty.frisbee",
                                                  "conjkit.uncertainty.maximum",
                                                  "conjkit.uncertainty.dcp",
                                                  "conjkit.uncertainty.dilution",
                                                  "conjkit.credibility.disk",
                                                  "conjkit.credibility.sphere",
                                                  "conjkit.credibility.maximum",
                                                  "conjkit.credibility.peak"};
/// @brief Exact revision under test.
constexpr auto revision = "conjkit-study-v2"sv;
/// @brief Unit position covariance in square meters.
constexpr Covariance3 unit{{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
/// @brief Simple plane with independent principal axes.
constexpr pc::Plane disk_plane{{2., 0.}, 1., 0., 1.};
/// @brief Accumulate successful specialized direct comparisons.
std::set<std::string_view> passed;

/// @brief Check dispatch rejection separately from numerical errors.
/// @param request Complete typed request.
/// @param code Expected preflight rejection.
void reject(const a::Request& request, a::Error code) {
    const auto result = a::evaluate(request);
    CHECK(!result && result.error() == code);
}

/// @brief Match public metadata against the frozen roster, rejecting every reference-only name.
void inventory() {
    using enum methods::Adapter;
    const auto registry = methods::registry();
    CHECK(registry.size() == 34 && catalog::descriptions().size() == registry.size());
    std::set<std::string_view> references;
    std::set<std::string_view> actual;
    for (const auto& row : catalog::references()) {
        CHECK(row.revision == catalog::cara_revision);
        reject({row.name, row.revision, a::Hall{}}, a::Error::reference_only);
        reject({row.name, revision, a::Hall{}}, a::Error::wrong_revision);
        references.insert(row.name);
    }
    for (const auto& row : registry) {
        const auto* published = catalog::description(row.method);
        CHECK(row.revision == revision && !row.provider.empty() && published &&
              !published->domain.empty() && !published->assumptions.empty() &&
              !published->budget.empty());
        CHECK(actual.insert(row.name).second);
        reject({row.name, revision, {}}, a::Error::wrong_input);
    }
    CHECK(actual == std::set<std::string_view>(native.begin(), native.end()));
    CHECK(references.size() == 21 && references.contains("Pc2D_Hall"));
    for (std::size_t i = 0; i < native.size(); ++i) {
        const auto id = methods::find(native[i], revision);
        CHECK(id && methods::describe(*id)->adapter == (i < 10    ? plane
                                                        : i == 10 ? ephemeris
                                                                  : specialized));
    }
    reject({"conjkit.Hall.assess", revision, {}}, a::Error::unknown_method);
    reject({native[11], "conjkit-study-v1", {}}, a::Error::wrong_revision);
}

/// @brief Execute one specialized method under its persistent identifier.
/// @tparam Result Full native result including numerical errors.
/// @tparam Predicate Comparison of method-specific diagnostics.
/// @param name Independently pinned name.
/// @param input Complete typed problem.
/// @param direct Direct kernel call on the same inputs.
/// @param same Method-specific comparison.
template <class Result, class Predicate>
void route(std::string_view name, a::Input input, const Result& direct, Predicate same) {
    const auto via = a::evaluate({name, revision, input, 16});
    const auto* result = via ? std::get_if<Result>(&*via) : nullptr;
    const bool ok = result && *result && direct && same(**result, *direct);
    if (!ok)
        std::fprintf(stderr, "Native comparison failed for %.*s\n", static_cast<int>(name.size()),
                     name.data());
    CHECK(ok);
    if (ok) CHECK(passed.insert(name).second);
}

/// @brief Exercise all ten projected methods in the installed comparison API, plus failures.
void planes() {
    constexpr pc::Plane input{{3., -1.}, 4., .5, 1.};
    constexpr double radius = 1.5;
    constexpr methods::SampleSettings plan{17, 16, .95};
    study::StudySpec spec{study::Plane{input, radius}, {}, {10, 16}};
    for (std::size_t i = 0; i < 10; ++i) {
        const auto id = methods::find(native[i], revision);
        CHECK(id);
        if (!id) return;
        auto& request = spec.methods.emplace_back().request;
        request.method = *id;
        if (i == 8) request.options = plan;
        const methods::Request invalid{*id, i == 8 ? methods::Options{methods::FosterSettings{}}
                                                   : methods::Options{plan}};
        methods::Record denied;
        const auto bad = methods::evaluate(input, {radius}, {&invalid, 1}, {1, 16}, {&denied, 1});
        CHECK(bad && !denied.outcome && std::get_if<methods::Error>(&denied.outcome.error()) &&
              std::get<methods::Error>(denied.outcome.error()) == methods::Error::wrong_options);
    }
    const auto prepared = study::prepare(spec);
    CHECK(prepared);
    if (!prepared) return;
    study::Workspace workspace;
    const auto result = study::execute(*prepared, workspace);
    CHECK(result && result->complete() && result->rows.size() == 10 && workspace.trials == 16);
    if (!result || result->rows.size() != 10 || !result->complete()) return;
    const auto& rows = result->rows;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = rows[i];
        CHECK(row.ordinal == i && row.plane &&
              row.plane->request.method == spec.methods[i].request.method && row.plane->outcome &&
              row.measurement());
        if (!row.plane || !row.plane->outcome || !row.measurement()) return;
    }
    const auto probability = [&](std::size_t i) {
        return std::get<study::CollisionProbability>(*rows[i].measurement()).value;
    };
    const auto regular = [&](std::size_t i, const auto& direct) {
        const auto* value = std::get_if<pc::Estimate>(&*rows[i].plane->outcome);
        CHECK(value && direct && direct->probability == probability(i) &&
              value->probability == direct->probability);
    };
    regular(0, pc::disk(input, {radius}));
    const auto principal = pc::principal_circle(input, {radius});
    const auto* projected = std::get_if<pc::PrincipalEstimate>(&*rows[1].plane->outcome);
    CHECK(principal && projected && projected->effective_mode == principal->effective_mode &&
          principal->estimate.probability == probability(1));
    const auto elrod = pc::elrod(input, {radius});
    const auto* reverse = std::get_if<pc::ElrodEstimate>(&*rows[2].plane->outcome);
    CHECK(elrod && reverse && reverse->reverse_cholesky_m == elrod->reverse_cholesky_m &&
          elrod->probability == probability(2));
    regular(3, pc::principal_equal_area_square(input, {radius}));
    regular(4, pc::principal_square(input, {radius}));
    const std::array shapes{pc::FosterRegion::circle, pc::FosterRegion::square,
                            pc::FosterRegion::equal_area_square};
    for (std::size_t i = 0; i < shapes.size(); ++i) {
        const auto& row = rows[5 + i];
        const auto* foster = std::get_if<pc::FosterEstimate>(&*row.plane->outcome);
        const auto direct = pc::foster(input, {radius}, {shapes[i]});
        CHECK(foster && direct && foster->region == shapes[i] &&
              direct->miss_axis == foster->miss_axis && direct->probability == probability(5 + i));
    }
    const auto disk = sampling::disk({input, radius, plan.seed, plan.trials}, 0, plan.trials);
    const auto* counts = std::get_if<methods::Sample>(&*rows[8].plane->outcome);
    CHECK(disk && counts && counts->counts.hits == disk->hits && counts->counts.trials == 16 &&
          counts->limits.confidence == plan.confidence &&
          std::get<study::SampleFraction>(*rows[8].measurement()).value == counts->fraction &&
          rows[8].quantity() == study::Quantity::sample_fraction);
    const auto envelope = scaling::global_bound(input, {radius});
    const auto* bound = std::get_if<scaling::Bound>(&*rows[9].plane->outcome);
    CHECK(bound && envelope &&
          envelope->probability_upper ==
              std::get<study::ProbabilityUpperBound>(*rows[9].measurement()).value &&
          bound->source == envelope->source && rows[9].quantity() == study::Quantity::upper_bound);
}

/// @brief Check stable ordinals, distinct seeds, failed confidence calculations and budget
/// exhaustion.
void order() {
    using M = methods::Method;
    constexpr pc::Plane input{{3., -1.}, 4., .5, 1.};
    constexpr methods::SampleSettings first{17, 16, .95}, second{29, 16, .99};
    study::StudySpec spec{study::Plane{input, 1.5},
                          {{{M::disk}},
                           {{M::elrod}},
                           {{M::disk}},
                           {{M::sample_disk, first}},
                           {{M::sample_disk, second}}},
                          {5, 16}};
    const auto prepared = study::prepare(spec);
    CHECK(prepared);
    if (!prepared) return;
    study::Workspace w;
    const auto out = study::execute(*prepared, w);
    CHECK(out && !out->complete() && w.trials == 16 && out->rows.size() == 5);
    if (!out || out->rows.size() != 5) return;
    const auto& rows = out->rows;
    for (std::size_t i = 0; i < 5; ++i) {
        CHECK(rows[i].ordinal == i && rows[i].plane &&
              rows[i].plane->request.method == spec.methods[i].request.method);
        if (!rows[i].plane) return;
        if (i >= 3) {
            const auto* options =
                std::get_if<methods::SampleSettings>(&rows[i].plane->request.options);
            const auto expected = i == 3 ? first : second;
            CHECK(options && options->seed == expected.seed &&
                  options->confidence == expected.confidence && options->trials == expected.trials);
        }
    }
    CHECK(rows[0].measurement() && rows[0].measurement() == rows[2].measurement() &&
          rows[1].measurement() && rows[3].measurement() && !rows[4].measurement());
    const auto& failure = rows[4].plane->outcome;
    CHECK(!failure && std::get_if<methods::Error>(&failure.error()) &&
          std::get<methods::Error>(failure.error()) == methods::Error::trial_budget);
    auto invalid = first;
    invalid.confidence = 1.;
    spec.methods[3].request.options = invalid;
    const auto refused = study::prepare(spec);
    CHECK(!refused && refused.error() == study::Error::invalid_options);
    const std::array requests{methods::Request{M::sample_disk, invalid},
                              methods::Request{M::sample_disk, second}};
    std::array<methods::Record, 2> records;
    const auto status = methods::evaluate(input, {1.5}, requests, {2, 16}, records);
    const auto* failed = records[0].outcome
                             ? nullptr
                             : std::get_if<methods::LimitFailure>(&records[0].outcome.error());
    const auto* denied =
        records[1].outcome ? nullptr : std::get_if<methods::Error>(&records[1].outcome.error());
    const auto sampled = sampling::disk({input, 1.5, first.seed, first.trials}, 0, first.trials);
    CHECK(status && status->trials == 16 && status->attempted == 1 && sampled && failed &&
          failed->counts.hits == sampled->hits && failed->counts.trials == 16 &&
          failed->cause == sampling::Error::invalid_input && denied &&
          *denied == methods::Error::trial_budget);
}

/// @brief Compare full-window supplied tracks through the native entry-count adapter and direct
/// kernel.
void ephemerides() {
    using namespace std::chrono;
    constexpr auto day0 = 2025y / January / 1;
    const auto tai = [&](int ms) { return io::Utc{day0, milliseconds(ms)}.to_tai(37s).value(); };
    study::Campaign c;
    c.window = {tai(0), tai(1), io::Frame::gcrf, 1ms, 64};
    c.protected_id = 1;
    c.cutoff = tai(0);
    c.offsets = {{day0, 37s}};
    c.offsets_end = 2025y / January / 2;
    c.radius_m = 1.;
    c.screen_m = 2.;
    c.refinement = {1.e-7, 40, 8191};
    c.scenarios = {{"nominal"}};
    c.dependence = study::Dependence::independent;
    std::array<std::array<ephemeris_pc::Sample, 2>, 2> tracks{};
    for (unsigned i = 0; i < 2; ++i) {
        study::ProductMetadata product;
        io::Oem oem{};
        product.id = i + 1;
        product.revision = 1;
        oem.object_id = i ? "B" : "A";
        product.created = product.received = tai(0);
        product.expires = tai(3);
        product.trusted = true;
        product.conditioning = "fixed";
        product.source = digest::sha256(oem.object_id);
        product.error = schedule::ErrorBounds{0., 0.};
        auto& segment = oem.segments.emplace_back();
        segment.start = {day0, 0ms};
        segment.stop = {day0, 1ms};
        segment.frame = io::Frame::gcrf;
        segment.interpolation = "HERMITE";
        segment.degree = 3;
        for (int j = 0; j < 2; ++j) {
            const io::Utc epoch{day0, milliseconds(j)};
            const CartesianState state{{7.e6 + (i ? 8. * j - 4. : 0.), 7.5 * j, 0.},
                                       {i ? 8000. : 0., 7500., 0.}};
            segment.samples.push_back({epoch, {state.position_m, state.velocity_mps}});
            Covariance6 cov{};
            for (unsigned k = 0; k < 3; ++k)
                cov[k][k] = 1.;
            segment.covariances.push_back({epoch, segment.frame, cov});
            tracks[i][j] = {tai(j), state, unit, false, ephemeris_pc::Velocity{}};
        }
        c.catalog.push_back(study::Product::from_oem(std::move(product), std::move(oem)).value());
    }
    const auto method = methods::find(native[10], revision);
    CHECK(method);
    if (!method) return;
    const rates::Options options{.max_step_s = 1.e-5};
    const study::Method request{{*method}, true, options};
    const auto denied = study::prepare({study::Plane{disk_plane, 1.}, {request}});
    CHECK(!denied && denied.error() == study::Error::wrong_input);
    const auto prepared = study::prepare({c, {request}});
    CHECK(prepared);
    if (!prepared) return;
    constexpr auto frame = encounter::Frame::gcrf;
    const auto direct = ephemeris_pc::evaluate(
        {1, frame, tracks[0]}, {2, frame, tracks[1]}, {1.}, encounter::Independent{},
        {.max_spacing = 1ms, .max_intervals = 64, .integration = options});
    study::Workspace w;
    const auto via = study::execute(*prepared, w);
    CHECK(direct && direct->total && !direct->total->pc && via && via->complete() &&
          via->rows.size() == 1);
    if (!direct || !direct->total || !via || via->rows.size() != 1) return;
    const auto& row = via->rows[0];
    CHECK(row.measurement() &&
          std::get<study::ExpectedEntryCount>(*row.measurement()).value == direct->total->nc &&
          row.quantity() == study::Quantity::expected_inward_entries && row.history &&
          row.history->total && !row.history->total->pc && row.intervals == 1 && !row.missing);

    // Change only the secondary's time representation, preserving its physical samples.
    trajectory::NativeProduct second;
    second.object_id = c.catalog[1].object_id();
    auto& arc = second.segments.emplace_back();
    arc.frame = io::Frame::gcrf;
    arc.profile = trajectory::Profile::cubic;
    for (const auto& sample : tracks[1]) {
        arc.samples.push_back({sample.epoch, sample.state});
        Covariance6 cov{};
        for (unsigned k = 0; k < 3; ++k)
            cov[k][k] = 1.;
        arc.covariances.push_back({sample.epoch, arc.frame, cov});
    }
    c.catalog[1] = study::Product::from_native(c.catalog[1].metadata(), std::move(second)).value();
    const auto mixed = study::prepare({c, {request}});
    CHECK(mixed);
    if (!mixed) return;
    const auto repeated = study::execute(*mixed, w);
    CHECK(repeated && repeated->complete() && repeated->rows.size() == 1 &&
          repeated->rows.front().measurement() == row.measurement());
    c.offsets.clear();
    const auto rejected = study::prepare({c, {request}});
    CHECK(rejected == std::unexpected(study::Error::invalid_input));
    CHECK(!rejected && rejected.error().reason == study::Error::invalid_input &&
          rejected.error().input == "offsets" && rejected.error().object == c.catalog.front()->id &&
          !rejected.error().epoch);
}

/// @brief Opposing circular orbits, five-meter combined sphere and independent Cartesian errors.
/// @return Fixed two-body encounter with valid joint covariance.
hall::Encounter head_on() {
    hall::Encounter e{};
    const double v = std::sqrt(e.mu_m3_s2 / 7.e6);
    e.primary = {{7.e6, 0., 0.}, {0., v, 0.}};
    e.secondary = {{7.e6, 0., 0.}, {0., -v, 0.}};
    e.radius_m = 5.;
    for (unsigned i = 0; i < 6; ++i)
        e.primary_covariance[i][i] = e.secondary_covariance[i][i] = i < 3 ? 50. : 1.e-5;
    return e;
}

/// @brief Anisotropic RTN marginals must give the same Hall results as their inertial rotation.
void hall_axes() {
    using M = methods::Method;
    auto rtn = head_on();
    const double speed = rtn.primary.velocity_mps[1];
    rtn.primary = {{0., 7.e6, 0.}, {-speed, 0., 0.}};
    rtn.secondary = {{0., 7.e6, 0.}, {speed, 0., 0.}};
    for (auto* block : {&rtn.primary_covariance, &rtn.secondary_covariance}) {
        (*block)[0][0] = 4.;
        (*block)[1][1] = 100.;
        (*block)[2][2] = 25.;
    }
    // R is +Y, T is ±X and N is ±Z. The signs cancel on a diagonal covariance.
    auto inertial = rtn;
    for (auto* block : {&inertial.primary_covariance, &inertial.secondary_covariance}) {
        (*block)[0][0] = 100.;
        (*block)[1][1] = 4.;
    }
    study::LocalEncounter local{{rtn}};
    local.study.covariance_basis = encounter::Basis::rtn;
    study::StudySpec spec{local, {{{M::hall_assess}}, {{M::hall_two}}, {{M::hall_three}}}};
    const auto prepared = study::prepare(spec);
    CHECK(prepared);
    if (!prepared) return;
    const auto& saved = std::get<study::LocalEncounter>(prepared->spec().source).study;
    CHECK(saved.covariance_basis == encounter::Basis::rtn &&
          saved.encounter.primary_covariance == rtn.primary_covariance &&
          saved.encounter.secondary_covariance == rtn.secondary_covariance);
    study::Workspace work;
    const auto batch = study::execute(*prepared, work);
    CHECK(batch && batch->complete() && batch->rows.size() == 3);
    if (!batch || !batch->complete() || batch->rows.size() != 3) return;
    for (const auto& row : batch->rows) {
        CHECK(row.specialized);
        if (!row.specialized) return;
    }
    const auto assessment = hall::assess(inertial);
    const auto& actual =
        std::get<std::expected<hall::Assessment, hall::Error>>(*batch->rows[0].specialized);
    CHECK(actual && assessment && actual->sigma_time_s == assessment->sigma_time_s);
    for (unsigned i : {1u, 2u}) {
        const auto expected =
            i == 1 ? hall::two_dimensional(inertial) : hall::three_dimensional(inertial);
        const auto& result =
            std::get<std::expected<hall::Result, hall::Error>>(*batch->rows[i].specialized);
        CHECK(result && expected && result->evidence.nc == expected->evidence.nc);
    }

    auto& source = std::get<study::LocalEncounter>(spec.source).study;
    source.covariance_basis = encounter::Basis::unspecified;
    CHECK(study::prepare(spec) == std::unexpected(study::Error::invalid_input));
    source.covariance_basis = encounter::Basis::inertial;
    source.frame = encounter::Frame::unspecified;
    CHECK(study::prepare(spec) == std::unexpected(study::Error::invalid_input));
}

/// @brief Strict Hall assessment must reject a singular position block without clipping it.
void hall_conditioning() {
    auto encounter = head_on();
    encounter.primary_covariance[2][2] = encounter.secondary_covariance[2][2] = 0.;
    study::LocalEncounter local{{encounter}};
    local.options.orbit.conditioning = rates::Conditioning::strict;
    const auto prepared = study::prepare({local, {{{methods::Method::hall_assess}}}});
    CHECK(prepared);
    if (!prepared) return;
    study::Workspace work;
    const auto batch = study::execute(*prepared, work);
    CHECK(batch && !batch->complete() && batch->rows.size() == 1 &&
          batch->rows.front().specialized);
    if (!batch || batch->rows.size() != 1 || !batch->rows.front().specialized) return;
    const auto& result =
        std::get<std::expected<hall::Assessment, hall::Error>>(*batch->rows.front().specialized);
    CHECK(result == std::unexpected(hall::Error::covariance));
}

/// @brief Keep multiple forced reductions distinct from automatic stage adoption.
void tagged_encounters() {
    using M = methods::Method;
    const auto encounter = head_on();
    study::StudySpec spec{study::LocalEncounter{{encounter}},
                          {{{M::hall_assess}}, {{M::hall_two}}, {{M::hall_three}}}};
    auto prepared = study::prepare(spec);
    CHECK(prepared);
    study::Workspace work;
    if (prepared) {
        auto batch = study::execute(*prepared, work);
        CHECK(batch && batch->complete() && batch->rows.size() == 3 && work.specialized_calls == 3);
        if (batch && batch->rows.size() == 3) {
            CHECK(batch->reconciles(*prepared));
            for (unsigned i : {0u, 2u}) {
                auto edited = *batch;
                std::swap(edited.rows[1].specialized, edited.rows[i].specialized);
                CHECK(!edited.reconciles(*prepared));
            }
            CHECK(batch->rows[1].specialized && batch->rows[2].specialized &&
                  !batch->rows[1].measurement() && !batch->rows[2].measurement());
            for (unsigned i : {1u, 2u}) {
                CHECK(batch->rows[i].status() == study::Status::computed &&
                      batch->rows[i].quantity() == study::Quantity::native_result);
                auto direct =
                    i == 1 ? hall::two_dimensional(encounter) : hall::three_dimensional(encounter);
                if (!batch->rows[i].specialized) continue;
                const auto& call =
                    std::get<std::expected<hall::Result, hall::Error>>(*batch->rows[i].specialized);
                CHECK(call && direct && call->evidence.nc == direct->evidence.nc &&
                      call->method == direct->method);
            }
        }
    }
    spec.operation = study::Operation::automatic;
    CHECK(study::prepare(spec) == std::unexpected(study::Error::wrong_input));
    spec.methods = {{{M::multistep_run}}};
    prepared = study::prepare(spec);
    CHECK(prepared);
    if (prepared) {
        auto result = study::execute(*prepared, work);
        CHECK(result && result->complete() && result->rows[0].specialized &&
              work.specialized_calls == 1);
        if (result && result->rows[0].specialized) {
            const auto& call = std::get<std::expected<multistep::Result, multistep::Error>>(
                *result->rows[0].specialized);
            const auto direct = multistep::run({encounter});
            CHECK(call && direct && call->trace.adopted == direct->trace.adopted &&
                  call->trace.pc == direct->trace.pc && call->trace.review == direct->trace.review);
        }
    }
    spec.operation = study::Operation::compare;
    CHECK(study::prepare(spec) == std::unexpected(study::Error::wrong_input));
    spec.methods = {{{M::hall_assess}}};
    std::get<study::LocalEncounter>(spec.source).options.sampling = multistep::External{};
    CHECK(study::prepare(spec) == std::unexpected(study::Error::invalid_options));
}

/// @brief Check diagnostic outputs, count interpretation, model and staged selection.
void encounters() {
    const auto e = head_on();
    route(native[11], e, hall::assess(e), [](const auto& x, const auto& y) {
        return x.log_correction == y.log_correction && x.upper == y.upper &&
               x.sigma_time_s == y.sigma_time_s;
    });
    const auto equal = [](const auto& x, const auto& y) {
        return x.method == y.method && x.evidence.nc == y.evidence.nc && !x.evidence.pc &&
               x.window.begin_s == y.window.begin_s && x.window.end_s == y.window.end_s &&
               x.nodes == y.nodes && x.samples.size() == y.samples.size();
    };
    route(native[12], a::Hall{e}, hall::two_dimensional(e), equal);
    route(native[13], a::Hall{e}, hall::three_dimensional(e), equal);
    const multistep::Study study{e};
    a::Selection selected{study};
    selected.options.sampling = multistep::Trials{.seed = 31, .trials = 17};
    reject({native[14], revision, selected, 16}, a::Error::trial_budget);
    route(native[14], a::Selection{study}, multistep::run(study), [](const auto& x, const auto& y) {
        return x.trace.adopted == y.trace.adopted && x.trace.pc == y.trace.pc &&
               x.trace.review == y.trace.review;
    });
    const encounter::Object first{
        e.primary, {0}, encounter::Frame::gcrf, encounter::Basis::inertial, unit};
    encounter::Object second{e.secondary, {0}, first.frame, first.basis, unit};
    second.state.position_m[0] += 2.;
    const encounter::Limits limits{.1, 1.};
    route(native[15], a::Circle{first, second, encounter::Independent{}, limits, 1.},
          diagnostics::circle(first, second, encounter::Independent{}, limits, {1.}),
          [](const auto& x, const auto& y) {
              return x.principal.estimate.probability == y.principal.estimate.probability &&
                     x.geometry.miss_m == y.geometry.miss_m &&
                     x.geometry.offset_s == y.geometry.offset_s;
          });
    const uncertainty::Driver d{.1, {1., 0., 0.}};
    route(native[25], a::Correlation{first, second, limits, 1., d, d, 1.},
          uncertainty::correlate(first, second, limits, {1.}, d, d, 1.),
          [](const auto& x, const auto& y) {
              return x.corrected.disk && y.corrected.disk &&
                     x.corrected.disk->probability == y.corrected.disk->probability &&
                     x.correlation == y.correlation;
          });
    const uncertainty::State p{{first.state, unit, {}, unit}, first.epoch, first.frame},
        q{{second.state, unit, {}, unit}, second.epoch, second.frame};
    const uncertainty::StateDriver response{.1, {1., 0., 0., 0., 0., 0.}};
    route(native[28], a::Density{p, q, limits, 1., response, response, 1.},
          uncertainty::dcp(p, q, limits, {1.}, response, response, 1.),
          [](const auto& x, const auto& y) {
              return x.cross == y.cross && x.adjusted.position_m2 == y.adjusted.position_m2 &&
                     x.corrected.disk && y.corrected.disk &&
                     x.corrected.disk->probability == y.corrected.disk->probability;
          });
}

/// @brief Compare flow, arc and selector diagnostics and reject unknown providers before dispatch.
void rates_and_sequence() {
    const rates::Arc arc{{{{0., 0., 0.}, {1., 0., 0.}}, unit}};
    route(native[16], a::Instantaneous{arc.epoch, 1.}, rates::instantaneous(arc.epoch, {1.}),
          [](const auto& x, const auto& y) { return x.per_s == y.per_s && x.nodes == y.nodes; });
    route(native[17], a::Reduction{arc, 1.}, rates::hall_2d(arc, {1.}),
          [](const auto& x, const auto& y) {
              return x.evidence.nc == y.evidence.nc && !x.evidence.pc && x.order == y.order;
          });
    a::Integration integral{"ballistic", arc, {-5., 5.}, 1., {.max_step_s = .25}};
    route(native[18], integral, rates::integrate(arc, integral.window, {1.}, integral.options),
          [](const auto& x, const auto& y) {
              return x.evidence.nc == y.evidence.nc && !x.evidence.pc && x.nodes == y.nodes &&
                     x.samples.front().time_s == -5. && x.samples.back().time_s == 5.;
          });
    integral.provider = "unknown";
    reject({native[18], revision, integral}, a::Error::unknown_provider);
    sequence::Plan plan;
    plan.usage = sequence::Indicators{};
    sequence::Engines engines;
    engines.plane = []() { return pc::disk(disk_plane, {1.}).value().probability; };
    a::Sequence selector{"disk", disk_plane, 1., plan};
    route(native[19], selector, sequence::run(plan, engines), [](const auto& x, const auto& y) {
        return x.pc && x.pc == y.pc && x.adopted == y.adopted && x.review == y.review;
    });
    selector.provider = "disk(1)";
    reject({native[19], revision, selector}, a::Error::unknown_provider);
    route(native[20], a::Applicability{{-1., 1.}, 100., 0., false},
          sequence::applicability({-1., 1.}, 100., 0., false), [](const auto& x, const auto& y) {
              return x.extended == y.extended && x.offset == y.offset &&
                     x.inaccurate == y.inaccurate && x.covariance == y.covariance;
          });
}

/// @brief Compare integer counts and require identical results over two disjoint worker ranges.
/// @tparam Study Specific dynamics and reporting controls.
/// @param name Name to dispatch.
/// @param study Complete sixteen-trial plan.
template <class Study> void trial_plan(std::string_view name, const Study& study) {
    const auto direct = run(study);
    route(name, study, direct, [](const auto& x, const auto& y) {
        return x.counts.hits == y.counts.hits && x.counts.trials == 16 &&
               x.probability == y.probability && x.statistics.accepted == y.statistics.accepted;
    });
    reject({name, revision, study, 15}, a::Error::trial_budget);
    const auto first = sample(study, 0, 7), second = sample(study, 7, 9);
    CHECK(first && second);
    if (first && second) {
        const auto pieces = std::array{*first, *second};
        const auto merged = aggregate(study, pieces);
        CHECK(merged && direct && merged->counts.hits == direct->counts.hits &&
              merged->counts.trials == direct->counts.trials);
    }
}

/// @brief Keep generated ensembles, orbital trial shards and authenticated imports separate.
void trials() {
    const auto e = head_on();
    orbital_sampling::Study study{
        {e.primary, e.primary}, {}, {e.mu_m3_s2, .01, .02, 1., 0., 200}, 13, 16, .95};
    study.factor[6][0] = 1.;
    const a::Trials all{study, 0, 16};
    const auto direct = orbital_sampling::sample(study, 0, 16);
    route(native[21], all, direct, [](const auto& x, const auto& y) {
        return x.first == y.first && x.count == y.count && x.hits == y.hits &&
               orbital_sampling::same(x.study, y.study);
    });
    reject({native[21], revision, all, 15}, a::Error::trial_budget);
    std::array<orbital_sampling::Shard, 2> parts{};
    for (unsigned i = 0; i < parts.size(); ++i) {
        auto result = a::evaluate(
            {native[21], revision, a::Trials{study, i == 0 ? 0U : 7U, i == 0 ? 7U : 9U}, 16});
        const auto* value =
            result ? std::get_if<std::expected<orbital_sampling::Shard, orbital_sampling::Failure>>(
                         &*result)
                   : nullptr;
        CHECK(value && *value);
        if (value && *value) parts[i] = **value;
    }
    const auto merged = orbital_sampling::aggregate(study, parts);
    CHECK(merged && direct && merged->counts.hits == direct->hits && merged->counts.trials == 16);
    trial_plan(native[22], sdmc::Study{study});
    trial_plan(native[23], simulation::Study{study});
    const auto manifest = digest::sha256("manifest42");
    const std::string bytes =
        "CONJKIT-BFMC/1\nprimary=1\nsecondary=2\nevent=42\nmanifest_sha256=" +
        digest::hex(manifest) +
        "\ncreated_tai_ns=80\nstart_tai_ns=-10\ntca_tai_ns=0\nstop_tai_ns=10\n"
        "radius_um=5000000\ntrials=1\nmodel=iid-fixed-sphere\nindex,duration_ns,"
        "closest_tai_ns,minimum_um,hit\n0,20,0,1000000,1\n";
    const bfmc::Request request{{1, 2, 42, manifest, {-10}, {0}, {10}, 5000000, 1},
                                digest::sha256(bytes),
                                {90},
                                {100},
                                .95,
                                4096,
                                1,
                                1,
                                23,
                                24};
    const a::External external{bytes, request};
    route(native[24], external, bfmc::read(bytes, request), [](const auto& x, const auto& y) {
        return x.sample.external == y.sample.external && x.sample.counts.hits == 1 &&
               x.sample.domain && y.sample.domain &&
               x.sample.domain->scope == y.sample.domain->scope;
    });
    reject({native[24], revision, external, 0}, a::Error::trial_budget);
    using M = methods::Method;
    study::StudySpec generated{
        study::GeneratedEnsemble{all}, {{{M::orbital_sampling_sample}}}, {2, 16}};
    auto ready = study::prepare(generated);
    CHECK(ready);
    study::Workspace work;
    if (ready) {
        auto batch = study::execute(*ready, work);
        CHECK(batch && batch->complete() && work.generated_calls == 1 && work.imported_calls == 0 &&
              work.trials == 16 && batch->rows[0].specialized);
        if (batch && batch->rows[0].specialized) {
            auto& got = std::get<std::expected<orbital_sampling::Shard, orbital_sampling::Failure>>(
                *batch->rows[0].specialized);
            CHECK(got && direct && got->hits == direct->hits && got->count == direct->count);
        }
    }
    generated.methods.push_back(generated.methods.front());
    CHECK(study::prepare(generated) == std::unexpected(study::Error::invalid_options));
    generated.methods = {{{M::simulation_run}}};
    CHECK(study::prepare(generated) == std::unexpected(study::Error::wrong_input));
    generated.source = study::GeneratedEnsemble{simulation::Study{study}};
    ready = study::prepare(generated);
    CHECK(ready && study::execute(*ready, work)->complete() && work.trials == 16);
    generated.source = study::GeneratedEnsemble{sdmc::Study{study}};
    generated.methods = {{{M::sdmc_run}}};
    ready = study::prepare(generated);
    CHECK(ready && study::execute(*ready, work)->complete() && work.trials == 16);
    study::StudySpec imported{study::ImportedEvidence{bytes, request}, {{{M::bfmc_read}}}, {1, 1}};
    ready = study::prepare(imported);
    CHECK(ready);
    std::get<study::ImportedEvidence>(imported.source).bytes.clear();
    CHECK(study::prepare(imported) == std::unexpected(study::Error::invalid_input));
    if (ready) {
        for (int i = 0; i < 2; ++i) {
            auto batch = study::execute(*ready, work);
            CHECK(batch && batch->complete() && work.generated_calls == 0 &&
                  work.imported_calls == 1 && work.trials == 0 && batch->rows[0].specialized);
            if (batch && batch->rows[0].specialized) {
                auto& got = std::get<std::expected<bfmc::Product, bfmc::Failure>>(
                    *batch->rows[0].specialized);
                CHECK(got && got->sample.counts.hits == 1 && got->sample.counts.trials == 1);
            }
        }
    }
}

/// @brief Check projected replacements, bounded searches and unresolved dilution reporting.
void uncertainty_cases() {
    const uncertainty::Pair pair{{2., 0.}, {4., 0., 4.}, {1., 0., 1.}};
    const a::Marginals input{pair, 1.};
    route(native[26], input, uncertainty::frisbee(pair, {1.}), [](const auto& x, const auto& y) {
        return x.estimate.probability == y.estimate.probability;
    });
    const uncertainty::Search options{uncertainty::Object::both, .1, 10., 1.e-8, 128};
    route(native[27], a::Maximum{input, options}, uncertainty::maximum(pair, {1.}, options),
          [](const auto& x, const auto& y) {
              return x.nominal.probability == y.nominal.probability && x.peak == y.peak &&
                     x.trials.size() == y.trials.size() && x.converged == y.converged;
          });
    route(native[29], a::Dilution{input}, uncertainty::dilution(pair, {1.}),
          [](const auto& x, const auto& y) {
              return x.maximum_pc && x.maximum_pc == y.maximum_pc && x.flags == y.flags;
          });
    const auto limited = a::evaluate({native[29], revision, a::Dilution{input, {.budget = 5}}});
    const auto* partial =
        limited ? std::get_if<std::expected<uncertainty::Dilution, uncertainty::Failure>>(&*limited)
                : nullptr;
    CHECK(partial && *partial && !(**partial).maximum_pc && !(**partial).flags);
}

/// @brief Verify the ballistic provider before conditioning, including asymmetric velocity rows.
void ballistic() {
    rates::Arc arc{{{{1., 2., 3.}, {-4., 0., 7.}}, unit, {}, unit}, {0., 0., -1.}};
    arc.epoch.velocity_position_m2ps[0][1] = .25;
    const auto state = rates::gaussian_at(arc, 2.);
    CHECK(state && state->mean.position_m == Vec3{-7., 2., 15.} &&
          state->mean.velocity_mps == Vec3{-4., 0., 5.} && state->velocity_m2ps2 == unit);
    CHECK(state && state->position_m2[0][0] == 5. && state->position_m2[0][1] == .5 &&
          state->position_m2[1][0] == .5 && state->velocity_position_m2ps[0][1] == .25 &&
          state->velocity_position_m2ps[1][0] == 0. && state->velocity_position_m2ps[1][1] == 2.);
    arc.epoch.velocity_position_m2ps[0][1] = 2.;
    CHECK(!rates::gaussian_at(arc, 2.));
}

/// @brief Compare credibility on the disk, sphere, initial grid and a time-refined peak.
void credibility_cases() {
    const rates::Gaussian approach{{{3., 0., 0.}, {-2., 0., 0.}}, unit, {}, unit};
    route(native[30], a::DiskScore{disk_plane, 1.}, credibility::disk(disk_plane, {1.}),
          [](const auto& x, const auto& y) {
              return x.minimum_squared == y.minimum_squared && x.uc == y.uc;
          });
    route(native[31], a::SphereScore{approach, 1.}, credibility::sphere(approach, {1.}),
          [](const auto& x, const auto& y) {
              return x.uc == y.uc && x.velocity_penalty == y.velocity_penalty && x.cells == y.cells;
          });
    auto second = approach;
    second.mean.position_m[0] = 2.;
    const std::array grid{credibility::Sample{0., approach}, credibility::Sample{.5, second}};
    route(native[32], a::Scores{grid, 1.}, credibility::maximum(grid, {1.}),
          [](const auto& x, const auto& y) {
              return x.peak_index == y.peak_index && x.max_uc == y.max_uc && x.times_s == y.times_s;
          });
    const std::array offsets{0., 1., 2.};
    const rates::Arc arc{{approach.mean, unit}};
    a::Peak peak{"ballistic", arc, offsets, 1.};
    const auto path = [&](double t) -> std::expected<rates::Gaussian, credibility::Error> {
        auto state = arc.epoch;
        state.mean.position_m[0] = 3. - 2. * t;
        return state;
    };
    route(native[33], peak, credibility::peak(path, offsets, {1.}),
          [](const auto& x, const auto& y) {
              return x.time_s == y.time_s && x.sample.uc == y.sample.uc &&
                     x.evaluations == y.evaluations && x.boundary == y.boundary;
          });
    peak.options.spatial.max_samples = offsets.size();
    const auto result = a::evaluate({native[33], revision, peak});
    const auto* limited =
        result ? std::get_if<std::expected<credibility::Peak, credibility::Error>>(&*result)
               : nullptr;
    const auto expected = credibility::peak(path, offsets, {1.}, peak.options);
    CHECK(limited && !*limited && !expected && limited->error() == expected.error());
    peak.provider = "executable";
    reject({native[33], revision, peak}, a::Error::unknown_provider);
}
} // namespace

/// @brief Verify the complete inventory and compare all specialized native requests.
/// @return Nonzero if a dispatch, calculation or contract changed.
int main() {
    inventory();
    planes();
    subcase("registry.order", order);
    ephemerides();
    encounters();
    hall_axes();
    hall_conditioning();
    subcase("registry.sources", tagged_encounters);
    rates_and_sequence();
    trials();
    uncertainty_cases();
    ballistic();
    credibility_cases();
    CHECK(passed == std::set<std::string_view>(native.begin() + 11, native.end()));
    if (!failures)
        std::printf("Direct comparisons 10 plane, 1 supplied ephemeris, %zu specialized. Reference "
                    "refusals 21.\n",
                    passed.size());
    return finish();
}
