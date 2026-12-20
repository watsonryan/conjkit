/**
 * @file multistep.cpp
 * @brief Trace the automatic and forced native orbital selection paths.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/multistep.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numbers>
#include <string>

namespace {
using namespace conjkit;
using namespace multistep;

/// @brief Construct a fast encounter with a known Gaussian cross section.
/// @return Matched time, frame, covariances and nominal states.
Study fast() {
    Study s{};
    auto& e = s.encounter;
    const double v = std::sqrt(e.mu_m3_s2 / 7e6);
    e.primary = {{7e6, 0, 0}, {0, v, 0}};
    e.secondary = {{7e6, 0, 0}, {0, -v, 0}};
    e.radius_m = 5;
    for (unsigned i = 0; i < 6; ++i)
        e.primary_covariance[i][i] = e.secondary_covariance[i][i] = i < 3 ? 50. : 1e-5;
    return s;
}

/// @brief Keep a usable 2D estimate when either required velocity block is absent.
void velocity_quality() {
    auto s = fast();
    auto& p = s.encounter.primary_covariance;
    auto& q = s.encounter.secondary_covariance;
    q[0][3] = q[3][0] = .0001;
    Options options;
    options.plan.integral = options.plan.sample = sequence::Mode::force;
    options.diagnostic_samples = 8193;
    options.sampling = Trials{.trials = 8};
    const auto result = run(s, options);
    CHECK(result && result->quality_stop && result->trace.review && !result->assessment);
    if (!result) return;
    CHECK(result && result->velocity_quality[0].zero_cross &&
          !result->velocity_quality[1].zero_cross && !result->velocity_quality[0].zero_diagonal);
    CHECK(result && result->trace.adopted == sequence::Code::plane && result->trace.pc &&
          std::abs(*result->trace.pc + std::expm1(-.125)) < 1.e-14);
    CHECK(result && result->covariance && result->covariance->floor_m2 == 2.5e-7 &&
          !result->covariance->remediated && !result->reduction && !result->integral &&
          !result->sample && !result->diagnostic && !result->trace.sample_attempted &&
          result->trace.integral_state == sequence::State::invalid_covariance);
    const auto unchecked = run(s, {.velocity_check = VelocityCheck::none});
    CHECK(unchecked && !unchecked->quality_stop && unchecked->velocity_quality[0].zero_cross &&
          unchecked->trace.pc == result->trace.pc);
    auto thin = s;
    thin.encounter.primary_covariance[2][2] = thin.encounter.secondary_covariance[2][2] = 1.e-10;
    const auto clipped = run(thin);
    CHECK(clipped && clipped->trace.pc && clipped->covariance && clipped->covariance->remediated &&
          clipped->covariance->original_variances_m2[1] == 2.e-10 &&
          clipped->covariance->adjusted_variances_m2[1] == 2.5e-7);
    const auto strict = run(thin, {.covariance_policy = pc::CovariancePolicy::strict});
    CHECK(strict && !strict->trace.pc && strict->plane &&
          *strict->plane == std::unexpected(pc::Error::ill_conditioned));
    p[0][4] = p[4][0] = -.0001;
    const auto usable = run(s);
    CHECK(usable && !usable->quality_stop && usable->assessment);
    p[0][4] = p[4][0] = 0.;
    p[3][3] = 0.;
    const auto partial = run(s);
    CHECK(partial && partial->quality_stop && !partial->velocity_quality[0].zero_diagonal &&
          partial->trace.pc == result->trace.pc);
    p[4][4] = p[5][5] = 0.;
    options.velocity_check = VelocityCheck::diagonal;
    const auto absent = run(s, options);
    CHECK(absent && absent->quality_stop && absent->velocity_quality[0].zero_diagonal &&
          absent->trace.pc == result->trace.pc);
    options.plan.first = .25;
    const auto prior = run(s, options);
    CHECK(prior && prior->trace.supplied && prior->trace.pc == .25 && !prior->plane &&
          !prior->covariance && prior->quality_stop);
    p[3][0] = p[0][3] = .01;
    CHECK(run(s) == std::unexpected(Error::covariance));
    p[3][0] = p[0][3] = 0.;
    q[5][5] = -1.;
    CHECK(run(s) == std::unexpected(Error::covariance));

    // An independent CDM source with only one zero RTN velocity row is still a
    // valid position distribution. A nonzero covariance with that row is invalid.
    using namespace std::chrono;
    q[5][5] = p[4][4] = p[5][5] = 1.e-5;
    io::Cdm message{{}, {}, {}, *MissMeters::decimal(0, 0), {}, {}, {}, {}, {}, {}, {}, {}, {}};
    message.tca = {2017y / January / 2, 0ns};
    message.hbr_m = s.encounter.radius_m;
    const std::array offsets{io::Offset{2017y / January / 1, 37s}};
    const io::OffsetTable table{offsets, 2018y / January / 1};
    auto& a = message.objects[0];
    auto& b = message.objects[1];
    a.frame = b.frame = io::Frame::eme2000;
    a.state = {s.encounter.primary.position_m, s.encounter.primary.velocity_mps};
    b.state = {s.encounter.secondary.position_m, s.encounter.secondary.velocity_mps};
    a.covariance_si = p;
    b.covariance_si = q;
    CHECK(!io::inertial_cartesian(a, {}));
    const auto cdm = run(message, table, encounter::Independent{});
    CHECK(cdm && cdm->quality_stop && cdm->trace.pc == result->trace.pc &&
          !cdm->velocity_quality[0].zero_diagonal);
    (*a.covariance_si)[3][0] = (*a.covariance_si)[0][3] = .01;
    CHECK(!run(message, table, encounter::Independent{}));
}

/// @brief Check strict covariance validation, priors and derived applicability.
void planes() {
    const auto s = fast();
    // The synthetic independent Cartesian components have zero mixed covariance.
    auto a = run(s, {.velocity_check = VelocityCheck::diagonal});
    CHECK(a && a->trace.pc && !a->trace.review && a->trace.adopted == sequence::Code::plane);
    CHECK(a && a->trace.pc && std::abs(*a->trace.pc + std::expm1(-.125)) < 1e-14);
    CHECK(a && a->assessment && a->geometry && !a->reduction && !a->integral && !a->sample);
    CHECK(a && !a->diagnostic && !a->diagnostic_work && !a->integral_work);
    Options extra{};
    extra.velocity_check = VelocityCheck::diagonal;
    extra.diagnostic_samples = 1;
    const auto failed = run(s, extra);
    CHECK(failed && failed->diagnostic && !*failed->diagnostic &&
          failed->diagnostic->error() == hall::Error::work_limit && failed->diagnostic_work &&
          failed->diagnostic_work->work.samples == 1);
    extra.diagnostic_samples = 8193;
    const auto shown = run(s, extra);
    CHECK(shown && shown->diagnostic && *shown->diagnostic && shown->diagnostic_work &&
          shown->diagnostic_work->work.samples == (**shown->diagnostic).samples.size());
    for (const auto* result : {&failed, &shown}) {
        CHECK(*result && a && (*result)->trace.pc == a->trace.pc &&
              (*result)->trace.review == a->trace.review &&
              (*result)->trace.adopted == a->trace.adopted &&
              !(*result)->trace.reduction_attempted && !(*result)->trace.integral_attempted &&
              !(*result)->integral && !(*result)->integral_work);
    }
    extra.plan.integral = sequence::Mode::force;
    const auto selected = run(s, extra);
    CHECK(selected && selected->trace.integral_attempted && selected->integral_work &&
          !selected->diagnostic && !selected->diagnostic_work);
    extra.plan.integral = sequence::Mode::prevent;
    CHECK(run(s, extra) == std::unexpected(Error::invalid_options));
    Options opt;
    opt.plan.first = .5;
    auto p = run(s, opt);
    CHECK(p && p->trace.supplied && !p->plane && p->trace.first == .5);
    opt.plan.recompute = true;
    auto r = run(s, opt);
    CHECK(r && r->plane && !r->trace.supplied && r->trace.first != .5);
    opt.plan.usage = sequence::Indicators{};
    CHECK(!run(s, opt));
    auto bad = s;
    bad.encounter.cross_covariance[3][3] = 1.;
    CHECK(!run(bad));
    bad = s;
    bad.encounter.mu_m3_s2 = -1.;
    CHECK(!run(bad));
    auto correlated = s;
    for (unsigned i = 0; i < 3; ++i)
        correlated.encounter.cross_covariance[i][i] = 25.;
    auto c = run(correlated);
    const uncertainty::StateDriver response{.5, {8., 0., 0., 0., 0., 0.}};
    Options d{};
    d.density = Density{response, response};
    const auto adjusted = run(s, d);
    CHECK(adjusted && adjusted->density_cross && (*adjusted->density_cross)[0][0] == 16.);
    CHECK(adjusted && adjusted->trace.first && *adjusted->trace.first > *a->trace.first);
    CHECK(!run(correlated, d));
    d.density->plane = false;
    auto separate = run(s, d);
    CHECK(separate && separate->trace.first == a->trace.first);
    d.density->primary.sigma = 10.;
    CHECK(!run(s, d));
    CHECK(c && c->trace.first && std::abs(*c->trace.first + std::expm1(-.25)) < 1e-14);
}

/// @brief A shared radial displacement just below the marginal sigma leaves a small variance.
void shared_mode() {
    auto s = fast();
    auto& e = s.encounter;
    e.primary_covariance[0][0] = e.secondary_covariance[0][0] = 0x1p30;
    e.primary_covariance[2][2] = e.secondary_covariance[2][2] = 4.;
    const uncertainty::StateDriver driver{1., {32768. - 0x1p-14, 0., 0., 0., 0., 0.}};
    Options options{};
    options.density = Density{driver, driver};
    options.plan.reduction = options.plan.integral = sequence::Mode::prevent;
    const auto result = run(s, options);
    // 2 (2^30 - (2^15 - 2^-14)^2) = 8 - 2^-27 exactly.
    CHECK(result && result->geometry && result->trace.first);
    if (!result || !result->geometry || !result->trace.first) return;
    const auto& plane = result->geometry->plane;
    CHECK(std::min(plane.xx_m2, plane.yy_m2) == 8. - 0x1p-27);
    const auto expected = pc::disk({{0., 0.}, 8. - 0x1p-27, 0., 8.}, e.radius_m);
    CHECK(expected && std::abs(*result->trace.first / expected->probability - 1.) < 1e-12);
}

/// @brief Retain the separate RTN orientations for both position and velocity responses.
void message_density() {
    auto study = fast();
    io::Cdm message{{}, {}, {}, *MissMeters::decimal(0, 0), {}, {}, {}, {}, {}, {}, {}, {}, {}};
    auto& a = message.objects[0];
    auto& b = message.objects[1];
    a.state = {study.encounter.primary.position_m, study.encounter.primary.velocity_mps};
    b.state = {study.encounter.secondary.position_m, study.encounter.secondary.velocity_mps};
    a.density = io::DensitySensitivity{.5, {0., 0., 4.}, {0., .002, 0.}};
    CHECK(!density_from_cdm(message));
    const auto one = density_driver(a, encounter::Basis::inertial);
    CHECK(one && one->sigma == .5 && one->sensitivity[2] == 4.);
    CHECK(!density_driver(b, encounter::Basis::inertial));
    b.density = a.density;
    const auto original = density_from_cdm(message);
    const auto rotated = density_from_cdm(message, encounter::Basis::inertial);
    CHECK(original && rotated);
    if (!original || !rotated) return;
    CHECK(original->basis == encounter::Basis::rtn && original->secondary.sensitivity[2] == 4.);
    CHECK(rotated->primary.sensitivity[2] == 4. && rotated->secondary.sensitivity[2] == -4.);
    CHECK(rotated->primary.sensitivity[4] == .002 && rotated->secondary.sensitivity[4] == -.002);
    Options options{};
    options.density = *original;
    const auto result = run(study, options);
    CHECK(result && result->density_cross && (*result->density_cross)[2][2] == -4.);
    CHECK(result && result->geometry && result->geometry->plane.xx_m2 == 108.);
    options.density = *rotated;
    const auto inertial = run(study, options);
    CHECK(result && inertial && result->trace.first &&
          result->trace.first == inertial->trace.first);
    options.density->basis = encounter::Basis::unspecified;
    CHECK(!run(study, options));
    CHECK(!density_from_cdm(message, encounter::Basis::unspecified));
    b.density->velocity_m_s[2] = std::numeric_limits<double>::quiet_NaN();
    CHECK(!density_from_cdm(message));
    b.density = a.density;
    b.frame = io::Frame::itrf;
    CHECK(!density_from_cdm(message, encounter::Basis::inertial));
    b.frame = a.frame;
    b.state.velocity_m_s = b.state.position_m;
    CHECK(!density_from_cdm(message, encounter::Basis::inertial));
}

/// @brief Distinguish a raw count, a modeled probability, a reviewed estimate and a failed stage.
void analytical() {
    auto s = fast();
    Options o;
    o.velocity_check = VelocityCheck::diagonal;
    o.plan.reduction = sequence::Mode::force;
    o.plan.integral = sequence::Mode::prevent;
    auto c = run(s, o);
    CHECK(c && c->trace.reduction && !c->trace.pc && c->trace.review);
    CHECK(c && c->trace.domain() &&
          c->trace.domain()->scope.support == sequence::Support::all_time &&
          c->trace.domain()->scope.pieces.empty() && c->trace.domain()->scope.origin == s.epoch);
    o.orbit.probability = rates::Probability::single_entry;
    auto a = run(s, o);
    CHECK(a && a->trace.reduction && a->trace.pc && !a->trace.integral_attempted);
    o.plan.integral = sequence::Mode::force;
    o.plan.full_window = false;
    auto b = run(s, o);
    CHECK(b && b->trace.integral && b->trace.reduction && b->trace.pc);
    CHECK(b && b->trace.pc && std::abs(*b->trace.pc / -std::expm1(-.125) - 1) < 1e-6);
    CHECK(b && b->trace.domain() && b->trace.domain()->scope.pieces.size() == 1 &&
          b->trace.domain()->scope.pieces.front().begin_s == (**b->integral).window.begin_s);
    o.plan.full_window = true;
    const auto extended = run(s, o);
    CHECK(extended && extended->trace.adopted == sequence::Code::extended &&
          extended->trace.domain());
    if (extended && extended->trace.domain()) {
        const auto& domain = extended->trace.domain()->scope;
        CHECK(domain.method == sequence::Code::extended && domain.origin == s.epoch);
        CHECK(domain.pieces.size() == 1 &&
              domain.pieces[0].begin_s == (**extended->integral).window.begin_s &&
              domain.pieces[0].end_s == (**extended->integral).window.end_s);
    }
    o.plan.full_window = false;
    o.orbit.max_samples = 1;
    auto f = run(s, o);
    CHECK(f && f->trace.review && f->integral && !f->integral->has_value());
    CHECK(f && f->integral_work && f->integral_work->window &&
          f->integral_work->work.samples == 1 &&
          f->trace.integral_state == sequence::State::budget && !f->trace.integral &&
          !a->integral_work);
    o.plan.reduction = sequence::Mode::prevent;
    CHECK(!run(s, o));
}

/// @brief Saturating a centered Rayleigh disk must never suppress escalation or reverse the signal.
void saturation() {
    auto s = fast();
    for (auto* c : {&s.encounter.primary_covariance, &s.encounter.secondary_covariance})
        for (unsigned j = 0; j < 3; ++j)
            (*c)[j][j] = .125;
    Options o;
    o.velocity_check = VelocityCheck::diagonal;
    o.plan.sample = sequence::Mode::automatic;
    o.plan.sample_at = 1.e-7;
    Trials t;
    t.trials = 8;
    t.dynamics = sdmc::Dynamics::position_only;
    o.sampling = t;
    const double edge = std::sqrt(27. * std::numbers::ln2);
    double previous = 0.;
    for (double radius : {4., std::nextafter(edge, 0.), edge, std::nextafter(edge, 10.), 5., 20.}) {
        s.encounter.radius_m = radius;
        auto a = run(s);
        CHECK(a && a->trace.pc && *a->trace.pc >= previous && *a->trace.pc > .99);
        if (a && a->trace.pc) previous = *a->trace.pc;
        CHECK(a && !a->trace.sample_attempted &&
              a->trace.sample_state == sequence::State::prevented &&
              a->trace.adopted == sequence::Code::plane && a->plane && *a->plane);
        if (radius == 4.) CHECK(a && a->trace.pc == -std::expm1(-32.));
        if (radius >= 5.) {
            CHECK(a && a->trace.pc == 1. && a->trace.plane_state == sequence::State::rounded_one);
            CHECK(a && a->plane && *a->plane &&
                  (**a->plane).log_complement == -2. * radius * radius);
        }
        auto b = run(s, o);
        CHECK(b && b->trace.sample_attempted);
        CHECK(b && b->trace.review && b->trace.precision == sequence::Precision::inadequate &&
              b->trace.sample && b->trace.sample->counts.trials == 8);
    }
}

/// @brief Check seeded empirical selection, explicit precision requirements and external binding.
void trials() {
    auto s = fast();
    Options o;
    o.velocity_check = VelocityCheck::diagonal;
    o.plan.sample = sequence::Mode::force;
    o.plan.full_window = false;
    CHECK(!run(s, o));
    Trials t;
    t.window = rates::Window{-.05, .05};
    t.trials = 1;
    t.seed = 17;
    t.dynamics = sdmc::Dynamics::position_only;
    t.options.relative_target = .5;
    o.sampling = t;
    auto zero = run(s, o);
    CHECK(zero && zero->trace.sample && zero->trace.sample->counts.trials == 1 &&
          zero->trace.sample->counts.hits == 0);
    CHECK(zero && zero->trace.review && zero->trace.precision == sequence::Precision::inadequate &&
          zero->trace.limits && zero->trace.limits->upper == .95 && zero->trace.pc != 0.);
    t.trials = 1024;
    o.sampling = t;
    auto a = run(s, o);
    CHECK(a && a->trace.adopted == sequence::Code::sample && a->sample && *a->sample);
    CHECK(a && a->trace.sample && a->trace.sample->counts.trials == 1024 && a->trace.limits);
    CHECK(a && a->trace.pc && std::abs(*a->trace.pc + std::expm1(-.125)) < .05 && !a->trace.review);
    t.options.relative_target = 1e-5;
    o.sampling = t;
    auto low = run(s, o);
    CHECK(low && low->trace.review && low->trace.sample &&
          low->trace.sample_fraction == a->trace.pc);
    CHECK(low && low->trace.precision == sequence::Precision::inadequate &&
          low->trace.adopted == low->trace.analytical);
    t.dynamics = sdmc::Dynamics::two_body;
    t.trials = 16;
    o.sampling = t;
    auto elements = run(s, o);
    CHECK(elements && elements->trace.sample && elements->sampled_elements);
    CHECK(elements && elements->sampling_covariance &&
          elements->sampling_covariance->objects[0].evaluated &&
          elements->sampling_covariance->objects[1].evaluated);
    t.orbital_elements = false;
    o.sampling = t;
    auto cartesian = run(s, o);
    CHECK(cartesian && cartesian->trace.sample && !cartesian->sampled_elements);
    CHECK(cartesian && !cartesian->sampling_covariance);
    t.window.reset();
    o.orbit.window = rates::Window{-.075, .075};
    o.sampling = t;
    auto inherited = run(s, o);
    CHECK(inherited && inherited->sample_window && inherited->sample_window->begin_s == -.075 &&
          inherited->sample_window->end_s == .075);
    o.orbit.window.reset();
    t.window = rates::Window{-.05, .05};
    t.dynamics = Numerical{};
    t.trials = 8;
    o.sampling = t;
    auto high = run(s, o);
    CHECK(high && high->trace.sample && high->trace.sample->counts.trials == 8);
    const auto manifest = digest::sha256("test encounter");
    const std::string bytes = "CONJKIT-BFMC/1\nprimary=1\nsecondary=2\nevent=3\nmanifest_sha256=" +
                              digest::hex(manifest) +
                              "\ncreated_tai_ns=80\nstart_tai_ns=-10\ntca_tai_ns=0\nstop_tai_ns="
                              "10\nradius_um=5000000\ntrials=1\nmodel=iid-fixed-sphere\nindex,"
                              "duration_ns,closest_tai_ns,minimum_um,hit\n0,20,0,1000000,1\n";
    External x{bytes,
               {{1, 2, 3, manifest, {-10}, {0}, {10}, 5000000, 1},
                digest::sha256(bytes),
                {90},
                {100},
                .95,
                4096,
                1}};
    o.sampling = x;
    CHECK(!run(s, o));
    o.identity = Binding{1, 2, 3, manifest};
    auto external = run(s, o);
    CHECK(external && external->trace.review);
    std::string miss = bytes;
    miss.replace(miss.find("1000000,1"), 9, "6000000,0");
    auto missed = x;
    missed.bytes = miss;
    missed.request.product = digest::sha256(miss);
    o.sampling = missed;
    o.plan.sample_relative_target = .1;
    auto one = run(s, o);
    CHECK(one && one->trace.precision == sequence::Precision::inadequate &&
          one->trace.sample_target == .1);
    o.plan.sample_relative_target.reset();
    CHECK(one && one->trace.review && one->trace.limits && one->trace.limits->upper == .95);
    CHECK(one && one->trace.sample && one->trace.sample->counts.hits == 0 && one->trace.pc != 0.);
    o.sampling = x;
    CHECK(external && external->trace.precision == sequence::Precision::unspecified &&
          external->trace.sample_fraction == 1. && external->product && *external->product);
    o.plan.sample_relative_target = .1;
    auto insufficient = run(s, o);
    CHECK(insufficient && insufficient->trace.review &&
          insufficient->trace.precision == sequence::Precision::inadequate);
    o.plan.sample_relative_target.reset();
    o.identity->primary = 4;
    CHECK(!run(s, o));
    o.identity->primary = 1;
    x.bytes = "invalid";
    o.sampling = x;
    auto invalid = run(s, o);
    CHECK(invalid && invalid->trace.review && invalid->product && !*invalid->product);
    s.epoch = {1};
    CHECK(!run(s, o));
}
} // namespace

/// @brief Execute the integrated selection scenarios.
/// @return Nonzero on any failure.
int main() {
    velocity_quality();
    planes();
    shared_mode();
    message_density();
    analytical();
    saturation();
    trials();
    return finish();
}
