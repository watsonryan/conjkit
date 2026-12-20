/**
 * @file sequence.cpp
 * @brief Exercise conditional adoption, external trial counts and failed stage retention.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include <conjkit/sequence.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
using namespace conjkit;
using namespace conjkit::sequence;

/// @brief Probe strict diagnostic limits and inclusive sampling cuts one double apart.
void boundary_matrix() {
    auto values = [](double x) {
        return std::array{std::nextafter(x, 0.), x, std::nextafter(x, 1.)};
    };
    const auto estimate = *rates::interpret(.25, rates::Probability::single_entry);
    Indicators red{}, integral{};
    Engines engines{};
    engines.reduction = [&]() { return Reduction{estimate, red, Code::reduced_full}; };
    engines.integral = [&](bool) { return Integral{estimate, integral}; };
    for (auto member : {&Indicators::extended, &Indicators::offset, &Indicators::inaccurate}) {
        Plan p{};
        p.first = .25;
        for (auto x : values(p.plane_cut.*member)) {
            p.usage = Indicators{};
            (*p.usage).*member = x;
            auto result = run(p, engines);
            CHECK(result && result->reduction_attempted == (x > p.plane_cut.*member));
        }
        p.usage = Indicators{};
        p.reduction = Mode::force;
        for (auto x : values(p.reduction_cut.*member)) {
            red.*member = x;
            auto result = run(p, engines);
            CHECK(result && result->integral_attempted == (x > p.reduction_cut.*member));
        }
        red = {};
        p.integral = Mode::force;
        for (auto x : values(p.integral_cut.*member)) {
            integral.*member = x;
            auto result = run(p, engines);
            CHECK(result && result->review == (x > p.integral_cut.*member));
        }
        integral = {};
    }
    Plan p{};
    p.usage = Indicators{};
    p.sample = Mode::automatic;
    for (double cut : {1e-8, 1e-7, 1e-6, 1e-4}) {
        p.sample_at = cut;
        for (double x : values(cut)) {
            p.first = x;
            auto r = run(p, engines);
            CHECK(r && r->sample_attempted == (x >= cut));
        }
    }
    p.usage = Indicators{0., 0., 1.};
    for (double x : values(p.proxy_at)) {
        p.upper = x;
        auto r = run(p, engines);
        CHECK(r && r->proxy_above_cut == (x >= p.proxy_at) && r->adopted == Code::reduced_full);
    }
    p.sample = Mode::prevent;
    p.integral = Mode::force;
    engines.reduction = {};
    for (double nc : values(p.small_count)) {
        engines.integral = [&](bool) {
            return Integral{*rates::interpret(nc, rates::Probability::single_entry), {0., 0., .1}};
        };
        auto r = run(p, engines);
        CHECK(r && r->adopted == Code::extended && r->review == (nc >= p.small_count));
    }
}

/// @brief Cross three sampling modes with independent applicability and precision expectations.
void reason_matrix() {
    enum class Case { plane, covariance, missing, count, saturation };
    struct Expected {
        Case input;         ///< Initial condition.
        Mode mode;          ///< Sampling control.
        const char* calls;  ///< Executed or requested stages, in order.
        Code previous;      ///< Analytical selection before sampling.
        Code success;       ///< Selection when the sample is adequate or prevented.
        bool review;        ///< Review after adequate sampling or prevention.
        bool applicability; ///< Model issue remaining after an inadequate sample.
    };
    using enum Mode;
    using enum Code;
    // This table fixes the selector contract independently of its branch conditions.
    const Expected cases[]{
        {Case::plane, prevent, "PR", reduced_full, reduced_full, false, false},
        {Case::plane, automatic, "PRS", reduced_full, sample, false, false},
        {Case::plane, force, "PRIS", integrated, sample, false, false},
        {Case::covariance, prevent, "P", none, none, true, true},
        {Case::covariance, automatic, "PS", none, sample, true, true},
        {Case::covariance, force, "PS", none, sample, true, true},
        {Case::missing, prevent, "PRI", plane, plane, true, true},
        {Case::missing, automatic, "PRIS", plane, sample, false, true},
        {Case::missing, force, "PRIS", plane, sample, false, true},
        {Case::count, prevent, "PRI", integrated, integrated, true, false},
        {Case::count, automatic, "PRIS", integrated, sample, false, false},
        {Case::count, force, "PRIS", integrated, sample, false, false},
        {Case::saturation, prevent, "PR", reduced_full, reduced_full, true, true},
        {Case::saturation, automatic, "PRS", reduced_full, sample, true, true},
        {Case::saturation, force, "PRIS", integrated, sample, true, true},
    };
    for (const auto& row : cases) {
        for (int successor : {0, 1, 2}) {
            std::string order;
            Plan p;
            p.usage = Indicators{.inaccurate = .1};
            p.sample = row.mode;
            p.sample_relative_target = .1;
            p.sample_at = .005;
            Engines e;
            e.independent_sample = true;
            e.plane = [&]() -> Outcome<double> {
                order += 'P';
                if (row.input == Case::covariance) return State::invalid_covariance;
                if (row.input == Case::saturation) return State::saturation;
                return .1;
            };
            auto nc =
                *rates::interpret(.01, row.input == Case::count ? rates::Probability::count_only
                                                                : rates::Probability::single_entry);
            e.reduction = [&]() -> Outcome<Reduction> {
                order += 'R';
                if (row.input == Case::missing) return State::missing;
                return Reduction{nc, {}, reduced_full};
            };
            e.integral = [&](bool) -> Outcome<Integral> {
                order += 'I';
                if (row.input == Case::missing) return State::missing;
                return Integral{nc, {}};
            };
            e.sample = [&]() -> Outcome<Sample> {
                order += 'S';
                if (successor == 1) return State::budget;
                if (successor == 2) return Sample{{1, 0}, .95};
                return Sample{{10000, 1000}, .95};
            };
            const auto t = run(p, e);
            CHECK(t);
            if (!t) continue;
            const bool attempted = row.mode != prevent;
            const bool failed = attempted && successor != 0;
            CHECK(order == row.calls && t->sample_attempted == attempted);
            CHECK(t->analytical == row.previous);
            CHECK(t->adopted == (failed ? row.previous : row.success));
            CHECK(t->review == (failed || row.review));
            const bool failed_model = failed && successor == 1;
            CHECK(t->applicability_review ==
                  (failed_model || ((failed || !attempted) ? row.applicability : row.review)));
            CHECK(std::ranges::any_of(t->reasons, [](const Reason& r) { return !r.resolved_by; }) ==
                  t->review);
            if (row.input == Case::count) {
                const auto resolver =
                    attempted && successor == 0 ? std::optional{Stage::sample} : std::nullopt;
                CHECK(std::ranges::count_if(t->reasons, [&](const Reason& reason) {
                          return reason.issue == Issue::count_only &&
                                 reason.resolved_by == resolver;
                      }) == 2);
            }
            if (row.input == Case::covariance) {
                CHECK(!t->reduction_attempted && !t->integral_attempted);
                CHECK(t->reduction_state == State::invalid_covariance &&
                      t->integral_state == State::invalid_covariance);
                e.independent_sample = false;
                const auto dependent = run(p, e);
                CHECK(dependent && dependent->review && !dependent->sample_attempted);
            }
            if (attempted && successor == 2)
                CHECK(t->precision == Precision::inadequate && t->limits &&
                      t->limits->upper == .95);
        }
    }
    Plan p;
    p.first = .1;
    p.usage = Indicators{.covariance = true};
    p.sample = automatic;
    p.sample_at = 1.e-7;
    Engines e;
    e.reduction = [] {
        return Reduction{
            *rates::interpret(1.e-9, rates::Probability::single_entry), {}, reduced_full};
    };
    auto warning = run(p, e);
    CHECK(warning && warning->review && warning->applicability_review && warning->sample_attempted);
    CHECK(warning && warning->pc == 1.e-9 && warning->adopted == reduced_full);
    CHECK(warning && warning->reasons.front().impact == Impact::inputs &&
          warning->reasons.front().issue == Issue::covariance &&
          !warning->reasons.front().resolved_by);
    p.sample_relative_target = .1;
    e.sample = [] { return Sample{{10000, 1000}, .95}; };
    warning = run(p, e);
    CHECK(warning && warning->adopted == sample && warning->review &&
          warning->applicability_review && warning->precision == Precision::met);
}

/// @brief Test branch boundaries and diagnostic provenance with observable call counts.
/// @return Nonzero if a conditional call or its result is incorrect.
int main() {
    subcase("f6.matrix", boundary_matrix);
    subcase("f6.reasons", reason_matrix);
    const auto usage = applicability({-1., 1.}, 100., 0., false);
    CHECK(usage && usage->extended == 0.02 && usage->offset == 0.01);
    CHECK(!applicability({1., -1.}, 100., 0., false));
    CHECK(!applicability({-1., 1.}, 0., 0., false));
    CHECK(applicability({-1000., 1.}, 100., 1., true)->offset == 1);
    CHECK(std::abs(applicability({0., 1.}, 100., std::log(2.), false)->inaccurate - .5) < 1e-14);
    CHECK(disagreement(0., 0.) == 0 && disagreement(0., 1.) == 2);
    CHECK(disagreement(1e308, 1e308) == 0 && !disagreement(-1., 0.));
    unsigned calls = 0;
    bool full = false;
    auto evidence = [](double nc) {
        return *rates::interpret(nc, rates::Probability::single_entry);
    };
    Reduction red{evidence(.2), {.05, .1, .1}, Code::reduced, .2};
    Integral integral{evidence(.25), {.5, .75, .01}};
    Engines engines{[&]() {
                        ++calls;
                        return .1;
                    },
                    [&]() {
                        ++calls;
                        return red;
                    },
                    [&](bool wide) {
                        full = wide;
                        ++calls;
                        return integral;
                    },
                    []() { return Sample{{100, 2}, .95, std::nullopt}; }};
    Plan p{};
    p.usage = *usage;
    auto x = run(p, engines);
    CHECK(x && x->adopted == Code::plane && x->pc == .1 && calls == 1 && !x->review);
    p.first = .4;
    x = run(p, engines);
    CHECK(x && x->pc == .4 && x->supplied && calls == 1 && !x->plane_attempted);
    p.recompute = true;
    x = run(p, engines);
    CHECK(x && !x->supplied && x->pc == .1 && calls == 2);
    p.usage->extended = std::nextafter(.02, 1.);
    x = run(p, engines);
    CHECK(x && x->adopted == Code::reduced && x->pc == .2 && calls == 4 && !x->integral_attempted);
    p.usage = Indicators{0, 0, .03};
    p.upper = std::nextafter(1e-10, 0.);
    p.log_correction = 1.;
    x = run(p, engines);
    CHECK(x && x->proxy == p.upper && x->pc == .2 && x->adopted == Code::reduced &&
          x->reduction_attempted);
    p.upper = 1e-10;
    CHECK(run(p, engines)->adopted == Code::reduced);
    p.upper.reset();
    p.log_correction = -100.;
    x = run(p, engines);
    CHECK(x && x->adopted == Code::reduced && x->proxy && *x->proxy > 0 && *x->proxy < 1e-10);
    p.log_correction = -1000.;
    x = run(p, engines);
    CHECK(x && !x->proxy && x->reduction_attempted && x->pc == .2);
    p.log_correction = -100.;
    p.proxy = false;
    CHECK(run(p, engines)->adopted == Code::reduced);
    p.usage.reset();
    red.usage.offset = .11;
    x = run(p, engines);
    CHECK(x && x->adopted == Code::extended && full && x->integral_attempted && x->pc == .25);
    red.usage = {0, 0, .11};
    x = run(p, engines);
    CHECK(x && x->adopted == Code::integrated && !full && !x->review);
    integral.usage.inaccurate = .011;
    x = run(p, engines);
    CHECK(x && x->adopted == Code::plane_substitution && x->pc == .2 &&
          x->integral->estimate.nc == .25);
    CHECK(x && std::ranges::any_of(x->reasons, [](const Reason& r) {
              return r.stage == Stage::integral && r.issue == Issue::accuracy &&
                     r.resolved_by == Stage::reduction;
          }));
    red.plane_alternative = .01;
    CHECK(run(p, engines)->review);
    red.method = Code::reduced_plane;
    x = run(p, engines);
    CHECK(x && x->adopted == Code::plane_substitution && x->review && x->pc == .2);
    red.method = Code::reduced_full;
    red.usage = {};
    p.integral = Mode::force;
    p.reduction = Mode::prevent;
    CHECK(!run(p, engines));
    p.reduction = Mode::automatic;
    p.sample = Mode::force;
    p.integral = Mode::prevent;
    CHECK(!run(p, engines));
    p.integral = Mode::automatic;
    x = run(p, engines);
    CHECK(x && x->review && x->adopted == Code::integrated && x->pc == .25);
    CHECK(x && x->sample_fraction == .02 && x->precision == Precision::unspecified);
    CHECK(x && x->limits && x->limits->lower < .02 && x->limits->upper > .02);
    engines.sample = []() { return Sample{{1000, 0}, .95, digest::sha256("external")}; };
    x = run(p, engines);
    CHECK(x && x->adopted == Code::integrated && x->pc == .25 && x->limits->upper > 0 && x->review);
    p.sample_relative_target = .1;
    x = run(p, engines);
    CHECK(x && x->precision == Precision::inadequate && x->review && x->sample_fraction == 0.);
    // A precise study cannot settle the outstanding angular warning.
    engines.sample = []() { return Sample{{10000, 1000}, .95, {}}; };
    x = run(p, engines);
    CHECK(x && x->precision == Precision::met && x->review && x->applicability_review);
    integral.usage = {};
    p.usage = Indicators{};
    for (bool external : {false, true}) {
        engines.sample = [&]() {
            Sample s{{100000, 50000}, .95, {}};
            if (external) s.external = digest::sha256("external");
            return s;
        };
        x = run(p, engines);
        CHECK(x && x->precision == Precision::met && !x->review && x->pc == .5 &&
              x->adopted == (external ? Code::external : Code::sample));
        CHECK(x && x->central_endpoints && x->central_endpoints->lower < x->limits->lower);
        if (!x || !x->central_endpoints) continue;
        const double bound =
            std::max(.5 - x->central_endpoints->lower, x->central_endpoints->upper - .5) * 2;
        p.sample_relative_target = bound;
        CHECK(!run(p, engines)->review);
        p.sample_relative_target = std::nextafter(bound, 0.);
        CHECK(run(p, engines)->review);
        p.sample_relative_target = .1;
    }
    p.sample_relative_target = 0.;
    CHECK(!run(p, engines));
    p.sample_relative_target.reset();
    engines.sample = []() { return Sample{{1000, 1}, .95, digest::Hash{}}; };
    CHECK(!run(p, engines));
    engines.sample = {};
    x = run(p, engines);
    CHECK(x && x->sample_attempted && !x->sample && x->review && x->pc == .25);
    p.sample = Mode::prevent;
    p.integral = Mode::force;
    integral.estimate = *rates::interpret(2., rates::Probability::count_only);
    x = run(p, engines);
    CHECK(x && !x->pc && x->integral->estimate.nc == 2 && x->review);
    integral.estimate.pc = .9;
    CHECK(!run(p, engines));
    engines.integral = {};
    x = run(p, engines);
    CHECK(x && x->review && x->integral_attempted && !x->integral && x->pc == .2);
    x = run(p, {});
    CHECK(x && x->review && !x->pc && x->adopted == Code::none);
    p.first = std::numeric_limits<double>::quiet_NaN();
    CHECK(!run(p, engines));
    p = {};
    p.usage = *usage;
    p.sample = Mode::automatic;
    p.sample_at = .1;
    CHECK(run(p, engines)->sample_attempted);
    p.sample_at = std::nextafter(.1, 1.);
    CHECK(!run(p, engines)->sample_attempted);
    p = {};
    p.usage = Indicators{.2, 0, 0};
    red.method = Code::reduced_plane;
    red.usage = {.9, 0, 0};
    engines.integral = [&](bool) { return Integral{evidence(.3), {}}; };
    x = run(p, engines);
    CHECK(x && x->adopted == Code::plane_substitution && x->pc == .2 && x->review);
    p.integral = p.reduction = Mode::prevent;
    p.usage = Indicators{0, 0, .1};
    p.first = 0.;
    p.log_correction = 710.;
    x = run(p, engines);
    CHECK(x && !x->proxy && x->pc == 0. && x->review);
    p.first = std::numeric_limits<double>::denorm_min();
    x = run(p, engines);
    CHECK(x && x->proxy && *x->proxy > 1e-16 && *x->proxy < 1e-14);
    p = {};
    p.integral = Mode::force;
    engines.reduction = {};
    engines.integral = [&](bool) { return Integral{evidence(1.e-18), {.1, .1, .02}}; };
    x = run(p, engines);
    CHECK(x && !x->review && x->adopted == Code::extended && x->reduction_attempted &&
          !x->reduction);
    engines.reduction = [&]() { return Reduction{evidence(.2), {}, Code::reduced_full}; };
    x = run(p, engines);
    CHECK(x && x->review && x->adopted == Code::integrated);
    p.full_window = true;
    CHECK(run(p, engines)->adopted == Code::extended);
    p.sample = Mode::automatic;
    engines.sample = []() { return Sample{{sampling::max_trials + 1, 0}, .99, {}}; };
    x = run(p, engines);
    CHECK(x && x->sample_attempted && x->limit_failure && x->review && !x->limits &&
          x->pc == 1e-18);
    // No proxy, however tiny, may replace a failed plane or suppress a fallback.
    p = {};
    p.usage = Indicators{};
    p.upper = 1.e-30;
    p.sample = Mode::automatic;
    p.sample_at = 1.e-7;
    auto failed = run(p, {});
    CHECK(failed && !failed->first && !failed->pc && failed->proxy == p.upper && failed->review);
    CHECK(failed && failed->reduction_attempted && failed->integral_attempted &&
          failed->sample_attempted);
    CHECK(failed && failed->plane_state == State::missing &&
          failed->sample_state == State::missing);
    Engines faults{};
    faults.plane = []() { return State::missing; };
    p.plane_domain = EvaluatedDomain{};
    const auto absent = run(p, faults);
    CHECK(absent && !absent->plane_domain && absent->plane_state == State::missing);
    CHECK(absent && !absent->reasons.empty() &&
          absent->reasons.front().issue == Issue::missing_support);
    p.plane_domain.reset();
    faults.plane = []() { return State::saturation; };
    p.reduction = p.integral = p.sample = Mode::prevent;
    auto prohibited = run(p, faults);
    CHECK(prohibited && !prohibited->pc && prohibited->review &&
          prohibited->plane_state == State::saturation &&
          prohibited->integral_state == State::prevented &&
          prohibited->reduction_state == State::prevented);
    p.reduction = p.integral = p.sample = Mode::automatic;
    faults.reduction = []() { return State::budget; };
    faults.integral = [&](bool) { return Integral{evidence(1.e-15), {}}; };
    auto recovery = run(p, faults);
    CHECK(recovery && recovery->review && recovery->sample_attempted &&
          recovery->plane_state == State::saturation &&
          recovery->reduction_state == State::budget && recovery->integral_state == State::success);
    p = {};
    p.first = .2;
    p.usage = Indicators{0., 0., 0., true};
    p.reduction = p.integral = Mode::prevent;
    p.sample = Mode::automatic;
    p.sample_at = .1;
    p.sample_relative_target = .1;
    engines.sample = []() { return Sample{{10000, 1000}, .95, {}}; };
    x = run(p, engines);
    CHECK(x && x->review && x->applicability_review && x->precision == Precision::met);
    p.usage = Indicators{};
    x = run(p, engines);
    CHECK(x && !x->review && !x->applicability_review && x->precision == Precision::met);
    for (bool external : {false, true}) {
        engines.sample = [&]() {
            Sample s{{1, 0}, .95, {}};
            if (external) s.external = digest::sha256("product");
            return s;
        };
        x = run(p, engines);
        CHECK(x && x->review && x->precision == Precision::inadequate && x->sample_fraction == 0. &&
              x->limits && x->limits->upper == .95 && x->pc == .2);
    }
    return finish();
}
