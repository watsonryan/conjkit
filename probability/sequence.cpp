/**
 * @file sequence.cpp
 * @brief Escalate ground studies while retaining unsuccessful and superseded estimates.
 * @author Watson
 */
#include <conjkit/sequence.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <sstream>
namespace conjkit::sequence {
namespace {
/// @brief Validate a finite count or indicator.
/// @param x Value to check.
/// @return True for finite nonnegative inputs.
bool valid(double x) noexcept {
    return std::isfinite(x) && x >= 0;
}
/// @brief Validate an optional probability.
/// @param x Supplied probability.
/// @return True for an absent or bounded value.
bool probability(std::optional<double> x) noexcept {
    return !x || (valid(*x) && *x <= 1);
}
/// @brief Validate supplied indicators.
/// @param x Dimensionless measurements.
/// @return True for usable diagnostics.
bool valid(Indicators x) noexcept {
    return valid(x.extended) && valid(x.offset) && valid(x.inaccurate);
}
/// @brief Verify that the declared count model reproduces all derived probability fields.
/// @param x Evidence returned by a stage.
/// @return True for consistent observations.
bool valid(rates::Evidence x) noexcept {
    const auto checked = rates::interpret(x.nc, x.interpretation);
    return checked && checked->pc == x.pc && checked->pc_upper == x.pc_upper;
}
/// @brief Check whether the interaction window requires special treatment.
/// @param x Measurements.
/// @param c Inclusive acceptance limits.
/// @return True for excessive relative offset or duration.
bool wide(Indicators x, Indicators c) noexcept {
    return x.extended > c.extended || x.offset > c.offset;
}
/// @brief Check controls and finite thresholds before executing any method.
/// @param p Study request.
/// @return True if the study is admissible.
bool admissible(const Plan& p) noexcept {
    for (auto c : {p.plane_cut, p.reduction_cut, p.integral_cut})
        if (!valid(c) || c.covariance) return false;
    for (auto m : {p.reduction, p.integral, p.sample})
        if (m < Mode::automatic || m > Mode::force) return false;
    const bool force = p.sample == Mode::force || p.integral == Mode::force;
    return !(force && (p.reduction == Mode::prevent || p.integral == Mode::prevent)) &&
           probability(p.first) && probability(p.upper) && probability(p.proxy_at) &&
           probability(p.sample_at) && (!p.usage || valid(*p.usage)) &&
           (!p.log_correction || std::isfinite(*p.log_correction)) && valid(p.small_count) &&
           (!p.sample_relative_target ||
            (std::isfinite(*p.sample_relative_target) && *p.sample_relative_target > 0));
}
/// @brief Checked addition of a directed binary64 offset to a signed nanosecond epoch.
/// @param origin Exact epoch.
/// @param seconds Binary64 displacement.
/// @param upper Round toward the upper end of the enclosing interval.
/// @return Shifted instant, or no instant if the result lies outside signed TAI.
std::optional<Instant> shifted(Instant origin, double seconds, bool upper) noexcept {
    using I = std::int64_t;
    using U = std::uint64_t;
    constexpr auto lo = std::numeric_limits<I>::min(), hi = std::numeric_limits<I>::max();
    const bool negative = seconds < 0;
    const double x = std::abs(seconds);
    const double nearest = x * 1.e9;
    if (!(nearest <= 0x1p64)) return {};
    // Compute the low part separately. A rounded product equal to an integer
    // may still represent an offset lying strictly on one side of that integer.
    const double base = std::min(std::floor(nearest), std::nextafter(0x1p64, 0.));
    const double residual = std::fma(x, 1.e9, -base);
    const double correction = (upper != negative) ? std::ceil(residual) : std::floor(residual);
    auto magnitude = static_cast<U>(base);
    if (correction < 0)
        magnitude -= static_cast<U>(-correction);
    else {
        if (static_cast<U>(correction) > UINT64_MAX - magnitude) return {};
        magnitude += static_cast<U>(correction);
    }
    const auto epoch = static_cast<U>(origin.tai_ns);
    if (negative ? magnitude > epoch - U(lo) : magnitude > U(hi) - epoch) return {};
    return Instant{static_cast<I>(negative ? epoch - magnitude : epoch + magnitude)};
}
} // namespace

std::optional<TcaWindow> covering(Interval offsets) noexcept {
    if (!(offsets.begin_s < offsets.end_s)) return {};
    auto a = shifted(offsets.origin, offsets.begin_s, false);
    auto b = shifted(offsets.origin, offsets.end_s, true);
    if (!a || !b) return {};
    return *TcaWindow::between(*a, *b);
}

const EvaluatedDomain* Trace::domain() const noexcept {
    using enum Code;
    switch (adopted) {
    case independent_enclosure:
        // Only a separate evidence record can supply this support.
        return nullptr;
    case plane:
        return plane_domain ? &*plane_domain : nullptr;
    case reduced:
    case reduced_full:
    case reduced_plane:
    case plane_substitution:
        return reduction && reduction->domain ? &*reduction->domain : nullptr;
    case integrated:
    case extended:
        return integral && integral->domain ? &*integral->domain : nullptr;
    case Code::sample:
    case external:
        return this->sample && this->sample->domain ? &*this->sample->domain : nullptr;
    default:
        return nullptr;
    }
}
std::optional<Indicators> applicability(rates::Window w, double period, double factor,
                                        bool covariance) noexcept {
    if (!std::isfinite(w.begin_s) || !std::isfinite(w.end_s) || w.end_s < w.begin_s ||
        !std::isfinite(period) || period <= 0 || !std::isfinite(factor))
        return {};
    return Indicators{std::min(1., (w.end_s - w.begin_s) / period),
                      std::min(1., std::max(std::abs(w.begin_s), std::abs(w.end_s)) / period),
                      -std::expm1(-std::abs(factor)), covariance};
}
std::optional<double> disagreement(double a, double b) noexcept {
    if (!valid(a) || !valid(b)) return {};
    if (a == b) return 0.;
    const double scale = std::max(a, b);
    return 2. * (std::abs(a - b) / scale) / (1 + std::min(a, b) / scale);
}
std::expected<Trace, Error> run(const Plan& p, const Engines& engines) {
    if (!admissible(p)) return std::unexpected(Error::invalid_plan);
    Trace t;
    // All selectors and consumers observe the same unresolved conditions.
    const auto add = [&](Stage stage, Impact impact, Issue issue, State state) {
        t.reasons.push_back({stage, impact, issue, state});
    };
    const auto resolve = [&](Stage stage) {
        for (auto& r : t.reasons) {
            if (r.resolved_by || r.impact == Impact::inputs || r.issue == Issue::saturation ||
                (r.impact == Impact::output && !t.pc))
                continue;
            // Statistical precision alone cannot validate an unresolved rate model.
            if (stage == Stage::sample && r.stage == Stage::integral &&
                (r.issue == Issue::accuracy || r.issue == Issue::span))
                continue;
            r.resolved_by = stage;
        }
    };
    const auto diagnose = [&](Stage stage, State state, Indicators usage, Indicators cut) {
        if (usage.covariance) add(stage, Impact::inputs, Issue::covariance, state);
        if (wide(usage, cut)) add(stage, Impact::method, Issue::span, state);
        if (usage.inaccurate > cut.inaccurate) add(stage, Impact::method, Issue::accuracy, state);
    };
    const auto unavailable = [&](Stage stage, State state) {
        if (state == State::invalid_covariance)
            add(stage, Impact::inputs, Issue::covariance, state);
        else if (state == State::saturation)
            add(stage, Impact::output, Issue::saturation, state);
        else
            add(stage, Impact::method,
                state == State::missing ? Issue::missing_support : Issue::execution, state);
    };
    const auto unresolved = [&](bool applicability = false) {
        return std::ranges::any_of(t.reasons, [&](const Reason& reason) {
            return !reason.resolved_by && (!applicability || reason.impact != Impact::output ||
                                           reason.issue == Issue::saturation);
        });
    };
    const auto finish = [&]() {
        t.applicability_review = unresolved(true);
        t.review = unresolved() || !t.pc;
        return std::move(t);
    };

    if (p.reduction == Mode::prevent) t.reduction_state = State::prevented;
    if (p.integral == Mode::prevent) t.integral_state = State::prevented;
    if (p.sample == Mode::prevent) t.sample_state = State::prevented;
    t.supplied = p.first && !p.recompute;
    t.plane_attempted = !t.supplied;
    t.plane_state = t.supplied ? State::supplied : State::missing;
    if (t.supplied)
        t.first = p.first;
    else if (engines.plane)
        t.first = engines.plane().record(t.plane_state);
    if (!probability(t.first)) return std::unexpected(Error::invalid_result);
    t.pc = t.first;
    if (t.pc) t.adopted = Code::plane;
    if (t.first) t.plane_domain = p.plane_domain;
    if (!t.first) unavailable(Stage::plane, t.plane_state);
    if (engines.invalid_velocity_covariance) {
        // A velocity quality issue affects all later methods, including forced requests.
        if (t.plane_state != State::invalid_covariance)
            add(Stage::plane, Impact::inputs, Issue::covariance, State::invalid_covariance);
        if (p.reduction != Mode::prevent) t.reduction_state = State::invalid_covariance;
        if (p.integral != Mode::prevent) t.integral_state = State::invalid_covariance;
        if (p.sample != Mode::prevent) t.sample_state = State::invalid_covariance;
        t.analytical = t.adopted;
        return finish();
    }
    if (p.usage)
        diagnose(Stage::plane, t.plane_state, *p.usage, p.plane_cut);
    else
        add(Stage::plane, Impact::method, Issue::missing_support, t.plane_state);
    t.review = unresolved();
    bool unusable = t.plane_state == State::invalid_covariance;
    if (p.usage && t.review && p.proxy) {
        t.proxy = p.upper;
        if (!t.proxy && p.log_correction && t.first) {
            if (*p.log_correction == 0)
                t.proxy = t.first;
            else if (*t.first > 0) {
                const double scaled =
                    std::exp(std::min(0., std::log(*t.first) + *p.log_correction));
                if (scaled > 0) t.proxy = scaled;
            }
        }
        if (t.proxy) {
            t.proxy_method = p.upper ? Code::upper : Code::scaled;
            t.proxy_above_cut = *t.proxy >= p.proxy_at;
        }
    }
    const bool force3 = p.sample == Mode::force || p.integral == Mode::force;
    t.reduction_attempted =
        p.reduction != Mode::prevent && (t.review || force3 || p.reduction == Mode::force);
    if (unusable && t.reduction_attempted) {
        t.reduction_attempted = false;
        t.reduction_state = State::invalid_covariance;
        unavailable(Stage::reduction, t.reduction_state);
    }
    if (t.reduction_attempted) {
        t.reduction_state = State::missing;
        if (engines.reduction) t.reduction = engines.reduction().record(t.reduction_state);
        t.review = true;
        if (t.reduction) {
            const auto& r = *t.reduction;
            if (!valid(r.estimate) || !valid(r.usage) ||
                (r.plane_alternative && !valid(*r.plane_alternative)) ||
                (r.method != Code::reduced && r.method != Code::reduced_plane &&
                 r.method != Code::reduced_full))
                return std::unexpected(Error::invalid_result);
            t.adopted = r.method;
            t.pc = r.estimate.pc;
            resolve(Stage::reduction);
            diagnose(Stage::reduction, t.reduction_state, r.usage, p.reduction_cut);
            if (!t.pc) add(Stage::reduction, Impact::output, Issue::count_only, t.reduction_state);
            // Only new limitations of this approximation request integration.
            // Shared warnings remain active at the final review and sampling gates.
            t.review = std::ranges::any_of(t.reasons, [](const Reason& reason) {
                return reason.stage == Stage::reduction && !reason.resolved_by;
            });
        } else {
            unavailable(Stage::reduction, t.reduction_state);
            unusable |= t.reduction_state == State::invalid_covariance;
        }
    }
    t.integral_attempted =
        p.integral != Mode::prevent && (force3 || !t.pc || (t.reduction_attempted && t.review));
    if (unusable && t.integral_attempted) {
        t.integral_attempted = false;
        t.integral_state = State::invalid_covariance;
        unavailable(Stage::integral, t.integral_state);
    }
    if (t.integral_attempted) {
        t.full_window =
            p.full_window.value_or(!t.reduction || wide(t.reduction->usage, p.reduction_cut));
        t.integral_state = State::missing;
        if (engines.integral) t.integral = engines.integral(t.full_window).record(t.integral_state);
        t.review = true;
        if (t.integral) {
            const auto& i = *t.integral;
            if (!valid(i.estimate) || !valid(i.usage))
                return std::unexpected(Error::invalid_result);
            const bool plane = t.adopted == Code::reduced_plane;
            bool inaccurate = i.usage.inaccurate > p.integral_cut.inaccurate;
            bool substitute = plane;
            if (inaccurate && !plane && t.reduction) {
                const auto& r = *t.reduction;
                substitute =
                    r.plane_alternative && *disagreement(r.estimate.nc, *r.plane_alternative) <=
                                               p.reduction_cut.inaccurate;
            } else if (i.estimate.nc < p.small_count)
                inaccurate = false;
            if (substitute) {
                t.adopted = Code::plane_substitution;
                if (inaccurate)
                    t.reasons.push_back({Stage::integral, Impact::method, Issue::accuracy,
                                         t.integral_state, Stage::reduction});
                inaccurate = false;
            } else {
                t.adopted = t.full_window ? Code::extended : Code::integrated;
                t.pc = i.estimate.pc;
                resolve(Stage::integral);
            }
            auto usage = i.usage;
            if (!inaccurate) usage.inaccurate = 0.;
            diagnose(Stage::integral, t.integral_state, usage, p.integral_cut);
            if (!t.pc) add(Stage::integral, Impact::output, Issue::count_only, t.integral_state);
        } else {
            unavailable(Stage::integral, t.integral_state);
            unusable |= t.integral_state == State::invalid_covariance;
        }
    }
    t.review = unresolved();
    t.analytical = t.adopted;
    t.sample_attempted = p.sample != Mode::prevent && (p.sample == Mode::force || !t.first ||
                                                       !t.pc || *t.pc >= p.sample_at || t.review);
    if (unusable && t.sample_attempted && !engines.independent_sample) {
        t.sample_attempted = false;
        t.sample_state = State::invalid_covariance;
        unavailable(Stage::sample, t.sample_state);
    }
    if (t.sample_attempted) {
        t.sample_state = State::missing;
        if (engines.sample) t.sample = engines.sample().record(t.sample_state);
        t.review = true;
        if (t.sample) {
            const auto& s = *t.sample;
            if (s.external == digest::Hash{} || !s.counts.trials ||
                s.counts.hits > s.counts.trials || !(s.confidence > 0 && s.confidence < 1))
                return std::unexpected(Error::invalid_result);
            t.sample_target = p.sample_relative_target;
            t.sample_fraction = static_cast<double>(s.counts.hits) / s.counts.trials;
            auto report = sampling::fixed(s.counts, s.confidence, t.sample_target);
            if (!report) {
                t.limit_failure = report.error();
                // A failure to form a central interval can leave marginal evidence intact.
                if (auto limits = sampling::clopper_pearson(s.counts, s.confidence))
                    t.limits = *limits;
                add(Stage::sample, Impact::output, Issue::precision, t.sample_state);
                return finish();
            }
            t.limits = report->marginal;
            t.central_endpoints = report->central;
            t.precision = report->precision;
            if (t.precision != Precision::met) {
                add(Stage::sample, Impact::output, Issue::precision, t.sample_state);
                return finish();
            }
            t.pc = report->fraction;
            t.adopted = s.external ? Code::external : Code::sample;
            resolve(Stage::sample);
        } else {
            unavailable(Stage::sample, t.sample_state);
        }
    }
    return finish();
}
std::string encode_reasons(std::span<const Reason> reasons) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << '[';
    for (std::size_t i = 0; i < reasons.size(); ++i) {
        const auto& r = reasons[i];
        if (i) out << ',';
        out << "{\"stage\":" << int(r.stage) << ",\"impact\":" << int(r.impact)
            << ",\"issue\":" << int(r.issue) << ",\"state\":" << int(r.state)
            << ",\"resolved_by\":";
        if (r.resolved_by)
            out << int(*r.resolved_by);
        else
            out << "null";
        out << '}';
    }
    out << ']';
    return out.str();
}
} // namespace conjkit::sequence
