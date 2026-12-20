/**
 * @file trajectory_mc.cpp
 * @brief Screen coupled realizations and apply joint Gaussian errors on original state knots.
 * @author Watson
 */
#include <conjkit/trajectory_mc.hpp>
#include <conjkit/pair_screen.hpp>

#include <algorithm>
#include <cmath>

namespace conjkit::trajectory_mc {
namespace {
namespace tr = trajectory;

/// @brief Require support for the entire window, even if a hit is known on a shorter span.
/// @param pair Ordered tracks on a merged time grid.
/// @return True when every original stencil is available.
bool covered(const tr::Ledger& pair) {
    return std::ranges::all_of(pair.tracks(), [](const auto& track) {
        return std::ranges::all_of(track.arcs,
                                   [](const auto& a) { return a.status == tr::Status::available; });
    });
}

/// @brief Keep the original knots without duplicating stencils split by the other object's grid.
/// @param track Covered continuous nominal path.
/// @param modes Both sets of loadings, cropped in place to the required source stencils.
/// @param role Zero for primary, one for secondary.
/// @return A single continuous native product or the reason sampling cannot proceed.
std::expected<tr::NativeProduct, Error> prepare(const tr::Track& track, std::vector<Mode>& modes,
                                                std::size_t role) {
    tr::NativeProduct body;
    body.object_id = track.object_id;
    auto& segment = body.segments.emplace_back();
    const auto& first = track.arcs.front();
    segment.profile = first.profile;
    segment.frame = first.frame;
    segment.samples.push_back({first.state.begin, first.state.samples[0]});
    for (const auto& arc : track.arcs) {
        if (arc.segment != first.segment || arc.profile != first.profile)
            return std::unexpected(Error::invalid_factors);
        if (arc.state.end == segment.samples.back().epoch) continue;
        if (arc.state.begin != segment.samples.back().epoch)
            return std::unexpected(Error::incomplete_coverage);
        segment.samples.push_back({arc.state.end, arc.state.samples[1]});
    }
    for (auto& mode : modes) {
        auto& rows = mode[role];
        for (std::size_t j = 0; j < rows.size(); ++j) {
            const auto& s = rows[j].state;
            if (j && rows[j].epoch <= rows[j - 1].epoch)
                return std::unexpected(Error::invalid_factors);
            for (unsigned k = 0; k < 3; ++k)
                if (!std::isfinite(s.position_m[k]) || !std::isfinite(s.velocity_mps[k]) ||
                    (segment.profile == tr::Profile::linear && s.velocity_mps[k] != 0.))
                    return std::unexpected(Error::invalid_factors);
        }
        rows.erase(rows.begin(), std::ranges::lower_bound(rows, segment.samples.front().epoch, {},
                                                          &tr::NativeSample::epoch));
        rows.erase(std::ranges::upper_bound(rows, segment.samples.back().epoch, {},
                                            &tr::NativeSample::epoch),
                   rows.end());
        if (!std::ranges::equal(rows, segment.samples, {}, &tr::NativeSample::epoch,
                                &tr::NativeSample::epoch))
            return std::unexpected(Error::invalid_factors);
    }
    return body;
}

/// @brief Apply one column coefficient to every epoch and both objects before interpolation.
/// @param bodies Owned copies of the nominal products.
/// @param modes Joint factor columns in chronological order.
/// @param z Entire vector for one trial.
/// @return False on overflow or unrepresentable nonzero displacement.
bool perturb(std::array<tr::NativeProduct, 2>& bodies, std::span<const Mode> modes,
             std::span<const double> z) {
    for (std::size_t role = 0; role < bodies.size(); ++role) {
        auto& rows = bodies[role].segments.front().samples;
        for (std::size_t j = 0; j < rows.size(); ++j) {
            for (auto member : {&CartesianState::position_m, &CartesianState::velocity_mps}) {
                auto& value = rows[j].state.*member;
                Vec3 offset{};
                for (std::size_t m = 0; m < modes.size(); ++m) {
                    const auto& column = modes[m][role][j].state.*member;
                    for (unsigned k = 0; k < 3; ++k)
                        offset[k] = std::fma(column[k], z[m], offset[k]);
                }
                for (unsigned k = 0; k < 3; ++k) {
                    const double updated = value[k] + offset[k];
                    if (!std::isfinite(updated) || (offset[k] != 0. && updated == value[k]))
                        return false;
                    value[k] = updated;
                }
            }
        }
    }
    return true;
}
} // namespace

std::expected<Source, Error> gaussian(const trajectory::Ledger& nominal, std::vector<Mode> modes) {
    if (nominal.tracks().size() != 2 || modes.empty())
        return std::unexpected(Error::invalid_factors);
    if (!covered(nominal)) return std::unexpected(Error::incomplete_coverage);
    std::array<tr::NativeProduct, 2> base;
    std::array<std::uint64_t, 2> ids;
    for (std::size_t role = 0; role < 2; ++role) {
        auto body = prepare(nominal.tracks()[role], modes, role);
        if (!body) return std::unexpected(body.error());
        base[role] = std::move(*body);
        ids[role] = nominal.tracks()[role].id;
    }
    auto request = nominal.request();
    request.expected_identity.reset();
    request.issue = nullptr;
    const auto bounds = digest::sha256("joint-gaussian-interpolant/v1");
    return [base = std::move(base), modes = std::move(modes), ids, request,
            bounds](const Draw& draw) -> std::expected<tr::Ledger, Error> {
        if (draw.normal.size() != modes.size()) return std::unexpected(Error::incompatible_draw);
        auto bodies = base;
        if (!perturb(bodies, modes, draw.normal)) return std::unexpected(Error::source_failure);
        const std::array sources{
            tr::NativeSource{bodies[0], ids[0], 1, {}, MotionBounds{0., 0.}, bounds},
            tr::NativeSource{bodies[1], ids[1], 1, {}, MotionBounds{0., 0.}, bounds}};
        auto ledger = tr::normalize(sources, request);
        if (!ledger) return std::unexpected(Error::source_failure);
        return std::move(*ledger);
    };
}

std::expected<Result, Error> run(const Plan& plan, const Source& source) {
    const double radius = plan.combined.meters;
    if (!source || !plan.trials || plan.trials > sampling::max_shard_trials ||
        plan.modes > UINT32_MAX || !(radius > 0. && std::isfinite(radius)) ||
        (plan.relative_precision && !plan.iid) ||
        (plan.iid && !sampling::fixed({1, 0}, plan.confidence, plan.relative_precision)))
        return std::unexpected(Error::invalid_plan);
    Result report;
    report.outcomes.reserve(plan.trials);
    pair_screen::Request request{};
    request.sphere.radius_m = radius;
    const auto classify = [&](const Draw& draw) -> std::expected<bool, Error> {
        auto pair = source(draw);
        if (!pair) return std::unexpected(pair.error());
        if (pair->tracks().size() != 2) return std::unexpected(Error::incompatible_draw);
        const auto& r = pair->request();
        const std::array current{pair->tracks()[0].id, pair->tracks()[1].id};
        if (!report.window) {
            report.window = *TcaWindow::between(r.begin, r.end);
            report.frame = r.frame;
            report.ids = current;
        }
        if (report.ids != current || report.frame != r.frame ||
            report.window->earliest() != r.begin || report.window->latest() != r.end)
            return std::unexpected(Error::incompatible_draw);
        if (!covered(*pair)) return std::unexpected(Error::incomplete_coverage);
        const auto result = pair_screen::evaluate(*pair, request);
        if (!result || result->decision == pair_screen::Decision::indeterminate)
            return std::unexpected(Error::unresolved_contact);
        return result->decision == pair_screen::Decision::inside;
    };
    std::vector<double> z(plan.modes);
    for (std::uint64_t i = 0; i < plan.trials; ++i) {
        for (std::size_t j = 0; j < z.size(); j += 2) {
            const auto [a, b] =
                sampling::normal_pair(plan.seed, i, static_cast<std::uint32_t>(j / 2 + 1));
            z[j] = a;
            if (j + 1 < z.size()) z[j + 1] = b;
        }
        const auto outcome = classify({i, z});
        report.outcomes.push_back(outcome);
        if (outcome)
            report.hits += *outcome;
        else if (!report.reason)
            report.reason = outcome.error();
    }
    if (report.reason) return report;
    if (plan.iid) {
        const auto stats =
            sampling::fixed({plan.trials, report.hits}, plan.confidence, plan.relative_precision);
        if (!stats) {
            report.reason = Error::statistics_failure;
            return report;
        }
        report.statistics = *stats;
    }
    report.fraction = static_cast<double>(report.hits) / plan.trials;
    return report;
}

std::expected<Refinement, Error> refine(const Plan& plan, const Source& baseline,
                                        const Source& refined) {
    if (!refined) return std::unexpected(Error::invalid_plan);
    Refinement report{};
    auto a = run(plan, baseline);
    if (!a) return std::unexpected(a.error());
    auto b = run(plan, refined);
    if (!b) return std::unexpected(b.error());
    if (a->window && b->window &&
        (a->ids != b->ids || a->frame != b->frame ||
         a->window->earliest() != b->window->earliest() ||
         a->window->latest() != b->window->latest()))
        return std::unexpected(Error::incompatible_draw);
    if (a->fraction && b->fraction) {
        report.delta = *b->fraction - *a->fraction;
        std::uint64_t changes = 0;
        for (std::size_t i = 0; i < a->outcomes.size(); ++i)
            changes += a->outcomes[i] != b->outcomes[i];
        report.changed = changes;
        if (plan.iid) {
            auto stats = sampling::fixed({plan.trials, changes}, plan.confidence);
            if (!stats) return std::unexpected(Error::statistics_failure);
            report.disagreement = *stats;
        }
    }
    report.baseline = std::move(*a);
    report.refined = std::move(*b);
    return report;
}
} // namespace conjkit::trajectory_mc
