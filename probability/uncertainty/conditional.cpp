/**
 * @file conditional.cpp
 * @brief Check conditioning identities, reconcile the entire branch roster and combine moments.
 * @author Watson
 */
#include <conjkit/conditional.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string_view>

namespace conjkit::conditional {

std::expected<rates::Gaussian, uncertainty::Failure>
relative(const uncertainty::State& primary, const uncertainty::State& secondary,
         const uncertainty::Dependence& model) noexcept {
    if (primary.epoch != secondary.epoch) return std::unexpected(encounter::Error::epoch_mismatch);
    if (primary.frame != secondary.frame ||
        (primary.frame != encounter::Frame::gcrf && primary.frame != encounter::Frame::eme2000))
        return std::unexpected(encounter::Error::frame_mismatch);
    return uncertainty::relative(primary.distribution, secondary.distribution, model);
}

namespace {
/// @brief Reject missing identifiers, hidden control characters and ambiguous padding.
/// @param name Caller-supplied stable identifier.
/// @return Whether it can be compared exactly without normalization.
bool valid(std::string_view name) noexcept {
    return !name.empty() && name.front() != ' ' && name.back() != ' ' &&
           std::ranges::none_of(name, [](unsigned char c) { return c < 32 || c == 127; });
}

/// @brief Ensure every named uncertainty source has a single representation.
/// @param model Conditioning data for the design or one submitted branch.
/// @return Specific reason for refusing this assignment, if any.
std::optional<Error> check(const Ownership& model) {
    if (!valid(model.burn) || !valid(model.determination) || model.perturbed.empty() ||
        (model.dependence != Dependence::independent && model.dependence != Dependence::joint))
        return Error::invalid_ownership;
    std::set<std::string_view> seen;
    for (const auto* list : {&model.residual, &model.marginalized, &model.perturbed}) {
        for (const auto& component : *list) {
            if (!valid(component)) return Error::invalid_ownership;
            if (!seen.emplace(component).second) return Error::duplicate_ownership;
        }
    }
    return {};
}

/// @brief Merge a new value into a weighted mean without multiplying a large value by an integer.
/// @param prior Previous weighted average.
/// @param sample Next member's value.
/// @param prior_mass Exact positive mass already traversed, or zero.
/// @param mass Exact positive mass of this member, checked against the remaining denominator.
/// @return Convex combination using the smaller fraction to limit loss near one.
double merge(double prior, double sample, std::uint64_t prior_mass, std::uint64_t mass) noexcept {
    if (prior_mass == 0) return sample;
    const auto fraction =
        static_cast<double>(std::min(prior_mass, mass)) / static_cast<double>(prior_mass + mass);
    return mass <= prior_mass ? std::lerp(prior, sample, fraction)
                              : std::lerp(sample, prior, fraction);
}
} // namespace

std::expected<Estimate, Error> mix(const Design& design, std::span<const Case> cases) {
    const auto& event = design.event;
    if (!design.exhaustive || design.justification == digest::Hash{})
        return std::unexpected(Error::unjustified);
    if (!event.primary || !event.secondary || event.primary == event.secondary ||
        event.end < event.begin || !valid(event.plan) || event.definition == digest::Hash{})
        return std::unexpected(Error::event);
    if (const auto issue = check(event.ownership)) return std::unexpected(*issue);
    if (cases.empty() || cases.size() != design.roster.size())
        return std::unexpected(Error::inventory);
    std::map<std::string_view, const Case*> branches;
    std::uint64_t total = 0;
    for (const auto& member : design.roster) {
        if (!valid(member.id) || !branches.emplace(member.id, nullptr).second)
            return std::unexpected(Error::inventory);
        if (!member.mass || member.mass > design.denominator - total)
            return std::unexpected(Error::weights);
        if (!std::isfinite(member.offset_m) || !std::isfinite(member.variance_m2) ||
            member.variance_m2 < 0.)
            return std::unexpected(Error::moments);
        total += member.mass;
    }
    if (total != design.denominator) return std::unexpected(Error::weights);
    for (const auto& row : cases) {
        const auto found = branches.find(row.id);
        if (found == branches.end() || found->second) return std::unexpected(Error::inventory);
        found->second = &row;
        if (row.role != Role::conditional) return std::unexpected(Error::wrong_role);
        if (const auto issue = check(row.event.ownership)) return std::unexpected(*issue);
        if (row.event != event) return std::unexpected(Error::event);
        if (!row.pc) return std::unexpected(Error::unavailable);
        if (!(*row.pc >= 0. && *row.pc <= 1.)) return std::unexpected(Error::probability);
    }
    Estimate result{};
    // Center before evaluating the second moment. The mean of adjacent binary64
    // offsets can round to either endpoint, doubling their apparent variance.
    const auto origin = design.roster.front().offset_m;
    double centered_mean = 0.;
    total = 0;
    for (const auto& member : design.roster) {
        const auto& row = *branches.at(member.id);
        if (member.source == digest::Hash{} || row.source != member.source)
            return std::unexpected(Error::lineage);
        result.pc = merge(result.pc, *row.pc, total, member.mass);
        result.mean_m = merge(result.mean_m, member.offset_m, total, member.mass);
        const double centered = member.offset_m - origin;
        if (!std::isfinite(centered)) return std::unexpected(Error::numerical);
        centered_mean = merge(centered_mean, centered, total, member.mass);
        result.within_m2 = merge(result.within_m2, member.variance_m2, total, member.mass);
        total += member.mass;
    }
    total = 0;
    for (const auto& member : design.roster) {
        const double delta = (member.offset_m - origin) - centered_mean;
        const double square = delta * delta;
        if (!std::isfinite(square) || (delta != 0. && square == 0.))
            return std::unexpected(Error::numerical);
        result.between_m2 = merge(result.between_m2, square, total, member.mass);
        total += member.mass;
    }
    result.variance_m2 = result.within_m2 + result.between_m2;
    if (!std::isfinite(result.variance_m2) ||
        (result.pc == 0. &&
         std::ranges::any_of(cases, [](const auto& row) { return *row.pc > 0.; })) ||
        (result.pc == 1. &&
         std::ranges::any_of(cases, [](const auto& row) { return *row.pc < 1.; })))
        return std::unexpected(Error::numerical);
    return result;
}

} // namespace conjkit::conditional
