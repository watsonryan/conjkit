/**
 * @file preparation.cpp
 * @brief Validate scientific inputs and prepare an immutable inventory before execution.
 * @author Watson
 */
#include <conjkit/study.hpp>
#include <conjkit/errors.hpp>
#include "prepared.hpp"
#include "operations.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace conjkit::study {
std::string_view Method::name() const noexcept {
    if (reference) return reference->name;
    const auto* entry = methods::describe(request.method);
    return entry ? entry->name : std::string_view{};
}

std::string_view Method::revision() const noexcept {
    if (reference) return reference->revision;
    const auto* entry = methods::describe(request.method);
    return entry ? entry->revision : std::string_view{};
}

std::optional<methods::Contract> Method::contract(methods::Source source) const noexcept {
    if (!detail::identified(*this)) return {};
    if (reference) return methods::unavailable(source);
    return methods::describe(request.method)->contract(source);
}

const StudySpec& PreparedStudy::spec() const noexcept {
    return data_->spec;
}
std::span<const Duty> PreparedStudy::duties() const noexcept {
    return data_->duties;
}
namespace {
using Id = std::uint64_t;      ///< Positive object identity.
using Key = std::pair<Id, Id>; ///< Canonical primary and secondary.

/// @brief Report the same failure through the result and the optional context.
/// @param[out] issue Destination owned by the caller.
/// @param reason First violated contract.
/// @param input Field or input group with static storage.
/// @param object Affected catalog object, if any.
/// @param epoch Relevant TAI epoch, if known.
/// @return The original typed error.
std::unexpected<Error> reject(PreparationIssue* issue, Error reason, std::string_view input,
                              std::optional<Id> object = {}, std::optional<Instant> epoch = {}) {
    if (issue) *issue = {reason, input, object, epoch};
    return std::unexpected(reason);
}

/// @brief Validate a supplied product's availability and disjoint uncertainty owners.
/// @param p Individual product, never repropagated.
/// @param c Campaign clocks, absent until the caller assembles the full study.
/// @param[out] issue Optional context for a rejected product.
/// @return A typed rejection for invalid provenance.
Result<void> admissible(const Product& p, const Campaign* c, PreparationIssue* issue) {
    if (!p->id) return reject(issue, Error::invalid_inventory, "id", p->id);
    if (!p->revision) return reject(issue, Error::invalid_inventory, "revision", p->id);
    if (p.object_id().empty()) return reject(issue, Error::invalid_inventory, "object_id", p->id);
    if (p->conditioning.find_first_not_of(" \r\n\t") == std::string::npos)
        return reject(issue, Error::invalid_inventory, "conditioning", p->id);
    if (p->source == digest::Hash{})
        return reject(issue, Error::invalid_inventory, "source", p->id);
    if (!p->trusted || p->canceled)
        return reject(issue, Error::unavailable_revision, p->canceled ? "canceled" : "trusted",
                      p->id, p->received);
    if (p->created > p->received || (c && p->received > c->cutoff))
        return reject(issue, Error::unavailable_revision, "received", p->id, p->received);
    if (const auto* native = std::get_if<trajectory::NativeProduct>(&p.input())) {
        if (native->created && *native->created != p->created)
            return reject(issue, Error::unavailable_revision, "native.created", p->id,
                          native->created);
    } else {
        const auto& oem = std::get<io::Oem>(p.input());
        if (c && c->offsets.empty()) return reject(issue, Error::invalid_input, "offsets", p->id);
        if (!oem.raw.empty() && digest::sha256(oem.raw) != p->source)
            return reject(issue, Error::invalid_inventory, "oem.raw", p->id);
        const auto& header = oem.header;
        if (c &&
            (!oem.raw.empty() || !header.originator.empty() || header.creation_date != io::Utc{})) {
            const auto created = io::resolve(header.creation_date, {c->offsets, c->offsets_end});
            if (!created || *created != p->created)
                return reject(issue, Error::unavailable_revision, "oem.creation_date", p->id,
                              created ? *created : p->created);
        }
    }
    std::set<std::string_view> owners;
    for (const auto* list : {&p->marginalized, &p->perturbed})
        for (const auto& id : *list)
            if (id.empty() || !owners.insert(id).second)
                return reject(issue, Error::duplicate_uncertainty,
                              list == &p->marginalized ? "marginalized" : "perturbed", p->id);
    return {};
}

/// @brief Check whether an OEM requires verification against the source bytes.
/// @param p Selected product.
/// @return True only for OEMs that retain the original input.
bool archived(const Product& p) {
    const auto* oem = std::get_if<io::Oem>(&p.input());
    return oem && !oem->raw.empty();
}

/// @brief Validate request domains and budgets independently of any numerical computation.
/// @param spec Requested study.
/// @return Static fault or permission to plan the work.
Result<void> validate(const StudySpec& spec) {
    const bool plane = std::holds_alternative<Plane>(spec.source);
    if (spec.methods.empty() || spec.methods.size() > spec.budget.max_requests)
        return std::unexpected(Error::invalid_options);
    if (spec.operation != Operation::compare && spec.operation != Operation::automatic)
        return std::unexpected(Error::invalid_options);
    if (detail::specialized(spec)) return detail::check_source(spec);
    if (spec.operation != Operation::compare) return std::unexpected(Error::wrong_input);
    bool full_window = false;
    for (const auto& method : spec.methods) {
        const auto& request = method.request;
        if (!detail::identified(method)) return std::unexpected(Error::invalid_input);
        if (method.reference) {
            if (method.required) return std::unexpected(Error::reference_only);
            continue;
        }
        const auto* entry = methods::describe(request.method);
        const auto contract =
            entry->contract(plane ? methods::Source::plane : methods::Source::campaign);
        if (!contract.supported) {
            if (method.required) return std::unexpected(Error::wrong_input);
            continue;
        }
        if (contract.quantity == Quantity::expected_inward_entries) {
            full_window |= method.required;
            if ((method.orbital && !pc::valid_policy(*method.orbital)) ||
                !rates::valid(method.integration) ||
                method.integration.probability != rates::Probability::count_only ||
                !std::holds_alternative<std::monostate>(request.options))
                return std::unexpected(Error::invalid_options);
        } else if (method.orbital || !methods::valid_plane_request(request) ||
                   (entry->options == methods::OptionKind::sampling && !spec.budget.max_trials)) {
            return std::unexpected(Error::invalid_options);
        }
    }
    if (!plane && !full_window) return std::unexpected(Error::wrong_input);
    return {};
}

/// @brief Bind exact archive qualifications as well as the normalized interpolation support.
/// @param c Catalog, evaluation horizon and information epoch.
/// @param s Named alternative with its actual history.
/// @param a Primary product.
/// @param b Secondary product.
/// @param support Pair ledger digest, zero for unavailable geometry.
/// @return Length-delimited dependency identity, independent of machine byte order.
digest::Hash dependencies(const Campaign& c, const Scenario& s, const Product& a, const Product& b,
                          const digest::Hash& support) {
    std::string bytes = "conjkit.study.duty.v1";
    const auto add = [&](std::string_view value) {
        bytes += std::to_string(value.size());
        bytes.push_back(':');
        bytes.append(value);
    };
    add(digest::hex(support));
    add(s.id);
    add(s.parent);
    add(std::to_string(unsigned(s.role)));
    add(digest::hex(s.maneuver_history));
    if (const auto& e = s.execution) {
        add("measured");
        add(std::to_string(e->object));
        add(std::to_string(e->command));
        add(std::to_string(e->epoch.tai_ns));
        add(std::to_string(e->created.tai_ns));
        add(std::to_string(e->received.tai_ns));
        add(std::to_string(e->expires.tai_ns));
        add(digest::hex(e->plan));
        add(digest::hex(e->measurement));
    }
    add(std::to_string(c.protected_id));
    add(std::to_string(c.cutoff.tai_ns));
    add(std::to_string(c.window.begin.tai_ns));
    add(std::to_string(c.window.end.tai_ns));
    add(std::to_string(unsigned(c.dependence)));
    for (const auto* p : {&a, &b}) {
        add(p->object_id());
        add(std::to_string(p->metadata().id));
        add(std::to_string(p->metadata().revision));
        add(digest::hex(p->metadata().source));
        add(p->metadata().conditioning);
        add(std::to_string(p->metadata().created.tai_ns));
        add(std::to_string(p->metadata().received.tai_ns));
        add(std::to_string(p->metadata().expires.tai_ns));
        for (const auto* list : {&p->metadata().marginalized, &p->metadata().perturbed}) {
            add(std::to_string(list->size()));
            for (const auto& item : *list)
                add(item);
        }
    }
    return digest::sha256(bytes);
}
} // namespace

Result<Product> Product::from_oem(ProductMetadata metadata, io::Oem oem, PreparationIssue* issue) {
    if (issue) *issue = {};
    Product p{std::move(metadata), std::move(oem)};
    if (auto ok = admissible(p, nullptr, issue); !ok) return error_of(ok);
    return p;
}

Result<Product> Product::from_native(ProductMetadata metadata, trajectory::NativeProduct native,
                                     PreparationIssue* issue) {
    if (issue) *issue = {};
    Product p{std::move(metadata), std::move(native)};
    if (auto ok = admissible(p, nullptr, issue); !ok) return error_of(ok);
    return p;
}

Result<Product> Product::rebind(ProductMetadata metadata, PreparationIssue* issue) const {
    if (const auto* oem = std::get_if<io::Oem>(&input_))
        return from_oem(std::move(metadata), *oem, issue);
    return from_native(std::move(metadata), std::get<trajectory::NativeProduct>(input_), issue);
}

Result<PreparedStudy> prepare(StudySpec spec, PreparationIssue* issue) {
    if (issue) *issue = {};
    const auto valid = validate(spec);
    if (!valid) return reject(issue, valid.error(), "methods");
    auto data = std::make_shared<PreparedStudy::Data>();
    data->spec = std::move(spec);
    if (const auto* p = std::get_if<Plane>(&data->spec.source)) {
        if (!(p->radius_m > 0.) || !std::isfinite(p->radius_m) || !pc::condition(p->moments, 0.))
            return reject(issue, Error::invalid_input, "plane");
        return PreparedStudy{std::move(data)};
    }
    if (detail::specialized(data->spec)) return PreparedStudy{std::move(data)};
    auto& c = std::get<Campaign>(data->spec.source);
    c.window.issue = nullptr;
    if (c.catalog.size() < 2 || c.scenarios.empty() || c.window.begin >= c.window.end ||
        c.window.max_spacing.count() <= 0 || !c.window.max_intervals ||
        c.window.expected_identity || !std::isfinite(c.screen_m) ||
        !(c.radius_m > 0. && c.screen_m >= c.radius_m) || !(c.refinement.tolerance_s > 0.) ||
        !std::isfinite(c.refinement.tolerance_s) ||
        c.refinement.max_depth > screen::max_refinement_depth || !c.refinement.max_nodes ||
        c.dependence < Dependence::unknown || c.dependence > Dependence::correlated ||
        (c.window.frame != io::Frame::gcrf && c.window.frame != io::Frame::eme2000))
        return reject(issue, Error::invalid_input, "campaign");

    std::map<Id, const Product*> baseline;
    std::set<std::string> names;
    for (const auto& p : c.catalog) {
        if (auto ok = admissible(p, &c, issue); !ok) return error_of(ok);
        if (!names.insert(p.object_id()).second || !baseline.emplace(p->id, &p).second)
            return reject(issue, Error::invalid_inventory, "catalog", p->id);
    }
    if (!baseline.contains(c.protected_id))
        return reject(issue, Error::invalid_inventory, "protected_id", c.protected_id);
    struct Overlay {
        const Scenario* scenario{};           ///< Resolved case.
        std::map<Id, const Product*> changed; ///< Effective sparse override by object.
        std::set<Key> pairs;                  ///< Required comparisons before any filtering.
    };
    std::map<std::string, Overlay> inventory;
    const auto& nominal = c.scenarios.front();
    if (nominal.execution || nominal.maneuver_history != digest::Hash{} ||
        c.workflow < Workflow::pre_execution || c.workflow > Workflow::historical_replay)
        return reject(issue, Error::invalid_lineage, "scenario");
    std::set<Id> flown;
    if (nominal.role != Role::nominal || !nominal.parent.empty() || !nominal.overlay.empty())
        return reject(issue, Error::invalid_lineage, "scenario");
    std::size_t planned = 0;
    for (const auto& s : c.scenarios) {
        if (s.id.empty() || inventory.contains(s.id))
            return reject(issue, Error::invalid_inventory, "scenario.id");
        auto& work = inventory[s.id];
        work.scenario = &s;
        if (&s == &nominal) continue;
        const auto parent = inventory.find(s.parent);
        if (parent == inventory.end() || s.parent == s.id || s.role <= Role::nominal ||
            s.role > Role::reconstruction || s.overlay.empty() ||
            s.maneuver_history == digest::Hash{} ||
            (s.role == Role::candidate ? parent->second.scenario->role != Role::nominal
                                       : parent->second.scenario->role != Role::candidate))
            return reject(issue, Error::invalid_lineage, "scenario");
        if ((s.role == Role::reconstruction) != s.execution.has_value())
            return reject(issue, Error::invalid_lineage, "scenario");
        if (const auto& e = s.execution) {
            const auto& plan = *parent->second.scenario;
            const auto planned_product = parent->second.changed.find(e->object);
            // Treat a partial execution as its actual subset, never as a copy of unflown changes.
            if (c.workflow == Workflow::pre_execution || !e->command || !e->trusted ||
                s.overlay.size() != 1 || s.overlay.front()->id != e->object ||
                planned_product == parent->second.changed.end() ||
                !flown.insert(e->object).second || e->plan != plan.maneuver_history ||
                e->measurement == digest::Hash{} || e->measurement == e->plan ||
                e->measurement == s.maneuver_history ||
                e->measurement == s.overlay.front()->source || s.maneuver_history == e->plan ||
                e->epoch < planned_product->second->metadata().received ||
                e->epoch > c.window.begin || e->epoch > e->created || e->created > e->received ||
                e->received > c.cutoff || e->expires <= c.cutoff ||
                e->received > s.overlay.front()->received ||
                e->created > s.overlay.front()->created ||
                s.overlay.front()->revision <= planned_product->second->metadata().revision ||
                s.overlay.front()->source == planned_product->second->metadata().source)
                return reject(issue, Error::invalid_lineage, "execution", e->object, e->epoch);
        } else {
            work.changed = parent->second.changed;
        }
        std::set<Id> seen;
        for (const auto& p : s.overlay) {
            if (auto ok = admissible(p, &c, issue); !ok) return error_of(ok);
            if (!seen.insert(p->id).second || !baseline.contains(p->id) ||
                baseline.at(p->id)->object_id() != p.object_id())
                return reject(issue, Error::invalid_inventory, "overlay", p->id);
            const auto* prior =
                work.changed.contains(p->id) ? work.changed.at(p->id) : baseline.at(p->id);
            if (p->revision <= prior->metadata().revision ||
                p->source == prior->metadata().source || p->created < prior->metadata().created ||
                p->received < prior->metadata().received)
                return reject(issue, Error::invalid_lineage, "overlay", p->id, p->received);
            work.changed[p->id] = &p;
        }
    }
    if (c.workflow == Workflow::post_execution && flown.empty())
        return reject(issue, Error::invalid_lineage, "scenario");
    if (c.required_executions) {
        const auto& roster = *c.required_executions;
        if (roster.cutoff != c.cutoff || roster.begin != c.window.begin ||
            roster.end != c.window.end || roster.protected_id != c.protected_id ||
            roster.cases.size() != inventory.size())
            return reject(issue, Error::inconsistent_inventory, "required_executions");
        std::set<std::string_view> cases;
        for (const auto& expected : roster.cases) {
            const auto item = inventory.find(expected.id);
            if (item == inventory.end() || !cases.insert(expected.id).second)
                return reject(issue, Error::inconsistent_inventory, "required_executions");
            const auto& actual = *item->second.scenario;
            if (actual.role != expected.role || actual.parent != expected.parent ||
                actual.maneuver_history != expected.maneuver_history)
                return reject(issue, Error::inconsistent_inventory, "required_executions");
            const auto& products = actual.role == Role::nominal ? baseline : item->second.changed;
            if (products.size() != expected.products.size())
                return reject(issue, Error::inconsistent_inventory, "required_executions");
            std::set<Id> seen;
            for (const auto& product : expected.products) {
                const auto entry = products.find(product.id);
                if (entry == products.end() || !seen.insert(product.id).second ||
                    entry->second->metadata().revision != product.revision ||
                    entry->second->metadata().source != product.source)
                    return reject(issue, Error::inconsistent_inventory, "required_executions",
                                  product.id);
            }
        }
    }
    // A parent's comparison roster must include every pair requested by its children.
    for (auto it = c.scenarios.rbegin(); it != c.scenarios.rend(); ++it) {
        auto& work = inventory.at(it->id);
        const auto add = [&](Id id) {
            for (const auto& [j, p] : baseline) {
                if (j == id) continue;
                const Key order = (id == c.protected_id || (j != c.protected_id && id < j))
                                      ? Key{id, j}
                                      : Key{j, id};
                if (work.pairs.insert(order).second && ++planned > c.max_pairs) return false;
            }
            return true;
        };
        if (it->role == Role::nominal) {
            if (!add(c.protected_id)) return reject(issue, Error::invalid_options, "max_pairs");
        } else {
            for (const auto& [id, p] : work.changed)
                if (!add(id)) return reject(issue, Error::invalid_options, "max_pairs");
            auto& parent = inventory.at(it->parent);
            for (auto key : work.pairs)
                if (parent.pairs.insert(key).second && ++planned > c.max_pairs)
                    return reject(issue, Error::invalid_options, "max_pairs");
        }
    }
    for (const auto& s : c.scenarios) {
        const auto& work = inventory.at(s.id);
        const auto resolve = [&](Id id) -> const Product& {
            return *(work.changed.contains(id) ? work.changed.at(id) : baseline.at(id));
        };
        for (const auto& [i, j] : work.pairs) {
            const auto& a = resolve(i);
            const auto& b = resolve(j);
            auto ledger = detail::pair_view(c, a, b);
            if (ledger) {
                for (const auto& track : ledger->tracks())
                    if (!track.verified)
                        return reject(issue, Error::invalid_inventory, "oem.raw", track.id);
            } else if (archived(a) || archived(b)) {
                // No normalized track exists to authenticate the submitted decoded fields.
                return reject(issue, Error::invalid_input, "oem.raw", archived(a) ? a->id : b->id);
            }
            const bool expired = a->expires <= c.cutoff || b->expires <= c.cutoff ||
                                 a->expires <= c.window.end || b->expires <= c.window.end;
            const auto status = expired  ? Status::outside_validity
                                : ledger ? Status::computed
                                         : Status::invalid_trajectory;
            data->duties.push_back(
                {s.id, s.parent, a.object_id(), b.object_id(), a->revision, b->revision,
                 dependencies(c, s, a, b, ledger ? ledger->identity() : digest::Hash{}),
                 c.window.begin, c.window.end});
            data->status.push_back(status);
            data->pairs.push_back({&a, &b, ledger ? ledger->identity() : digest::Hash{}});
        }
    }
    if (planned != data->duties.size())
        return reject(issue, Error::inconsistent_inventory, "duties");
    return PreparedStudy{std::move(data)};
}
} // namespace conjkit::study
