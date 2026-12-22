/**
 * @file records.cpp
 * @brief Verify saved geometry, immutable method results and evidence before reuse.
 * @author Watson
 */
#include "records.hpp"
#include "contracts.hpp"
#include "publication.hpp"

#include <algorithm>
#include <set>
#include <sstream>

namespace conjkit::case_io {
using namespace json;
namespace fs = std::filesystem;
namespace st = study;

/// @brief Spell process-independent scientific statuses.
/// @param value Typed result.
/// @return Stable JSON name.
std::string status(study::Status value) {
    static constexpr std::array names{"computed",
                                      "reference_only",
                                      "unsupported_method",
                                      "unsupported_dependence",
                                      "outside_validity",
                                      "invalid_trajectory",
                                      "missing_state",
                                      "missing_covariance",
                                      "invalid_transition",
                                      "unresolved_geometry",
                                      "unresolved_minimum",
                                      "rate_failure",
                                      "unavailable_plane",
                                      "calculation_failure",
                                      "missing_velocity_covariance"};
    return names.at(static_cast<unsigned>(value));
}

/// @brief Hash scientific roles and clocks independently of file locations.
/// @param model Canonical resolved configuration. Legacy archives retain their original keys.
/// @return SHA-256 excluding machine and case-relative paths for current studies.
std::string configuration(const Value& model) {
    if (!model.HasMember("key_revision")) return hash(dump(model));
    if (str(model, "key_revision") != "conjkit-row-v2")
        fail(Exit::input, "unknown storage key revision");
    Object canonical;
    for (const auto& item : model.GetObject()) {
        const auto key = text(item.name);
        if (key != "archive_clocks")
            canonical[key] = dump(item.value);
        else {
            List records;
            for (const auto& c : array(model, "archive_clocks")) {
                Object record;
                for (const auto& f : c.GetObject())
                    if (text(f.name) != "path") record[text(f.name)] = dump(f.value);
                records.push_back(obj(record));
            }
            std::sort(records.begin(), records.end());
            canonical[key] = list(records);
        }
    }
    return hash(obj(canonical));
}

/// @brief Produce an unambiguous comparison key without revision-dependent storage fields.
/// @param row Parsed row or reference.
/// @return Scenario and ordered object identities, request position, visit and quantity.
std::string logical(const Value& row) {
    if (!row.IsObject()) fail(Exit::input, "expected a result object");
    const auto visit = row.HasMember("visit") ? dump(row["visit"]) : "null";
    return list({q(str(row, "scenario")), q(str(row, "primary")), q(str(row, "secondary")),
                 std::to_string(index(row, "ordinal")), visit, q(str(row, "quantity"))});
}
/// @brief Preserve one exact bracket independently of source-local visit numbers.
/// @param v Serialized geometric observation.
/// @return Physical support and minimum, with explicit missing fields.
std::string visit_scope(const Value& v) {
    List fields;
    for (auto key : {"begin_ns", "end_ns", "confirmed", "inside_lo_ns", "inside_hi_ns",
                     "minimum_lo_ns", "minimum_hi_ns"})
        fields.push_back(dump(field(v, key)));
    return list(fields);
}

/// @brief Bind every numerical row to the exact input and computation contract.
/// @param row Parsed scientific row.
/// @param config Digest of resolved native settings.
/// @param current Use the explicit stage and exact physical visit support.
/// @return Unique storage key.
std::string storage(const Value& row, const std::string& config, bool current) {
    List fields{q(config),
                q(logical(row)),
                q(str(row, "method")),
                q(str(row, "revision")),
                q(str(row, "kind")),
                row.HasMember("pair_digest") ? q(str(row, "pair_digest")) : "null"};
    if (current) {
        fields.push_back(q(str(row, "stage")));
        fields.push_back(dump(field(row, "visit_scope")));
    }
    return hash(list(fields));
}

/// @brief Compute an order-independent scientific digest over the complete unique row inventory.
/// @param rows Sorted storage key to serialized row.
/// @return Scientific result SHA-256.
std::string scientific(const Object& rows) {
    return hash(obj(rows));
}

/// @brief Publish a diagnostic assessment with explicit comparison directions.
/// @param policy Original policy text.
/// @param epoch Absolute TAI instant when assessment was requested.
/// @param rows Immutable scientific results or their scalar fields.
/// @param model Resolved requests, physical radius and comparison convention.
/// @return Comparison records without unsupported negative decisions.
std::string assessment(const std::string& policy, std::optional<std::int64_t> epoch,
                       const Object& rows, const Value& model) {
    if (model.HasMember("comparison_scope") && str(model, "comparison_scope") != "variance_floor")
        fail(Exit::input, "unsupported comparison scope");
    Object result{{"status", q(policy.empty() ? "not_requested" : "diagnostic")},
                  {"clearance", "false"},
                  {"as_of_ns", epoch ? integer(*epoch) : "null"}};
    if (!policy.empty()) {
        const auto p = parse(policy);
        if (str(p, "schema") != "conjkit.policy/v1" || str(p, "mode") != "diagnostic" ||
            p.MemberCount() != 4)
            fail(Exit::usage, "unsupported assessment policy");
        std::set<std::string> directions;
        for (const auto& side : array(p, "directions"))
            directions.insert(text(side));
        if (array(p, "directions").Size() != 2 ||
            directions != std::set<std::string>{"planning", "post"})
            fail(Exit::usage, "invalid comparison directions");
        result["policy_sha256"] = q(hash(policy));
        result["policy_text"] = q(policy);
        std::map<digest::Hash, std::vector<st::DiskPoint>> circles;
        std::map<std::string, digest::Hash> groups;
        const auto requests = array(model, "requests");
        for (const auto& [key, value] : rows) {
            const auto r = parse(value);
            if (str(r, "quantity") != "plane_pc" || field(r, "value").IsNull()) continue;
            const auto method = methods::find(str(r, "method"), str(r, "revision"));
            if (!method) fail(Exit::input, "unrecognized comparison method");
            if (!methods::describe(*method)->is_disk()) continue;
            const auto ordinal = index(r, "ordinal");
            if (ordinal >= requests.Size()) fail(Exit::input, "invalid comparison ordinal");
            // Older archives compared every disk on the same visit, regardless of repair.
            double floor = 0.;
            if (model.HasMember("comparison_scope")) {
                const auto& options = field(requests[ordinal], "options");
                if (!options.IsObject()) fail(Exit::input, "invalid comparison settings");
                if (options.HasMember("minimum_variance_m2"))
                    floor = real(options["minimum_variance_m2"]);
                if (floor < 0.) fail(Exit::input, "negative variance floor");
            }
            if (r.HasMember("covariance")) {
                const auto& audit = field(r, "covariance");
                if (boolean(audit, "remediated")) {
                    floor = real(field(audit, "floor_m2"));
                    if (!(floor > 0.)) fail(Exit::input, "invalid applied variance floor");
                }
            }
            const auto id = digest::sha256(
                list({q(str(r, "scenario")), q(str(r, "primary")), q(str(r, "secondary")),
                      q(str(r, "pair_digest")), dump(field(r, "visit")),
                      r.HasMember("visit_scope") ? dump(r["visit_scope"]) : "null",
                      dump(field(model, "radius_m")), number(floor == 0. ? 0. : floor)}));
            circles[id].push_back({st::CollisionProbability{real(field(r, "value"))}, *method, id});
            groups[key] = id;
        }
        List evaluated;
        std::set<double> seen;
        if (array(p, "cuts").Empty()) fail(Exit::usage, "missing probability threshold");
        for (const auto& cut : array(p, "cuts")) {
            const auto t = real(cut);
            if (!(t > 0. && t <= 1.) || !seen.insert(t).second)
                fail(Exit::usage, "invalid probability threshold");
            std::set<digest::Hash> disagreements;
            for (const auto& [name, points] : circles) {
                auto outcome = st::assess(st::CollisionProbability{t}, points);
                if (!outcome) fail(Exit::input, "invalid point comparison");
                if (outcome->disagreement) disagreements.insert(name);
            }
            for (const auto& [key, value] : rows) {
                const auto r = parse(value);
                const bool disagree =
                    groups.contains(key) && disagreements.contains(groups.at(key));
                const bool point = str(r, "quantity") == "plane_pc" && !field(r, "value").IsNull();
                evaluated.push_back(
                    obj({{"key", q(key)},
                         {"cut", number(t)},
                         {"planning", q("unknown")},
                         {"post", q("unknown")},
                         {"point_at_or_above", point ? flag(real(field(r, "value")) >= t) : "null"},
                         {"review", "true"},
                         {"disagreement", flag(disagree)},
                         {"reason", q(disagree ? "disagreement"
                                      : point  ? "point_only"
                                               : "no_overlap_enclosure")}}));
            }
        }
        result["comparisons"] = list(evaluated);
    }
    return obj(result);
}

/// @brief Reconcile every saved history with its original window and aggregate.
/// @param row Validated row header and optional per-interval data.
/// @param count True for the supplied ephemeris integration.
void check_intervals(const Value& row, bool count) {
    const auto size = index(row, "intervals");
    const auto missing = index(row, "missing");
    const bool computed = str(row, "status") == "computed";
    if (!count || !row.HasMember("segments")) {
        if (size || missing || row.HasMember("segments") || row.HasMember("transitions") ||
            (count && computed))
            fail(Exit::input, "missing or unexpected interval support");
        return;
    }
    const auto segments = array(row, "segments");
    if (segments.Empty() || segments.Size() != size) fail(Exit::input, "incomplete segment roster");
    auto time = ns(row, "begin_ns");
    unsigned gaps = 0;
    double total = 0., lost = 0.;
    for (const auto& cell : segments) {
        const auto code = index(cell, "status_code");
        const auto& nc = field(cell, "count");
        if (time != ns(cell, "begin_ns") || time >= ns(cell, "end_ns") ||
            code > unsigned(ephemeris_pc::Status::unexpected_velocity_covariance) ||
            (code == unsigned(ephemeris_pc::Status::integrated)) != nc.IsNumber())
            fail(Exit::input, "incompatible segment");
        if (cell.HasMember("covariance_mismatch") ||
            code == unsigned(ephemeris_pc::Status::missing_velocity_covariance) ||
            code == unsigned(ephemeris_pc::Status::unexpected_velocity_covariance)) {
            const auto sides = array(cell, "covariance_mismatch");
            if (!nc.IsNull() || sides.Size() != 2 || !sides[0].IsBool() || !sides[1].IsBool() ||
                !(sides[0].GetBool() || sides[1].GetBool()))
                fail(Exit::input, "invalid covariance mismatch");
        }
        time = ns(cell, "end_ns");
        if (nc.IsNull()) {
            ++gaps;
            continue;
        }
        const auto increment = real(nc) - lost;
        if (real(nc) < 0.) fail(Exit::input, "negative segment count");
        const auto sum = total + increment;
        lost = (sum - total) - increment;
        total = sum;
    }
    bool transitions = true;
    for (const auto& jump : array(row, "transitions")) {
        const auto code = index(jump, "status_code");
        if (code > unsigned(trajectory::Continuity::gap)) fail(Exit::input, "unknown transition");
        transitions &= code == unsigned(trajectory::Continuity::compatible) ||
                       code == unsigned(trajectory::Continuity::verified);
    }
    if (time != ns(row, "end_ns") || gaps != missing || computed != (gaps == 0 && transitions) ||
        (computed && real(field(row, "value")) != total))
        fail(Exit::input, "inconsistent entry count or support");
}

/// @brief Reconstruct physical visit overlaps from saved time intervals, without a solver.
/// @param data Authenticated geometry and its observation order.
void check_visits(const Value& data) {
    std::optional<bool> has_support;
    std::map<std::tuple<std::string, std::string, std::string>, st::Geometry> previous;
    for (const auto& row : array(data, "geometry")) {
        const auto a = str(row, "primary"), b = str(row, "secondary"), name = str(row, "scenario");
        const auto parent = str(row, "parent");
        const auto begin = ns(row, "begin_ns"), end = ns(row, "end_ns");
        if (begin >= end || a == b || a.empty() || b.empty() || name.empty())
            fail(Exit::input, "invalid visit domain");
        st::Geometry g;
        if (str(row, "status") != "computed") g.status = st::Status::unresolved_geometry;
        for (const auto& v : array(row, "visits")) {
            const auto lo = ns(v, "begin_ns"), hi = ns(v, "end_ns");
            if (lo > hi || lo < begin || hi > end ||
                (!g.visits.empty() && lo < g.visits.back().begin.tai_ns))
                fail(Exit::input, "visit outside declared support");
            if (!field(v, "minimum_lo_ns").IsNull() || !field(v, "minimum_hi_ns").IsNull()) {
                const auto first = ns(v, "minimum_lo_ns"), last = ns(v, "minimum_hi_ns");
                if (first > last || first < begin || last > end || first > hi || last < lo)
                    fail(Exit::input, "inconsistent minimum bracket");
            }
            g.visits.push_back({Instant{lo}, Instant{hi}, boolean(v, "confirmed")});
            const bool present = v.HasMember("inside_lo_ns");
            if (present != v.HasMember("inside_hi_ns") || (has_support && *has_support != present))
                fail(Exit::input, "inconsistent contact support fields");
            has_support = present;
            auto& visit = g.visits.back();
            if (!present) {
                // Replay pre-support v1 archives by their original outer-bracket convention.
                // This temporary copy is used only to check the recorded counts.
                if (visit.confirmed) visit.inside = st::VisitSupport{visit.begin, visit.end};
            } else if (!field(v, "inside_lo_ns").IsNull() || !field(v, "inside_hi_ns").IsNull()) {
                const auto first = ns(v, "inside_lo_ns"), last = ns(v, "inside_hi_ns");
                if (!visit.confirmed || first < lo || last > hi || last < first)
                    fail(Exit::input, "invalid confirmed contact support");
                visit.inside = st::VisitSupport{Instant{first}, Instant{last}};
            }
        }
        if (!parent.empty()) {
            const auto earlier = previous.find({parent, a, b});
            if (earlier == previous.end()) fail(Exit::input, "missing parent for visit");
            st::associate(g, earlier->second);
        }
        if (g.removed != index(row, "removed") || g.introduced != index(row, "introduced") ||
            g.associated != boolean(row, "associated") ||
            !previous.emplace(std::tuple{name, a, b}, std::move(g)).second)
            fail(Exit::input, "inconsistent visit associations");
    }
}

/// @brief Validate the exact expected attempt domain from a frozen request and visit ledger.
/// @param saved Immutable run with checked bytes.
/// @param inventory Independently published roster.
void reconcile(const Saved& saved, const Value& inventory) {
    const auto& model = field(saved.manifest, "resolved");
    const auto methods = array(model, "requests");
    const auto duties = array(model, "duties");
    const auto geometry = array(saved.coverage, "geometry");
    const bool plane = str(model, "source") == "encounter_plane";
    if ((!plane && str(model, "source") != "supplied_ephemerides") ||
        methods.Size() != index(saved.manifest, "request_count") ||
        duties.Size() != index(saved.manifest, "pair_duties") || methods.Empty() ||
        duties.Size() != geometry.Size() || plane != duties.Empty())
        fail(Exit::input, "incomplete duty roster");
    check_visits(saved.coverage);
    std::size_t attempts = 0, required = 0, missing = 0;
    for (unsigned i = 0; i < (plane ? 1u : duties.Size()); ++i) {
        const auto& d = plane ? model : duties[i];
        if (!plane) {
            const auto& g = geometry[i];
            for (const auto* key : {"primary", "secondary", "scenario", "parent", "pair_digest",
                                    "primary_revision", "secondary_revision", "begin_ns", "end_ns"})
                if (str(g, key) != str(d, key)) fail(Exit::input, "geometry identity mismatch");
            if (str(g, "status") != "computed" ||
                (!str(d, "parent").empty() && !boolean(g, "associated")))
                ++missing;
        }
        for (unsigned j = 0; j < methods.Size(); ++j) {
            const auto& m = methods[j];
            const auto name = str(m, "method"), revision = str(m, "revision");
            const auto method = methods::find(name, revision);
            // A recorded reference identity has one unavailable attempt and no native entry.
            const bool reference = !method && catalog::find_reference(name, revision);
            if (!method && !reference) fail(Exit::input, "unknown recorded method revision");
            const auto source = plane ? methods::Source::plane : methods::Source::campaign;
            const auto contract = method ? methods::describe(*method)->contract(source)
                                         : methods::unavailable(source);
            const bool local = contract.local();
            const bool integral = contract.quantity == st::Quantity::expected_inward_entries;
            const auto count = local ? array(geometry[i], "visits").Size() : 1u;
            for (unsigned k = 0; k < count; ++k) {
                const auto expected = std::array{plane ? std::string{} : str(d, "scenario"),
                                                 plane ? std::string{} : str(d, "primary"),
                                                 plane ? std::string{} : str(d, "secondary")};
                const auto key = list({q(expected[0]), q(expected[1]), q(expected[2]),
                                       std::to_string(j), local ? std::to_string(k) : "null",
                                       q(wire::quantity(contract.quantity))});
                const auto found = saved.logical_rows.find(key);
                if (found == saved.logical_rows.end())
                    fail(Exit::input, "missing expected attempt " + key);
                const auto& row = found->second;
                if (model.HasMember("key_revision")) {
                    const auto expected_scope =
                        local ? visit_scope(array(geometry[i], "visits")[k]) : "null";
                    if (dump(field(row, "visit_scope")) != expected_scope)
                        fail(Exit::input, "substituted visit scope");
                }
                if (str(row, "method") != name || str(row, "revision") != revision ||
                    boolean(row, "required") != boolean(m, "required") ||
                    str(row, "domain") != wire::domain(contract.domain) ||
                    str(row, "stage") != "comparison" || boolean(row, "adopted") ||
                    boolean(row, "clearance") ||
                    str(row, "units") != (integral ? "entries" : "dimensionless") ||
                    str(row, "kind") != (plane ? "plane" : "campaign"))
                    fail(Exit::input, "method identity mismatch");
                if (!plane)
                    for (const auto* member : {"parent", "pair_digest", "primary_revision",
                                               "secondary_revision", "begin_ns", "end_ns"})
                        if (str(row, member) != str(d, member))
                            fail(Exit::input, "substituted source identity");
                const auto state = str(row, "status");
                bool recognized = false;
                for (unsigned code = 0; code <= unsigned(st::Status::missing_velocity_covariance);
                     ++code)
                    recognized |= state == status(static_cast<st::Status>(code));
                if (!recognized) fail(Exit::input, "unknown row status");
                const bool valid = state == "computed";
                if (valid && (real(field(row, "value")) < 0. ||
                              (!integral && real(field(row, "value")) > 1.)))
                    fail(Exit::input, "invalid quantity");
                const auto quality = !valid     ? "unavailable"
                                     : integral ? "estimated_count"
                                     : contract.quantity == st::Quantity::upper_bound
                                         ? "model_upper_bound"
                                         : "diagnostic_point";
                if (str(row, "evidence") != quality ||
                    (!contract.supported &&
                     state != (reference ? "reference_only" : "unsupported_method")))
                    fail(Exit::input, "inconsistent evidence");
                check_intervals(row, integral);
                if (valid != field(row, "value").IsNumber() ||
                    (!valid && !field(row, "value").IsNull()))
                    fail(Exit::input, "inconsistent result status");
                ++attempts;
                if (boolean(m, "required")) {
                    ++required;
                    if (!valid) ++missing;
                }
            }
        }
    }
    if (attempts != saved.rows.size() || index(inventory, "attempts") != attempts ||
        index(inventory, "mandatory") != required ||
        index(saved.coverage, "attempts") != attempts ||
        index(saved.coverage, "incomplete") != missing ||
        boolean(saved.coverage, "complete") != (missing == 0))
        fail(Exit::input, "inconsistent coverage");
}

/// @brief Check the complete frozen archive at both the original cutoff and the requested epoch.
/// @param manifest Saved source pins and resolved model.
/// @param epoch Original or replacement assessment time in TAI nanoseconds.
void check_archive(const Value& manifest, std::int64_t epoch) {
    const auto& model = field(manifest, "resolved");
    if (str(model, "source") != "supplied_ephemerides") fail(Exit::input, "invalid campaign clock");
    const auto cutoff = ns(model, "cutoff_ns");
    const auto sha = [](const std::string& hash) {
        return hash.size() == 64 && hash.find_first_not_of("0123456789abcdef") == std::string::npos;
    };
    Object pins;
    const auto& inputs = field(manifest, "inputs");
    if (!inputs.IsObject()) fail(Exit::input, "missing archive pins");
    for (const auto& item : inputs.GetObject()) {
        const auto path = text(item.name), source = text(item.value);
        if (path.empty() || !sha(source)) fail(Exit::input, "invalid archive pin");
        pins.emplace(path, source);
    }

    // Build the required roles from the scientific model, independently of the submitted clocks.
    struct Source {
        std::string kind;   ///< Exactly one role for a given raw source.
        std::size_t uses{}; ///< Maximum distinct pinned paths for this source.
        std::size_t seen{}; ///< Number of matching clock records.
        std::optional<std::array<std::int64_t, 3>>
            times{}; ///< Product clocks or first archive entry.
    };
    std::map<std::string, Source> required;
    const auto timestamps = [](const Value& item) {
        return std::array{ns(item, "created_ns"), ns(item, "received_ns"), ns(item, "expires_ns")};
    };
    const auto add = [&](const std::string& source, const std::string& kind,
                         const Value* product = nullptr) {
        if (!sha(source)) fail(Exit::input, "invalid archive source");
        auto& entry = required[source];
        if (entry.uses && entry.kind != kind) fail(Exit::input, "conflicting archive roles");
        entry.kind = kind;
        ++entry.uses;
        if (product) {
            const auto t = timestamps(*product);
            if (entry.times && entry.times != t)
                fail(Exit::input, "inconsistent archive product clocks");
            entry.times = t;
        }
    };
    add(str(model, "catalog_source"), "catalog");
    add(str(model, "offset_source"), "offsets");
    for (const auto& product : array(model, "products"))
        add(str(product, "source"), "product", &product);
    if (model.HasMember("roster_source")) add(str(model, "roster_source"), "roster");
    const auto mode = model.HasMember("workflow") ? str(model, "workflow") : "pre_execution";
    if (mode != "post_execution" && mode != "historical_replay" && mode != "pre_execution")
        fail(Exit::input, "unknown workflow");
    std::map<std::string, const Value*> scenarios;
    std::set<std::string> flown;
    for (const auto& scenario : array(model, "scenarios")) {
        const auto role = str(scenario, "role"), id = str(scenario, "id"),
                   parent = str(scenario, "parent");
        if (!scenarios.emplace(id, &scenario).second ||
            (role != "nominal" && (!scenarios.contains(parent) || parent == id ||
                                   str(*scenarios.at(parent), "role") !=
                                       (role == "candidate" ? "nominal" : "candidate"))) ||
            (role != "nominal" && role != "candidate" && role != "dispersion" &&
             role != "reconstruction") ||
            (role == "reconstruction") != scenario.HasMember("execution"))
            fail(Exit::input, "invalid scenario lineage");
        if (role != "nominal") add(str(scenario, "history"), "maneuver");
        if (role != "reconstruction") continue;
        const auto& e = field(scenario, "execution");
        const auto object = str(e, "object_id"), command = str(e, "command_id");
        const auto executed = ns(e, "epoch_ns");
        std::uint64_t number{};
        auto parse = std::from_chars(command.data(), command.data() + command.size(), number);
        if (mode == "pre_execution" || !flown.insert(object).second || !number ||
            parse.ec != std::errc{} || command != std::to_string(number) ||
            str(e, "plan") != str(*scenarios.at(parent), "history") ||
            array(model, "duties").Empty() || executed > ns(e, "created_ns") ||
            executed > ns(array(model, "duties")[0], "begin_ns"))
            fail(Exit::input, "invalid command lineage");
        add(str(e, "measurement"), "measurement", &e);
        bool planned = false, measured = false;
        for (const auto& p : array(model, "products")) {
            if (str(p, "scenario") == id) {
                if (measured || str(p, "id") != object ||
                    ns(p, "created_ns") < ns(e, "created_ns") ||
                    ns(p, "received_ns") < ns(e, "received_ns"))
                    fail(Exit::input, "invalid reconstruction");
                measured = true;
            }
            if (str(p, "scenario") == parent && str(p, "id") == object &&
                ns(p, "received_ns") <= executed)
                planned = true;
        }
        if (!planned || !measured) fail(Exit::input, "unlinked reconstruction");
    }
    if (mode == "post_execution" && flown.empty()) fail(Exit::input, "missing execution");
    for (const auto& item : array(model, "archive_clocks")) {
        const auto path = str(item, "path"), source = str(item, "source");
        const auto pin = pins.find(path);
        if (item.MemberCount() != 6 || pin == pins.end() || pin->second != source)
            fail(Exit::input, "unexpected or mismatched archive clock " + path);
        pins.erase(pin);
        const auto found = required.find(source);
        if (found == required.end() || found->second.kind != str(item, "kind"))
            fail(Exit::input, "invalid archive role " + path);
        auto& entry = found->second;
        const auto t = timestamps(item);
        if (++entry.seen > entry.uses || (entry.times && *entry.times != t))
            fail(Exit::input, "inconsistent archive clock " + path);
        entry.times = t;
        const auto [created, received, expires] = t;
        if (created > received || received > cutoff || received > epoch || cutoff >= expires ||
            epoch >= expires)
            fail(Exit::input, "archive unavailable at cutoff or assessment " + path);
    }
    for (const auto& [source, entry] : required)
        if (!entry.seen) fail(Exit::input, "missing archive clock " + source);
    // The original diagnostic policy is the sole unclocked input. A later reassessment can
    // attach a new policy without modifying the source roster or scientific identity.
    const auto& policy = field(manifest, "policy_sha256");
    if (policy.IsNull() ? !pins.empty()
                        : pins.size() != 1 || pins.begin()->second != text(policy) ||
                              required.contains(text(policy)))
        fail(Exit::input, "incomplete archive clock roster");
}

/// @brief Verify every payload before exposing any row to compare, verify, render or assess.
/// @param dir Run directory.
/// @return Checked result set.
Saved load(const Path& dir) {
    Saved result;
    if (fs::is_symlink(dir / "checksums.json")) fail(Exit::input, "symlink in run");
    const auto checks = parse(bytes(dir / "checksums.json"));
    if (!checks.IsObject() || checks.MemberCount() != 5)
        fail(Exit::input, "invalid checksum roster");
    for (const auto* name :
         {"manifest.json", "inventory.json", "coverage.json", "results.jsonl", "assessment.json"}) {
        if (fs::is_symlink(dir / name)) fail(Exit::input, "symlink in run");
        auto data = bytes(dir / name);
        if (hash(data) != str(checks, name)) fail(Exit::input, "checksum mismatch "s + name);
        result.files.emplace(name, std::move(data));
    }
    result.manifest = parse(result.files.at("manifest.json"));
    result.coverage = parse(result.files.at("coverage.json"));
    const auto inventory = parse(result.files.at("inventory.json"));
    const auto decision = parse(result.files.at("assessment.json"));
    const auto& timestamp = field(decision, "as_of_ns");
    const auto epoch = timestamp.IsNull() ? std::nullopt : std::optional{ns(decision, "as_of_ns")};
    const auto& model = field(result.manifest, "resolved");
    const bool plane = str(model, "source") == "encounter_plane";
    if (epoch.has_value() == plane) fail(Exit::input, "assessment clock mismatch");
    if (epoch)
        check_archive(result.manifest, *epoch);
    else if (model.HasMember("archive_clocks") || model.HasMember("catalog_source") ||
             model.HasMember("offset_source"))
        fail(Exit::input, "unexpected archive clocks for encounter plane");
    const auto config = str(result.manifest, "configuration_sha256");
    if (str(result.manifest, "schema") != "conjkit.run/v1" ||
        str(inventory, "schema") != "conjkit.inventory/v1" ||
        str(inventory, "configuration_sha256") != config || configuration(model) != config)
        fail(Exit::input, "invalid configuration identity");
    std::set<std::string> keys;
    for (const auto& k : array(inventory, "keys"))
        if (!keys.insert(text(k)).second) fail(Exit::input, "duplicate inventory key");
    std::istringstream input(result.files.at("results.jsonl"));
    for (std::string line; std::getline(input, line);) {
        auto r = parse(line);
        const auto key = str(r, "key");
        if (key != storage(r, config, model.HasMember("key_revision")) || !keys.erase(key) ||
            !result.rows.emplace(key, line).second)
            fail(Exit::input, "unexpected or duplicate result");
        const auto tag = logical(r);
        if (!result.logical_rows.emplace(tag, std::move(r)).second)
            fail(Exit::input, "duplicate logical key");
    }
    if (!keys.empty() || scientific(result.rows) != str(result.manifest, "scientific_sha256"))
        fail(Exit::input, "result inventory mismatch");
    reconcile(result, inventory);
    const auto policy =
        decision.HasMember("policy_text") ? str(decision, "policy_text") : std::string{};
    if ((policy.empty() && !field(result.manifest, "policy_sha256").IsNull()) ||
        (!policy.empty() && plane) ||
        parse(assessment(policy, epoch, result.rows, model)) != decision)
        fail(Exit::input, "inconsistent assessment");
    return result;
}

/// @brief Decode a saved fixed-width UTC calendar date for the archived leap table.
/// @param s ISO calendar date.
/// @return Valid Gregorian day.
std::chrono::year_month_day day(const std::string& s) {
    if (s.size() != 10 || s[4] != '-' || s[7] != '-') fail(Exit::input, "invalid offset day");
    auto part = [&](int i, int n) {
        unsigned v{};
        auto r = std::from_chars(s.data() + i, s.data() + i + n, v);
        if (r.ec != std::errc{} || r.ptr != s.data() + i + n) fail(Exit::input, "invalid date");
        return v;
    };
    auto ymd = std::chrono::year{int(part(0, 4))} / part(5, 2) / part(8, 2);
    if (!ymd.ok()) fail(Exit::input, "invalid date");
    return ymd;
}
/// @brief Assess only products that existed and remained valid at the new epoch.
/// @param saved Verified immutable study.
/// @param policy Explicit diagnostic policy.
/// @param asof UTC label in the case's pinned time system.
/// @param dest Previously unused output directory.
void reassess(Saved saved, const Path& policy, const std::string& asof, const Path& dest) {
    const auto& model = field(saved.manifest, "resolved");
    if (str(model, "source") != "supplied_ephemerides")
        fail(Exit::usage, "assessment requires a campaign clock");
    std::vector<io::Offset> offsets;
    for (const auto& row : array(model, "offsets")) {
        const auto& offset = field(row, "offset");
        if (!offset.IsInt()) fail(Exit::input, "invalid UTC offset");
        offsets.push_back({day(str(row, "date")), std::chrono::seconds{offset.GetInt()}});
    }
    io::OffsetTable table{offsets, day(str(model, "offsets_end"))};
    const auto t = io::parse_utc_label(asof, table);
    if (!t || asof.size() < 20 || asof[10] != 'T' || asof.back() != 'Z')
        fail(Exit::usage, "invalid UTC for the stored clock");
    const auto instant = io::resolve(*t, table);
    if (!instant) fail(Exit::usage, "epoch outside clock coverage");
    const auto n = instant->tai_ns;
    check_archive(saved.manifest, n);
    saved.files["assessment.json"] = assessment(bytes(policy), n, saved.rows, model);
    Publication(dest).commit(saved.files);
}

} // namespace conjkit::case_io
