/**
 * @file write.cpp
 * @brief Encode a prepared study and adapt its result transaction to a v1 directory.
 * @author Watson
 */
#include "records.hpp"
#include "covariance_json.hpp"
#include "contracts.hpp"
#include "publication.hpp"

#include <algorithm>
#include <cstdio>

namespace conjkit::case_io {
using namespace json;
namespace st = study;

/// @brief Encode all supported budgets and the resolved method revision.
/// @param m Request with explicit typed options.
/// @return Canonical method descriptor.
std::string descriptor(const st::Method& m) {
    // A reference identity has no registered entry and no options.
    const auto* e = methods::describe(m.request.method);
    Object options;
    if (e && e->adapter == methods::Adapter::ephemeris) {
        const auto& i = m.integration;
        options = {{"max_step_s", number(i.max_step_s)},
                   {"max_nodes", integer(i.max_nodes)},
                   {"max_samples", integer(i.max_samples)},
                   {"transport", q(m.orbital ? "cara" : "sampled")},
                   {"orbital", flag(m.orbital.has_value())},
                   {"probability", q("count_only")},
                   {"relative_tolerance", number(i.relative_tolerance)},
                   {"absolute_tolerance", number(i.absolute_tolerance)},
                   {"max_refinements", integer(i.max_refinements)},
                   {"peak_iterations", integer(i.peak_iterations)},
                   {"surface_max_order", integer(i.surface.max_order)},
                   {"surface_relative_tolerance", number(i.surface.relative_tolerance)},
                   {"surface_absolute_tolerance", number(i.surface.absolute_tolerance)}};
        if (m.orbital) options["covariance_policy"] = q(policy_name(*m.orbital));
    } else if (auto sample = std::get_if<methods::SampleSettings>(&m.request.options)) {
        options = {{"seed", integer(sample->seed)},
                   {"trials", integer(sample->trials)},
                   {"confidence", number(sample->confidence)}};
    } else if (e && e->options == methods::OptionKind::principal) {
        const auto* typed = std::get_if<pc::PrincipalOptions>(&m.request.options);
        const auto o = typed ? *typed : pc::PrincipalOptions{};
        options = {{"mode", number(o.mode.cara())},
                   {"covariance_policy", q(policy_name(o.covariance_policy))},
                   {"minimum_variance_m2", number(o.minimum_variance_m2)},
                   {"adaptive_fallback", flag(o.adaptive_fallback)}};
    } else if (e && e->options == methods::OptionKind::elrod) {
        const auto* typed = std::get_if<pc::ElrodOptions>(&m.request.options);
        const auto o = typed ? *typed : pc::ElrodOptions{};
        options = {{"order", integer(o.order)},
                   {"max_order", integer(o.max_order)},
                   {"covariance_policy", q(policy_name(o.covariance_policy))},
                   {"minimum_variance_m2", number(o.minimum_variance_m2)}};
    } else if (e && e->options == methods::OptionKind::foster) {
        const auto* typed = std::get_if<methods::FosterSettings>(&m.request.options);
        const auto o = typed ? *typed : methods::FosterSettings{};
        options = {{"zero_miss",
                    q(o.zero_miss == pc::ZeroMiss::plane_axes ? "plane_axes" : "reject_square")},
                   {"max_refinements", integer(o.max_refinements)},
                   {"relative_tolerance", number(o.relative_tolerance)},
                   {"covariance_policy", q(policy_name(o.covariance_policy))},
                   {"minimum_variance_m2", number(o.minimum_variance_m2)}};
    }
    return obj({{"method", q(m.name())},
                {"revision", q(m.revision())},
                {"required", flag(m.required)},
                {"options", obj(options)}});
}

/// @brief Stable identity fields shared by geometry, claim and inventory records.
/// @param d Original frozen source obligation, absent for a standalone plane.
/// @return Tagged key fields.
Object identity(const st::Duty* d) {
    Object fields{{"kind", q(d ? "campaign" : "plane")},
                  {"scenario", q(d ? d->scenario : "")},
                  {"primary", q(d ? d->primary : "")},
                  {"secondary", q(d ? d->secondary : "")}};
    if (d) {
        fields["parent"] = q(d->parent);
        fields["primary_revision"] = integer(d->primary_revision);
        fields["secondary_revision"] = integer(d->secondary_revision);
        fields["pair_digest"] = q(digest::hex(d->identity));
        fields["begin_ns"] = integer(d->begin.tai_ns);
        fields["end_ns"] = integer(d->end.tai_ns);
    }
    return fields;
}
/// @brief Resolve a UTC date label in fixed ISO format.
/// @param d Calendar day.
/// @return Zero-padded date.
std::string date(std::chrono::year_month_day d) {
    auto pad = [](unsigned n) { return (n < 10 ? "0"s : ""s) + std::to_string(n); };
    return std::to_string(int(d.year())) + "-" + pad(unsigned(d.month())) + "-" +
           pad(unsigned(d.day()));
}

/// @brief Serialize preparation without dispatching the numerical executor.
/// @param c Frozen file identities.
/// @param prepared Fully validated native study.
/// @return Manifest with scientific identity distinct from configuration bytes.
Object manifest(const Case& c, const study::PreparedStudy& prepared) {
    const auto& spec = prepared.spec();
    List requests, duties;
    for (const auto& m : spec.methods)
        requests.push_back(descriptor(m));
    for (const auto& d : prepared.duties())
        duties.push_back(obj(identity(&d)));
    Object model{{"key_revision", q("conjkit-row-v2")},
                 {"requests", list(requests)},
                 {"duties", list(duties)},
                 {"max_trials", integer(spec.budget.max_trials)},
                 {"max_requests", integer(spec.budget.max_requests)},
                 {"decoder", q(io::decoder_revision)}};
    if (const auto* plane = std::get_if<st::Plane>(&spec.source)) {
        const auto& x = plane->moments;
        model["source"] = q("encounter_plane");
        model["radius_m"] = number(plane->radius_m);
        model["mean_m"] = list({number(x.mean_m[0]), number(x.mean_m[1])});
        model["covariance_m2"] = list(
            {list({number(x.xx_m2), number(x.xy_m2)}), list({number(x.xy_m2), number(x.yy_m2)})});
    } else {
        const auto& v = std::get<st::Campaign>(spec.source);
        model["source"] = q("supplied_ephemerides");
        for (const auto& m : spec.methods) {
            const auto* entry = methods::describe(m.request.method);
            if (entry && entry->is_disk() && m.request.minimum_variance_m2() > 0.) {
                model["comparison_scope"] = q("variance_floor");
                break;
            }
        }
        if (v.workflow != st::Workflow::pre_execution)
            model["workflow"] =
                q(v.workflow == st::Workflow::historical_replay ? "historical_replay"
                                                                : "post_execution");
        model["radius_m"] = number(v.radius_m);
        model["screen_m"] = number(v.screen_m);
        model["cutoff_ns"] = integer(v.cutoff.tai_ns);
        model["protected_id"] = integer(v.protected_id);
        model["frame"] = q(v.window.frame == io::Frame::gcrf ? "GCRF" : "EME2000");
        model["dependence"] =
            q(std::array{"unknown", "independent", "correlated"}.at(unsigned(v.dependence)));
        model["max_spacing_ns"] = integer(v.window.max_spacing.count());
        model["max_intervals"] = integer(v.window.max_intervals);
        model["max_pairs"] = integer(v.max_pairs);
        model["time_tolerance_s"] = number(v.refinement.tolerance_s);
        model["max_depth"] = integer(v.refinement.max_depth);
        model["max_nodes"] = integer(v.refinement.max_nodes);
        List clocks;
        for (const auto& [path, clock] : c.clocks) {
            const auto source = q(digest::hex(c.inputs.at(path)));
            if (clock.kind == "roster") model["roster_source"] = source;
            if (clock.kind == "catalog") model["catalog_source"] = source;
            if (clock.kind == "offsets") model["offset_source"] = source;
            clocks.push_back(obj({{"path", q(path)},
                                  {"kind", q(clock.kind)},
                                  {"source", source},
                                  {"created_ns", integer(clock.created.tai_ns)},
                                  {"received_ns", integer(clock.received.tai_ns)},
                                  {"expires_ns", integer(clock.expires.tai_ns)}}));
        }
        model["archive_clocks"] = list(clocks);
        List offsets, products, scenarios;
        for (const auto& t : v.offsets)
            offsets.push_back(
                obj({{"date", q(date(t.effective))}, {"offset", number(t.tai_minus_utc.count())}}));
        model["offsets"] = list(offsets);
        model["offsets_end"] = q(date(v.offsets_end));
        const auto add = [&](const st::Product& p, const std::string& name) {
            List residual, perturbed;
            for (const auto& item : p->marginalized)
                residual.push_back(q(item));
            for (const auto& item : p->perturbed)
                perturbed.push_back(q(item));
            products.push_back(obj(
                {{"scenario", q(name)},
                 {"marginalized", list(residual)},
                 {"perturbed", list(perturbed)},
                 {"position_error_m", p->error ? number(p->error->position_m) : "null"},
                 {"derivative_error_m",
                  p->error && p->error->derivative_m ? number(*p->error->derivative_m) : "null"},
                 {"id", integer(p->id)},
                 {"name", q(p.object_id())},
                 {"revision", integer(p->revision)},
                 {"source", q(digest::hex(p->source))},
                 {"created_ns", integer(p->created.tai_ns)},
                 {"received_ns", integer(p->received.tai_ns)},
                 {"expires_ns", integer(p->expires.tai_ns)},
                 {"conditioning", q(p->conditioning)}}));
        };
        for (const auto& product : v.catalog)
            add(product, v.scenarios.front().id);
        for (const auto& s : v.scenarios) {
            Object scenario{
                {"id", q(s.id)},
                {"parent", q(s.parent)},
                {"role", q(std::array{"nominal", "candidate", "dispersion", "reconstruction"}.at(
                             unsigned(s.role)))},
                {"history", q(digest::hex(s.maneuver_history))}};
            if (const auto& e = s.execution) {
                scenario["execution"] = obj({{"object_id", integer(e->object)},
                                             {"command_id", integer(e->command)},
                                             {"epoch_ns", integer(e->epoch.tai_ns)},
                                             {"created_ns", integer(e->created.tai_ns)},
                                             {"received_ns", integer(e->received.tai_ns)},
                                             {"expires_ns", integer(e->expires.tai_ns)},
                                             {"plan", q(digest::hex(e->plan))},
                                             {"measurement", q(digest::hex(e->measurement))}});
            }
            scenarios.push_back(obj(scenario));
            for (const auto& product : s.overlay)
                add(product, s.id);
        }
        model["products"] = list(products);
        model["scenarios"] = list(scenarios);
    }
    Object files;
    for (const auto& [path, sha] : c.inputs)
        files[path] = q(digest::hex(sha));
    return {{"schema", q("conjkit.run/v1")},
            {"version", q(CONJKIT_VERSION)},
            {"compiler", q(CONJKIT_COMPILER)},
            {"selector_revision", q(sequence::revision)},
            {"fp", q("round-to-nearest, contraction off")},
            {"yaml_sha256", q(digest::hex(c.yaml_digest))},
            {"inputs", obj(files)},
            {"resolved", obj(model)},
            {"configuration_sha256", q(configuration(parse(obj(model))))},
            {"estimator_calls", "0"},
            {"request_count", std::to_string(spec.methods.size())},
            {"pair_duties", std::to_string(duties.size())},
            {"policy_sha256", c.policy_json.empty() ? "null" : q(hash(c.policy_json))}};
}
/// @brief Serialize a single local observation and its independent brackets.
/// @param v Confirmed or unresolved visit.
/// @return Exact support in integer TAI nanoseconds.
std::string observation(const st::Visit& v) {
    return obj({{"begin_ns", integer(v.begin.tai_ns)},
                {"end_ns", integer(v.end.tai_ns)},
                {"confirmed", flag(v.confirmed)},
                {"inside_lo_ns", v.inside ? integer(v.inside->begin.tai_ns) : "null"},
                {"inside_hi_ns", v.inside ? integer(v.inside->end.tai_ns) : "null"},
                {"minimum_lo_ns", v.minimum ? integer(v.minimum->earliest().tai_ns) : "null"},
                {"minimum_hi_ns", v.minimum ? integer(v.minimum->latest().tai_ns) : "null"}});
}
/// @brief Serialize visit coverage and TCA brackets for one required pair.
/// @param g Confirmed or unresolved geometry.
/// @param duty Immutable source identity.
/// @return Structured one-sided time support.
std::string geometry(const st::Geometry& g, const st::Duty& duty) {
    auto fields = identity(&duty);
    fields["status"] = q(status(g.status));
    fields["associated"] = flag(g.associated);
    fields["introduced"] = std::to_string(g.introduced);
    fields["removed"] = std::to_string(g.removed);
    List visits;
    for (const auto& v : g.visits)
        visits.push_back(observation(v));
    fields["visits"] = list(visits);
    return obj(fields);
}

/// @brief Record a calculation, including explicit absence of an aggregate.
/// @param r Native method attempt.
/// @param p Frozen request and input set.
/// @param config Canonical scientific configuration digest.
/// @param scope Exact visit support or JSON null.
/// @return Complete row and identity.
Object outcome(const st::Row& r, const st::PreparedStudy& p, const std::string& config,
               const std::string& scope) {
    const auto& m = p.spec().methods.at(r.ordinal);
    auto f = identity(p.duties().empty() ? nullptr : &p.duties()[r.duty]);
    f["ordinal"] = std::to_string(r.ordinal);
    f["required"] = flag(m.required);
    f["method"] = q(m.name());
    f["revision"] = q(m.revision());
    f["visit"] = r.visit ? std::to_string(*r.visit) : "null";
    f["status"] = q(status(r.status()));
    const auto source = p.duties().empty() ? methods::Source::plane : methods::Source::campaign;
    const auto quantity = r.quantity();
    const auto measurement = r.measurement();
    f["quantity"] = q(wire::quantity(quantity));
    f["domain"] = q(wire::domain(m.contract(source)->domain));
    f["value"] =
        measurement ? std::visit([](auto v) { return number(v.value); }, *measurement) : "null";
    f["units"] = q(quantity == st::Quantity::expected_inward_entries ? "entries" : "dimensionless");
    f["intervals"] = std::to_string(r.intervals);
    f["missing"] = std::to_string(r.missing);
    f["adopted"] = "false";
    f["stage"] = q("comparison");
    f["visit_scope"] = scope;
    f["clearance"] = "false";
    f["evidence"] = q(!measurement                                        ? "unavailable"
                      : quantity == st::Quantity::expected_inward_entries ? "estimated_count"
                      : quantity == st::Quantity::upper_bound             ? "model_upper_bound"
                                                                          : "diagnostic_point");
    if (r.history) {
        if (r.history->orbital) f["covariance"] = orbital_json(*r.history);
        List cells;
        for (const auto& cell : r.history->segments) {
            Object part{{"begin_ns", integer(cell.begin.tai_ns)},
                        {"end_ns", integer(cell.end.tai_ns)},
                        {"status_code", std::to_string(unsigned(cell.status))},
                        {"screened", flag(cell.screened)}};
            const auto& mismatch = cell.covariance_mismatch;
            if (mismatch[0] || mismatch[1])
                part["covariance_mismatch"] = list({flag(mismatch[0]), flag(mismatch[1])});
            if (cell.history) {
                part["samples"] = integer(cell.history->samples.size());
                part["nodes"] = integer(cell.history->nodes);
                part["refinement_delta"] = number(cell.history->refinement_delta);
                part["count"] = number(cell.history->evidence.nc);
            } else
                part["count"] = "null";
            if (cell.fault) part["fault"] = std::to_string(unsigned(*cell.fault));
            cells.push_back(obj(part));
        }
        f["segments"] = list(cells);
        List transitions;
        for (const auto& t : r.history->transitions)
            transitions.push_back(obj({{"object", integer(t.object)},
                                       {"epoch_ns", integer(t.epoch.tai_ns)},
                                       {"status_code", std::to_string(unsigned(t.status))}}));
        f["transitions"] = list(transitions);
    }
    if (r.plane) {
        if (const auto* audit = r.plane->covariance_audit())
            f["covariance"] = covariance_json(*audit);
        const auto& result = r.plane->outcome;
        if (result) {
            if (const auto* sample = std::get_if<methods::Sample>(&*result)) {
                f["hits"] = integer(sample->counts.hits);
                f["trials"] = integer(sample->counts.trials);
                f["limits"] = list({number(sample->limits.lower), number(sample->limits.upper)});
            }
        } else {
            f["failure_family"] = std::to_string(result.error().index());
            std::visit(
                [&](const auto& fault) {
                    if constexpr (std::is_same_v<std::decay_t<decltype(fault)>,
                                                 methods::LimitFailure>) {
                        f["hits"] = integer(fault.counts.hits);
                        f["trials"] = integer(fault.counts.trials);
                        f["fault"] = std::to_string(unsigned(fault.cause));
                    } else
                        f["fault"] = std::to_string(unsigned(fault));
                },
                result.error());
        }
    }
    f["key"] = q(storage(parse(obj(f)), config, true));
    return f;
}

/// @brief Adapt the study output port to an immutable v1 directory.
class DirectoryWriter final : public st::ResultWriter {
  public:
    /// @brief Stage output beside the destination, on the same filesystem.
    /// @param c Original input manifest, paths and optional policy.
    /// @param prepared Immutable scientific input and inventory.
    /// @param dest New study directory.
    DirectoryWriter(const Case& c, const st::PreparedStudy& prepared, const Path& dest)
        : input_(c), prepared_(prepared), manifest_(manifest(c, prepared)),
          config_(text(parse(manifest_.at("configuration_sha256")))), tx_(dest), file_(tx_) {}

    /// @brief Write one result and retain only the scalar policy inputs and index.
    /// @param row Complete attempt including any interval histories.
    /// @param visit Exact visit support for a local calculation, otherwise null.
    /// @return True on success. I/O failures interrupt the transaction.
    bool stage(st::Row&& row, const st::Visit* visit) override {
        const auto scope = visit ? visit_scope(parse(observation(*visit))) : "null";
        auto fields = outcome(row, prepared_, config_, scope);
        const auto key = text(parse(fields.at("key")));
        file_.append(key, obj(fields));
        keys_.push_back(q(key));
        if (!input_.policy_json.empty()) {
            fields.erase("segments");
            fields.erase("transitions");
            diagnostics_.emplace(key, obj(fields));
        }
        return true;
    }

    /// @brief Publish the reconciled run and its checksum inventory.
    /// @param summary Accepted attempts and coverage counts.
    /// @param coverage Visits and unmatched pairs in inventory order.
    /// @param work Estimator and trial counts.
    /// @return False if the staged index and attempt count differ.
    bool commit(const st::StreamSummary& summary, std::vector<st::Geometry>&& coverage,
                const st::Workspace& work) override {
        if (summary.attempts != keys_.size()) return false;
        const auto* campaign = std::get_if<st::Campaign>(&prepared_.spec().source);
        const auto epoch = campaign ? std::optional{campaign->cutoff.tai_ns} : std::nullopt;
        const auto report =
            assessment(input_.policy_json, epoch, diagnostics_, parse(manifest_.at("resolved")));
        List visits;
        for (const auto& g : coverage)
            visits.push_back(geometry(g, prepared_.duties()[g.duty]));
        scientific_ = file_.finish();
        manifest_["scientific_sha256"] = q(scientific_);
        manifest_["estimator_calls"] = std::to_string(work.rate_calls + work.plane_calls);
        manifest_["trial_count"] = integer(work.trials);
        const auto attempts = std::to_string(summary.attempts);
        Object inventory{{"schema", q("conjkit.inventory/v1")},
                         {"keys", list(keys_)},
                         {"configuration_sha256", q(config_)},
                         {"mandatory", std::to_string(summary.expected)},
                         {"attempts", attempts}};
        Object status{{"complete", flag(summary.complete())},
                      {"incomplete", std::to_string(summary.incomplete)},
                      {"geometry", list(visits)},
                      {"attempts", attempts}};
        tx_.commit({{"manifest.json", obj(manifest_)},
                    {"inventory.json", obj(inventory)},
                    {"coverage.json", obj(status)},
                    {"assessment.json", report}});
        return true;
    }
    /// @brief Close the result stream and discard its staging directory.
    void rollback() noexcept override {
        file_.discard();
        tx_.rollback();
    }
    /// @return Digest of the canonical scientific records after publication.
    const std::string& scientific_digest() const noexcept { return scientific_; }

  private:
    const Case& input_;                 ///< Original input metadata.
    const st::PreparedStudy& prepared_; ///< Immutable native request.
    Object manifest_;                   ///< Versioned model and work counters.
    std::string config_;                ///< Scientific configuration digest.
    Publication tx_;                    ///< Staging directory.
    RowFile file_;                      ///< Serialized rows in execution order.
    List keys_;                         ///< Identifiers in execution order.
    Object diagnostics_;                ///< Policy inputs without interval histories.
    std::string scientific_;            ///< Canonical result digest.
};

/// @brief Run the same scientific inventory with either buffered or streamed delivery.
/// @param c Source records and policy.
/// @param p Immutable prepared inventory.
/// @param dest Previously unused result directory.
/// @param stream Release each completed history before evaluating the next method.
/// @return Reconciled counters and digest of the committed run.
Receipt run(const Case& c, const study::PreparedStudy& p, const json::Path& dest, bool stream) {
    DirectoryWriter writer(c, p, dest);
    st::Workspace work;
    st::StreamSummary summary;
    if (stream) {
        const auto result = st::execute_streaming(p, work, writer);
        if (!result) fail(Exit::output, "native transaction failed");
        summary = *result;
    } else {
        auto result = st::execute(p, work);
        if (!result || !result->reconciles(p)) fail(Exit::output, "native transaction failed");
        summary = {result->rows.size(), result->expected, result->incomplete};
        for (auto& r : result->rows) {
            const auto* visit =
                r.visit ? &result->geometry.at(r.duty).visits.at(*r.visit) : nullptr;
            if (!writer.stage(std::move(r), visit)) fail(Exit::output, "cannot stage row");
        }
        if (!writer.commit(summary, std::move(result->geometry), work))
            fail(Exit::output, "incomplete output");
    }

    return {summary, writer.scientific_digest()};
}
} // namespace conjkit::case_io
