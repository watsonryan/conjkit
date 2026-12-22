/**
 * @file evidence.cpp
 * @brief Validate independent numerical support without strengthening local diagnostics.
 * @author Watson
 */
#include <conjkit/evidence.hpp>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
namespace conjkit::evidence {
namespace {
/// @brief Validate support and method semantics before considering a strict join.
/// @param s Candidate domain.
/// @return True for a supported combination with a complete independent identity.
bool defined(const Scope& s) noexcept {
    using sequence::Support::all_time;
    using sequence::Support::interval;
    using sequence::Support::intervals;
    using enum sequence::Code;
    const auto& id = s.identity;
    if (!s.event || !s.scenario || s.run == digest::Hash{} || s.model == digest::Hash{} ||
        !id.primary || !id.secondary || id.primary == id.secondary || !id.primary_revision ||
        !id.secondary_revision || !std::isfinite(id.radius_m) || id.radius_m <= 0 ||
        id.provider <= sequence::Provider::unknown || id.provider > sequence::Provider::external ||
        id.domain == digest::Hash{} || id.options == digest::Hash{} ||
        id.transport == digest::Hash{} || id.dependence == digest::Hash{} ||
        id.assumptions == digest::Hash{} || id.provenance == digest::Hash{} || !s.origin ||
        !std::isfinite(s.offset_s))
        return false;
    const bool finite = s.support == interval || s.support == intervals;
    if (finite) {
        if (s.begin >= s.end || (s.support == intervals && s.pieces.empty()) ||
            (s.support == interval && s.pieces.size() > 1))
            return false;
        // Compare physical offsets before rounding. Disjoint subnanosecond pieces
        // can legitimately share one covering bracket.
        for (std::size_t i = 0; i < s.pieces.size(); ++i) {
            const auto& piece = s.pieces[i];
            const auto cover = sequence::covering(piece);
            if (!cover || piece.origin != *s.origin ||
                (i && piece.begin_s < s.pieces[i - 1].end_s) ||
                (!i && cover->earliest() != s.begin) ||
                (i + 1 == s.pieces.size() && cover->latest() != s.end))
                return false;
        }
    } else if (!s.pieces.empty() || s.begin != Instant{} || s.end != Instant{}) {
        return false;
    }
    if (s.method == sample || s.method == external) {
        const auto provider =
            s.method == external ? sequence::Provider::external : sequence::Provider::simulation;
        return s.quantity == Quantity::frequency && s.support == interval &&
               s.predicate == Predicate::overlap && id.provider == provider &&
               s.begin <= *s.origin && *s.origin <= s.end && s.design && s.design->trials &&
               (s.method == external ||
                (!s.pieces.empty() && s.pieces[0].begin_s <= 0. && s.pieces[0].end_s >= 0.)) &&
               s.design->confidence > 0 && s.design->confidence < 1 &&
               (s.method != external ||
                (s.design->radius_um && id.radius_m == double(s.design->radius_um) / 1.e6));
    }
    if (s.design) return false;
    if (s.method == independent_enclosure)
        return s.quantity == Quantity::probability && s.predicate == Predicate::overlap &&
               s.support == interval && id.provider == sequence::Provider::ephemeris &&
               s.offset_s == 0. &&
               (s.pieces.empty() ||
                (s.pieces.front().include_begin && s.pieces.front().include_end));
    if (s.quantity == Quantity::probability)
        return s.predicate == Predicate::plane && s.method == sequence::Code::plane &&
               s.support == sequence::Support::plane &&
               id.provider == sequence::Provider::encounter;
    if (s.quantity != Quantity::entries || s.predicate != Predicate::entry) return false;
    if (s.method == integrated || s.method == extended)
        return finite && !s.pieces.empty() &&
               (id.provider == sequence::Provider::kepler ||
                id.provider == sequence::Provider::ephemeris);
    if (id.provider != sequence::Provider::kepler) return false;
    if (s.method == reduced_plane) return s.support == sequence::Support::plane;
    return (s.method == reduced || s.method == reduced_full) && s.support == all_time;
}
/// @brief Enforce identity, provenance, validity and clock constraints.
/// @param s Frozen request.
/// @param r Submitted result.
/// @param now Information cutoff.
/// @return True if the record can describe this event.
bool current(const Scope& s, const Record& r, Instant now) noexcept {
    return r.version == schema && r.scope == s && defined(s) &&
           r.provenance == s.identity.provenance && r.received <= now && now < r.expires &&
           (!r.created || *r.created <= r.received) && (!r.calculated || *r.calculated <= now);
}
/// @brief Validate both the numerical quantity and the independent scope.
/// @param s Expected roster entry.
/// @param r Candidate record.
/// @param now Assessment time.
/// @return True for an applicable matching estimate of the requested quantity.
bool applicable(const Scope& s, const Record& r, Instant now) noexcept {
    if (!current(s, r, now) || r.status != Status::applicable || r.source == Source::reference ||
        std::ranges::any_of(r.reasons, [](const auto& reason) {
            return !reason.resolved_by || reason.impact == sequence::Impact::inputs ||
                   reason.issue == sequence::Issue::saturation;
        }))
        return false;
    const bool substitution =
        r.adopted == sequence::Code::plane_substitution &&
        (s.method == sequence::Code::reduced || s.method == sequence::Code::reduced_full ||
         s.method == sequence::Code::reduced_plane);
    if (r.adopted != sequence::Code::none && r.adopted != s.method && !substitution) return false;
    if (s.quantity == Quantity::frequency) {
        const auto* sample = std::get_if<Statistical>(&r.value);
        return sample && sample->counts.trials == s.design->trials &&
               sample->counts.hits <= sample->counts.trials &&
               sample->limits.confidence == s.design->confidence &&
               Probability::enclosure(sample->limits.lower, sample->limits.upper).has_value();
    }
    if (s.quantity == Quantity::entries) {
        const auto* count = std::get_if<Entries>(&r.value);
        return count && r.nc == count->expected && std::isfinite(count->expected) &&
               count->expected >= 0.;
    }
    if (s.method == sequence::Code::independent_enclosure) {
        // A selector trace cannot be relabeled as a separately supplied proof.
        const auto* enclosure = std::get_if<Enclosure>(&r.value);
        return enclosure && r.source == Source::independent &&
               (r.adopted == sequence::Code::none || r.adopted == s.method) &&
               (!r.requested || r.requested->scope == s) && r.attempts.empty() &&
               r.reasons.empty() && !r.nc && !r.interpretation && !r.entry_upper &&
               Probability::enclosure(enclosure->low, enclosure->high).has_value();
    }
    const auto* point = std::get_if<Point>(&r.value);
    return point && Probability::binary64(point->pc).has_value();
}
} // namespace

bool matches(const RequestedDomain& expected, const Record& r, Instant now) noexcept {
    return applicable(expected.scope, r, now);
}

Record from_trace(const Scope& expected, const sequence::Trace& t, Instant available,
                  Instant expires, digest::Hash provenance) {
    const auto* domain = t.domain();
    Scope actual = domain ? domain->scope : Scope{};
    if (!domain) actual.method = t.adopted;
    Record out{actual,       available,     expires,
               provenance,   Source::local, t.review ? Status::review : Status::applicable,
               Unavailable{}};
    out.requested = RequestedDomain{expected};
    out.reasons = t.reasons;
    out.adopted = t.adopted;
    using S = sequence::Stage;
    out.attempts = {{S::plane, t.plane_state, t.plane_attempted, t.plane_domain},
                    {S::reduction, t.reduction_state, t.reduction_attempted,
                     t.reduction ? t.reduction->domain : std::nullopt},
                    {S::integral, t.integral_state, t.integral_attempted,
                     t.integral ? t.integral->domain : std::nullopt},
                    {S::sample, t.sample_state, t.sample_attempted,
                     t.sample ? t.sample->domain : std::nullopt}};
    out.calculated = available;
    const auto producer = t.adopted == sequence::Code::plane_substitution && t.reduction
                              ? t.reduction->method
                              : t.adopted;
    if (!domain || !defined(actual) || actual.method != producer) out.status = Status::review;
    using enum sequence::Code;
    const rates::Evidence* count = nullptr;
    switch (t.adopted) {
    case upper:
    case scaled:
        if (t.pc) out.value = Proxy{*t.pc};
        break;
    case sample:
    case external:
        if (t.sample && t.limits) {
            out.scope.quantity = Quantity::frequency;
            out.value = Statistical{t.sample->counts, *t.limits};
            if (t.sample->external) {
                out.provenance = *t.sample->external;
                out.created = t.sample->created;
                out.received = t.sample->received.value_or(available);
                out.calculated.reset();
            }
        }
        break;
    case integrated:
    case extended:
        if (t.integral) count = &t.integral->estimate;
        break;
    case reduced:
    case reduced_full:
    case reduced_plane:
    case plane_substitution:
        if (t.reduction) count = &t.reduction->estimate;
        break;
    case plane:
        if (t.pc) out.value = Point{*t.pc};
        break;
    case independent_enclosure:
    case none:
        break;
    }
    if (count) {
        out.nc = count->nc;
        out.scope.quantity = Quantity::entries;
        out.scope.predicate = Predicate::entry;
        out.interpretation = count->interpretation;
        out.entry_upper = ModelUpper{count->pc_upper};
        out.value = Entries{count->nc, count->pc};
    }
    if (std::holds_alternative<Proxy>(out.value)) out.scope.quantity = Quantity::proxy;
    if (std::holds_alternative<Unavailable>(out.value)) {
        out.scope.quantity = Quantity::unavailable;
        out.status = Status::unavailable;
    }
    return out;
}
std::optional<Enclosure> bound(const Scope& s, const Record& r, Instant now) noexcept {
    const auto* x = std::get_if<Enclosure>(&r.value);
    if (!x || s.predicate != Predicate::overlap || s.quantity != Quantity::probability ||
        s.support != sequence::Support::interval || !applicable(s, r, now))
        return {};
    return *x;
}
Match post(const Scope& s, const Record& r, double limit, Instant now) noexcept {
    auto x = bound(s, r, now);
    if (!x || !(limit > 0 && limit <= 1)) return Match::unknown;
    return x->high <= limit ? Match::yes : x->low > limit ? Match::no : Match::unknown;
}
std::expected<assessment::Assessment, assessment::Error> assess(assessment::Evidence ctx,
                                                                const Scope& s, const Record& r,
                                                                assessment::Policy p,
                                                                Instant now) noexcept {
    ctx.pc.reset();
    if (auto x = bound(s, r, now))
        ctx.pc = *Probability::enclosure(x->low, x->high);
    else if (current(s, r, now) && r.status != Status::unavailable &&
             r.source != Source::reference) {
        if (auto point = std::get_if<Point>(&r.value)) {
            if (auto pc = Probability::binary64(point->pc)) ctx.pc = *pc;
        } else if (auto sample = std::get_if<Statistical>(&r.value);
                   sample && s.design && s.design->trials == sample->counts.trials &&
                   s.design->confidence == sample->limits.confidence &&
                   sample->counts.hits <= sample->counts.trials) {
            ctx.pc = *Probability::binary64(static_cast<double>(sample->counts.hits) /
                                            sample->counts.trials);
        }
    }
    return assessment::evaluate(ctx, p, now);
}
std::string encode(const Record& r) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::boolalpha << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto instant = [&](std::optional<Instant> t) {
        if (t)
            out << '"' << t->tai_ns << '"';
        else
            out << "null";
    };
    const auto number = [&](std::optional<double> v) {
        if (v && std::isfinite(*v))
            out << *v;
        else
            out << "null";
    };
    const auto domain = [&](const Scope& s) {
        const auto& id = s.identity;
        const auto finite =
            s.support == sequence::Support::interval || s.support == sequence::Support::intervals;
        const auto predicate = s.predicate == Predicate::entry   ? "entry"
                               : s.predicate == Predicate::plane ? "plane"
                                                                 : "overlap";
        const auto quantity = s.quantity == Quantity::entries       ? "expected_inward_entries"
                              : s.quantity == Quantity::frequency   ? "frequency"
                              : s.quantity == Quantity::probability ? "probability"
                              : s.quantity == Quantity::proxy       ? "proxy"
                                                                    : "unavailable";
        out << "{\"run\":\"" << digest::hex(s.run) << "\",\"event\":\"" << s.event
            << "\",\"scenario\":\"" << s.scenario << "\",\"method\":" << int(s.method)
            << ",\"model\":\"" << digest::hex(s.model) << "\",\"predicate\":\"" << predicate
            << "\",\"quantity\":\"" << quantity << "\",\"support\":" << int(s.support)
            << ",\"primary\":\"" << id.primary << "\",\"secondary\":\"" << id.secondary
            << "\",\"primary_revision\":\"" << id.primary_revision << "\",\"secondary_revision\":\""
            << id.secondary_revision << "\",\"provider\":" << int(id.provider) << ",\"domain\":\""
            << digest::hex(id.domain) << "\",\"dependence\":\"" << digest::hex(id.dependence)
            << "\",\"transport\":\"" << digest::hex(id.transport) << "\",\"options\":\""
            << digest::hex(id.options) << "\",\"assumptions\":\"" << digest::hex(id.assumptions)
            << "\",\"provenance\":\"" << digest::hex(id.provenance) << "\",\"radius_m\":";
        number(id.radius_m);
        out << ",\"origin_ns\":";
        instant(s.origin);
        out << ",\"offset_s\":";
        number(s.offset_s);
        if (finite)
            out << ",\"cover_ns\":[\"" << s.begin.tai_ns << "\",\"" << s.end.tai_ns << "\"]";
        if (s.design) {
            out << ",\"trials\":\"" << s.design->trials << "\",\"seed\":\"" << s.design->seed
                << "\",\"radius_um\":\"" << s.design->radius_um << "\",\"confidence\":";
            number(s.design->confidence);
        }
        out << ",\"pieces\":[";
        for (std::size_t i = 0; i < s.pieces.size(); ++i) {
            if (i) out << ',';
            const auto& piece = s.pieces[i];
            out << "{\"origin_ns\":\"" << piece.origin.tai_ns << "\",\"begin_s\":";
            number(piece.begin_s);
            out << ",\"end_s\":";
            number(piece.end_s);
            out << ",\"include_begin\":" << piece.include_begin
                << ",\"include_end\":" << piece.include_end << '}';
        }
        out << "]}";
    };
    out << "{\"version\":" << r.version << ",\"requested\":";
    if (r.requested)
        domain(r.requested->scope);
    else
        out << "null";
    out << ",\"actual\":";
    domain(r.scope);
    out << ",\"adopted\":" << int(r.adopted) << ",\"attempts\":[";
    for (std::size_t i = 0; i < r.attempts.size(); ++i) {
        const auto& a = r.attempts[i];
        if (i) out << ',';
        out << "{\"stage\":" << int(a.stage) << ",\"state\":" << int(a.state)
            << ",\"attempted\":" << a.attempted << ",\"actual\":";
        if (a.evaluated)
            domain(a.evaluated->scope);
        else
            out << "null";
        out << '}';
    }
    out << ']';
    out << ",\"source\":" << int(r.source) << ",\"status\":" << int(r.status)
        << ",\"provenance\":\"" << digest::hex(r.provenance) << "\",\"received_ns\":";
    instant(r.received);
    out << ",\"created_ns\":";
    instant(r.created);
    out << ",\"calculated_ns\":";
    instant(r.calculated);
    out << ",\"expires_ns\":";
    instant(r.expires);
    out << ",\"retrospective\":" << r.retrospective
        << ",\"reasons\":" << sequence::encode_reasons(r.reasons) << ",\"nc\":";
    number(r.nc);
    if (r.interpretation) out << ",\"interpretation\":" << int(*r.interpretation);
    if (r.entry_upper) {
        out << ",\"entry_model_upper\":";
        number(r.entry_upper->upper);
    }
    out << ",\"value_class\":" << r.value.index() << ",\"value\":";
    if (const auto* point = std::get_if<Point>(&r.value))
        number(point->pc);
    else if (const auto* bound = std::get_if<ModelUpper>(&r.value))
        number(bound->upper);
    else if (const auto* proxy = std::get_if<Proxy>(&r.value))
        number(proxy->value);
    else if (const auto* interval = std::get_if<Enclosure>(&r.value)) {
        out << '[';
        number(interval->low);
        out << ',';
        number(interval->high);
        out << ']';
    } else if (const auto* sample = std::get_if<Statistical>(&r.value)) {
        out << "{\"trials\":\"" << sample->counts.trials << "\",\"hits\":\"" << sample->counts.hits
            << "\",\"lower\":";
        number(sample->limits.lower);
        out << ",\"upper\":";
        number(sample->limits.upper);
        out << ",\"confidence\":";
        number(sample->limits.confidence);
        out << '}';
    } else if (const auto* entries = std::get_if<Entries>(&r.value)) {
        out << "{\"expected\":";
        number(entries->expected);
        out << ",\"conditional_pc\":";
        number(entries->conditional_pc);
        out << '}';
    } else
        out << "null";
    out << '}';
    return out.str();
}
} // namespace conjkit::evidence
