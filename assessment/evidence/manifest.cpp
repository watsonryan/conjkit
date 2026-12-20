/**
 * @file manifest.cpp
 * @brief Encode versioned inventories and compare affected object and time intervals.
 * @author Watson
 */
#include <conjkit/manifest.hpp>
#include <algorithm>
#include <bit>
#include <map>
#include <tuple>

namespace conjkit::manifest {
namespace {
/// @brief Identifies the binary layout, independent of the host ABI.
constexpr std::string_view v1 = "conjkit-run-v1\n";
/// @brief Version two adds producer metadata, clocks and execution lineage.
constexpr std::string_view v2 = "conjkit-run-v2\n";
/// @brief Fixed additional width of a verified revision and its retirement tag.
constexpr std::size_t extra = 6 * 8 + 32 + 2;
/// @brief Serialized size of one input in bytes.
constexpr std::size_t width = 1 + 5 * 8 + 32;
/// @brief Number of distinct, required roles in version one.
constexpr unsigned count = static_cast<unsigned>(Kind::policy);
/// @brief Canonical order within an inventory.
/// @param x Artifact record.
/// @return Unambiguous family and stable key.
auto identity(const Input& x) {
    return std::pair{x.kind, x.key};
}
/// @brief Identify the precise offending source.
/// @param error Validation result.
/// @param row Selected revision.
/// @return Failure with archive keys.
std::unexpected<Issue> fault(Error error, const Input& row) {
    return std::unexpected(
        Issue{error, row.kind, row.subject, row.key, row.revision ? row.revision->id : 0});
}

/// @brief Check lineage by source kind, subject and revision ID.
/// @param rows Fully versioned inventory, ordered and structurally verified.
/// @return Success or the first invalid premise.
std::expected<void, Issue> lineage(const std::vector<Input>& rows) {
    using Id = std::tuple<Kind, std::uint64_t, std::uint64_t>;
    std::map<Id, const Input*> archive;
    for (const auto& x : rows) {
        const auto& r = *x.revision;
        if (r.role != Role::artifact &&
            (!x.subject ||
             x.kind != (r.role == Role::measurement ? Kind::maneuvers : Kind::ephemeris) ||
             !archive.emplace(Id{x.kind, x.subject, r.id}, &x).second))
            return fault(Error::invalid_lineage, x);
    }
    for (const auto& x : rows) {
        const auto& r = *x.revision;
        const auto linked = [&](Kind kind, std::uint64_t id, Role role) {
            const auto it = archive.find({kind, x.subject, id});
            return it != archive.end() && it->second->revision->role == role &&
                   it->second->revision->created <= r.created && it->second->received <= x.received;
        };
        if (r.role > Role::measurement || (r.role == Role::dispersion) != bool(r.trial) ||
            (r.role == Role::reconstruction) != bool(r.execution))
            return fault(Error::invalid_lineage, x);
        if (r.role == Role::candidate) {
            if (!linked(Kind::ephemeris, r.parent, Role::nominal))
                return fault(Error::invalid_lineage, x);
        } else if (r.role == Role::dispersion || r.role == Role::reconstruction) {
            if (!linked(Kind::ephemeris, r.parent, Role::candidate) ||
                (r.execution && !linked(Kind::maneuvers, r.execution, Role::measurement)))
                return fault(Error::invalid_lineage, x);
        } else if (r.parent) {
            return fault(Error::invalid_lineage, x);
        }
    }
    return {};
}

/// @brief Check record domains and project notices onto the observation cutoff.
/// @param run Any order of candidate inputs.
/// @param active Require current v2 inputs for a new calculation.
/// @return Sorted, unique records or the first structural fault.
std::expected<std::vector<Input>, Issue> inventory(const Run& run, bool active = false) {
    if (run.valid_until <= run.cutoff) return std::unexpected(Issue{Error::bad_record});
    auto rows = run.inputs;
    std::ranges::sort(rows, {}, identity);
    const bool versioned =
        active || std::ranges::any_of(rows, [](const Input& x) { return x.revision.has_value(); });
    unsigned covered = 0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        auto& x = rows[i];
        const auto k = static_cast<unsigned>(x.kind);
        if (!x.key || !k || k > count || x.through < x.from || x.hash == digest::Hash{})
            return fault(Error::bad_record, x);
        if (x.received > run.cutoff) return fault(Error::future, x);
        if (i && identity(rows[i - 1]) == identity(x)) return fault(Error::duplicate, x);
        if (versioned) {
            if (!x.revision || !x.revision->id || x.revision->producer == digest::Hash{})
                return fault(Error::missing_revision, x);
            auto& r = *x.revision;
            if (!r.trusted_receipt) return fault(Error::missing_receipt, x);
            if (r.created > run.cutoff) return fault(Error::future, x);
            if (r.created > x.received) return fault(Error::creation_after_receipt, x);
            if (r.retired && r.retired->received > run.cutoff) r.retired.reset();
            if (active && r.retired) return fault(Error::inactive, x);
        }
        covered |= 1u << (k - 1);
    }
    if (covered != (1u << count) - 1) return std::unexpected(Issue{Error::missing});
    if (versioned) {
        if (auto valid = lineage(rows); !valid) return std::unexpected(valid.error());
    }
    return rows;
}
/// @brief Append an unsigned word most significant byte first.
/// @param[out] output Mutable payload.
/// @param n Value to encode using eight octets.
void word(std::string& output, std::uint64_t n) {
    for (int i = 56; i >= 0; i -= 8)
        output.push_back(static_cast<char>((n >> i) & 255));
}
/// @brief Read eight octets after the caller verifies the full envelope size.
/// @param[in,out] bytes Unconsumed payload.
/// @return Decoded unsigned value.
std::uint64_t take(std::string_view& bytes) {
    std::uint64_t n = 0;
    for (unsigned char c : bytes.substr(0, 8))
        n = (n << 8) | c;
    bytes.remove_prefix(8);
    return n;
}
/// @brief Select dependencies overlapping a pair and prove full interval coverage for both IDs.
/// @param rows Checked, sorted artifact records.
/// @param event Ordered pair and closed TAI interval.
/// @return Canonical relevant records, empty when a family leaves a gap.
std::vector<Input> relevant(const std::vector<Input>& rows, Scope event) {
    const auto first = event.time.earliest(), last = event.time.latest();
    std::vector<Input> chosen;
    for (const auto& x : rows) {
        if ((!x.subject || x.subject == event.primary || x.subject == event.secondary) &&
            x.from <= last && x.through >= first)
            chosen.push_back(x);
    }
    for (auto id : {event.primary, event.secondary}) {
        std::array<std::vector<std::pair<Instant, Instant>>, count> ranges;
        for (const auto& x : chosen)
            if (!x.subject || x.subject == id)
                ranges[static_cast<unsigned>(x.kind) - 1].emplace_back(x.from, x.through);
        for (auto& group : ranges) {
            std::ranges::sort(group);
            auto next = first;
            bool full = false;
            for (auto [lo, hi] : group) {
                if (lo > next) break;
                if (hi >= last) {
                    full = true;
                    break;
                }
                if (hi >= next) next = {hi.tai_ns + 1};
            }
            if (!full) return {};
        }
    }
    return chosen;
}
} // namespace
std::expected<void, Issue> admit(const Run& run) {
    auto rows = inventory(run, true);
    if (!rows) return std::unexpected(rows.error());
    return {};
}
std::expected<std::string, Error> encode(const Run& run) {
    auto rows = inventory(run);
    if (!rows) return std::unexpected(rows.error().reason);
    std::string data(rows->front().revision ? v2 : v1);
    word(data, run.cutoff.tai_ns);
    word(data, run.valid_until.tai_ns);
    word(data, rows->size());
    for (const auto& x : *rows) {
        data.push_back(static_cast<char>(x.kind));
        word(data, x.key);
        word(data, x.subject);
        word(data, x.received.tai_ns);
        word(data, x.from.tai_ns);
        word(data, x.through.tai_ns);
        data.append(reinterpret_cast<const char*>(x.hash.data()), x.hash.size());
        if (x.revision) {
            const auto& r = *x.revision;
            word(data, r.id);
            word(data, r.created.tai_ns);
            data.append(reinterpret_cast<const char*>(r.producer.data()), r.producer.size());
            data.push_back(static_cast<char>(r.role));
            word(data, r.parent);
            word(data, r.trial);
            word(data, r.execution);
            data.push_back(!r.retired ? 0 : r.retired->superseded ? 2 : 1);
            word(data, r.retired ? r.retired->received.tai_ns : 0);
        }
    }
    const auto sum = digest::sha256(data);
    data.append(reinterpret_cast<const char*>(sum.data()), sum.size());
    return data;
}
std::expected<Run, Error> decode(std::string_view bytes) {
    const auto magic = bytes.starts_with(v2) ? v2 : v1;
    const auto stride = width + (magic == v2 ? extra : 0);
    if (!bytes.starts_with(magic) || bytes.size() < magic.size() + 24 + 32)
        return std::unexpected(Error::encoding);
    auto payload = bytes.substr(0, bytes.size() - 32);
    const auto sum = digest::sha256(payload);
    if (bytes.substr(payload.size()) !=
        std::string_view(reinterpret_cast<const char*>(sum.data()), 32))
        return std::unexpected(Error::checksum);
    payload.remove_prefix(magic.size());
    auto time = [&] { return Instant{std::bit_cast<std::int64_t>(take(payload))}; };
    Run run{time(), time(), {}};
    const auto size = take(payload);
    if (payload.size() % stride || size != payload.size() / stride)
        return std::unexpected(Error::encoding);
    run.inputs.reserve(size);
    while (!payload.empty()) {
        const auto kind = static_cast<Kind>(payload.front());
        payload.remove_prefix(1);
        Input x{kind, take(payload), take(payload), time(), time(), time(), {}};
        std::copy_n(payload.begin(), 32, x.hash.begin());
        payload.remove_prefix(32);
        if (magic == v2) {
            Revision r{take(payload), time(), {}, true};
            std::copy_n(payload.begin(), 32, r.producer.begin());
            payload.remove_prefix(32);
            r.role = static_cast<Role>(payload.front());
            payload.remove_prefix(1);
            r.parent = take(payload);
            r.trial = take(payload);
            r.execution = take(payload);
            const auto status = static_cast<unsigned char>(payload.front());
            payload.remove_prefix(1);
            const auto notice = time();
            if (status > 2 || (!status && notice.tai_ns) || (status && notice > run.cutoff))
                return std::unexpected(Error::encoding);
            if (status) r.retired = Retirement{notice, status == 2};
            x.revision = r;
        }
        if (!run.inputs.empty() && identity(x) <= identity(run.inputs.back()))
            return std::unexpected(Error::encoding);
        run.inputs.push_back(x);
    }
    if (auto checked = inventory(run); !checked) return std::unexpected(checked.error().reason);
    return run;
}
std::expected<Change, Error> check(const Run& previous, const Run& latest, Scope event,
                                   Instant now) {
    if (!event.primary || !event.secondary || event.primary == event.secondary)
        return std::unexpected(Error::bad_record);
    if (previous.cutoff > latest.cutoff || latest.cutoff > now)
        return std::unexpected(Error::order);
    auto a = inventory(previous), b = inventory(latest);
    if (!a || !b) return std::unexpected((!a ? a.error() : b.error()).reason);
    if (now >= previous.valid_until || now >= latest.valid_until) return Change::expired;
    auto before = relevant(*a, event), after = relevant(*b, event);
    if (before.empty() || after.empty()) return Change::missing_coverage;
    // An expired dependency cannot regain eligibility by comparing its snapshot to itself.
    for (const auto& x : after)
        if (x.revision && x.revision->retired) return Change::dependencies;
    return before == after ? Change::current : Change::dependencies;
}
} // namespace conjkit::manifest
