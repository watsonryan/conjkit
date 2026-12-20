/**
 * @file bfmc.cpp
 * @brief Verify exact archive bytes and reduce contiguous external trials in bounded storage.
 * @author Watson
 */
#include <conjkit/bfmc.hpp>

#include <charconv>
#include <cmath>
#include <system_error>

namespace conjkit::bfmc {
namespace {
/// @brief Borrowed slice of the pinned input.
using View = std::string_view;
/// @brief Canonical column order with explicit SI subunits.
constexpr View columns = "index,duration_ns,closest_tai_ns,minimum_um,hit";

/**
 * @brief Check event and replay parameters independently of the document.
 * @param q Caller-provided archive controls and study scope.
 * @return True for a valid study excluding work limits and cutoff.
 */
bool valid(const Request& q) noexcept {
    const auto& s = q.scope;
    return s.primary && s.secondary && s.primary != s.secondary && s.event &&
           s.manifest != digest::Hash{} && q.product != digest::Hash{} && s.start < s.stop &&
           s.start <= s.tca && s.tca <= s.stop && s.radius_um && s.trials &&
           std::isnormal(q.confidence) && q.confidence > 0 && q.confidence < 1;
}

/**
 * @brief Decode canonical decimal integers without whitespace, signs on unsigned fields or padding.
 * @tparam T Signed or unsigned integer destination.
 * @param token Entire field in its declared units.
 * @param[out] value Parsed integer on success.
 * @return True when every byte belongs to a representable canonical integer.
 */
template <class T> bool number(View token, T& value) noexcept {
    if (token.empty() || token.size() > 20 || (token.size() > 1 && token.front() == '0') ||
        token.starts_with("-0"))
        return false;
    const auto end = token.data() + token.size();
    auto [ptr, ec] = std::from_chars(token.data(), end, value);
    return ec == std::errc{} && ptr == end;
}

/// @brief Single pass over fixed-order ASCII lines with sticky first-error tracking.
struct Reader {
    View rest;                        ///< Remaining product bytes.
    std::uint64_t line{};             ///< Current line number, starting at zero before the header.
    std::optional<Failure> failure{}; ///< Earliest grammar or metadata error.

    /// @brief Preserve the first failure at the current line.
    /// @param code Rejection category.
    void fail(Error code) noexcept {
        if (!failure) failure = Failure{code, line};
    }

    /// @brief Consume one bounded LF-terminated line.
    /// @return Line content without LF or an empty slice after failure.
    View next() noexcept {
        if (failure) return {};
        ++line;
        auto n = rest.substr(0, 129).find('\n');
        if (n == View::npos || !n) {
            fail(Error::format);
            return {};
        }
        auto row = rest.substr(0, n);
        rest.remove_prefix(n + 1);
        return row;
    }

    /// @brief Check a literal header line.
    /// @param text Required line content without LF.
    void literal(View text) noexcept {
        if (next() != text) fail(Error::format);
    }

    /// @brief Read one named metadata assignment.
    /// @param prefix Required field name including equals sign.
    /// @return Numeric or digest token without its key.
    View field(View prefix) noexcept {
        auto row = next();
        if (!row.starts_with(prefix)) {
            fail(Error::format);
            return {};
        }
        return row.substr(prefix.size());
    }

    /// @brief Require a canonical integer equal to the pinned value.
    /// @tparam T Integer type of the expected parameter.
    /// @param prefix Metadata name including equals sign.
    /// @param expected Caller value in the field's declared units.
    template <class T> void match(View prefix, T expected) noexcept {
        T value{};
        if (!number(field(prefix), value))
            fail(Error::format);
        else if (value != expected)
            fail(Error::scope);
    }

    /// @brief Compare the canonical lowercase hexadecimal manifest identity.
    /// @param expected Independently supplied SHA-256.
    void manifest(const digest::Hash& expected) noexcept {
        auto text = field("manifest_sha256=");
        constexpr View hex = "0123456789abcdef";
        if (text.size() != 64 || text.find_first_not_of(hex) != View::npos) {
            fail(Error::format);
            return;
        }
        for (std::size_t i = 0; i < expected.size(); ++i) {
            if (text[2 * i] != hex[expected[i] >> 4] || text[2 * i + 1] != hex[expected[i] & 15]) {
                fail(Error::scope);
                return;
            }
        }
    }
};

/**
 * @brief Consume one comma-delimited canonical integer.
 * @tparam T Destination integer type.
 * @param[in,out] row Remaining trial fields, advanced after the comma.
 * @param[out] value Decoded value in column units.
 * @return True for a valid field followed by a comma.
 */
template <class T> bool column(View& row, T& value) noexcept {
    auto pos = row.find(',');
    if (pos == View::npos || !number(row.substr(0, pos), value)) return false;
    row.remove_prefix(pos + 1);
    return true;
}

/**
 * @brief Check one complete trial against the predeclared event domain.
 * @param row One record without LF.
 * @param scope Event and geometric limits in nanoseconds and micrometers.
 * @param index Required zero-based trial number.
 * @return Closed sphere indicator or a typed trial failure.
 */
std::expected<bool, Error> trial(View row, const Scope& scope, std::uint64_t index) noexcept {
    std::uint64_t id{}, duration{}, minimum{}, hit{};
    std::int64_t closest{};
    if (!column(row, id) || !column(row, duration) || !column(row, closest) ||
        !column(row, minimum) || !number(row, hit))
        return std::unexpected(Error::format);
    if (id != index) return std::unexpected(Error::sequence);
    // Ordered signed endpoints can differ by as much as UINT64_MAX.
    auto span = static_cast<std::uint64_t>(scope.stop.tai_ns) -
                static_cast<std::uint64_t>(scope.start.tai_ns);
    if (duration != span) return std::unexpected(Error::duration);
    if (Instant{closest} < scope.start || Instant{closest} > scope.stop)
        return std::unexpected(Error::epoch);
    if (hit != static_cast<std::uint64_t>(minimum <= scope.radius_um))
        return std::unexpected(Error::outcome);
    return hit != 0;
}
} // namespace

sequence::RequestedDomain requested(const Request& request) noexcept {
    const auto& s = request.scope;
    // The pinned external manifest identifies the physical distribution,
    // transport and trial stream. BFMC/1 does not encode them independently.
    sequence::Domain d{s.manifest,
                       s.event,
                       request.scenario,
                       s.start,
                       s.stop,
                       sequence::Code::external,
                       s.manifest,
                       sequence::Predicate::overlap,
                       sequence::Quantity::frequency,
                       sequence::Support::interval};
    d.identity = {s.primary,
                  s.secondary,
                  request.primary_revision,
                  request.secondary_revision,
                  static_cast<double>(s.radius_um) / 1.e6,
                  sequence::Provider::external,
                  s.manifest,
                  s.manifest,
                  s.manifest,
                  digest::sha256(revision),
                  s.manifest,
                  request.product};
    d.origin = s.tca;
    d.design = sequence::Design{s.trials, request.confidence, 0, s.radius_um};
    return {std::move(d)};
}

std::expected<Product, Failure> read(std::string_view bytes, const Request& request) noexcept {
    const auto& s = request.scope;
    if (request.received > request.cutoff) return std::unexpected(Failure{Error::future, 0});
    if (!valid(request)) return std::unexpected(Failure{Error::request, 0});
    if (bytes.size() > request.max_bytes || bytes.size() >= (std::uint64_t{1} << 61) ||
        s.trials > request.max_trials || s.trials > sampling::max_trials)
        return std::unexpected(Failure{Error::limit, 0});
    auto hash = digest::sha256(bytes);
    if (hash != request.product) return std::unexpected(Failure{Error::digest, 0});
    Reader r{bytes};
    r.literal(revision);
    r.match("primary=", s.primary);
    r.match("secondary=", s.secondary);
    r.match("event=", s.event);
    r.manifest(s.manifest);
    Instant created{};
    if (!number(r.field("created_tai_ns="), created.tai_ns))
        r.fail(Error::format);
    else if (created > request.received)
        r.fail(Error::chronology);
    r.match("start_tai_ns=", s.start.tai_ns);
    r.match("tca_tai_ns=", s.tca.tai_ns);
    r.match("stop_tai_ns=", s.stop.tai_ns);
    r.match("radius_um=", s.radius_um);
    r.match("trials=", s.trials);
    r.literal("model=iid-fixed-sphere");
    r.literal(columns);
    if (r.failure) return std::unexpected(*r.failure);
    sampling::Counts counts{};
    while (counts.trials < s.trials) {
        if (r.rest.empty()) return std::unexpected(Failure{Error::sequence, r.line + 1});
        auto row = r.next();
        if (r.failure) return std::unexpected(*r.failure);
        auto outcome = trial(row, s, counts.trials);
        if (!outcome) return std::unexpected(Failure{outcome.error(), r.line});
        ++counts.trials;
        counts.hits += *outcome;
    }
    if (!r.rest.empty()) return std::unexpected(Failure{Error::trailing, r.line + 1});
    return Product{s,
                   created,
                   request.received,
                   request.cutoff,
                   bytes.size(),
                   {counts, request.confidence, hash,
                    sequence::EvaluatedDomain{requested(request).scope}, created,
                    request.received}};
}
} // namespace conjkit::bfmc
