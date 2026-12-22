/**
 * @file products.cpp
 * @brief Strict KVN decoding, epoch checks and SI conversion.
 * @author Watson
 */
#include <conjkit/io/transport.hpp>

#include <algorithm>
#include <limits>
#include <iterator>
#include <charconv>
#include <cmath>
#include <locale>
#include <sstream>
#include <utility>

namespace conjkit::io {
using namespace std::chrono;
Result<Instant> Utc::to_tai(seconds tai_minus_utc) const noexcept {
    if (!date.ok() || date.year() < year{1972} || date.year() > year{2261} ||
        since_midnight < nanoseconds::zero() || since_midnight >= days{1} ||
        tai_minus_utc < seconds{10} || tai_minus_utc > seconds{99})
        return std::unexpected(Fault::bad_time);
    return Instant{(sys_days{date}.time_since_epoch() + since_midnight + tai_minus_utc).count()};
}

namespace {
/**
 * @brief Borrowed slice of the original message.
 */
using View = std::string_view;
/**
 * @brief Stop decoding at a malformed record.
 * @param line One-based source line.
 * @param reason Diagnostic text.
 * @throws ParseError Always.
 */
[[noreturn]] void fail(std::size_t line, std::string reason) {
    throw ParseError{line, std::move(reason)};
}
/**
 * @brief Strip surrounding spaces and tabs.
 * @param s Source slice.
 * @return Trimmed slice.
 */
View trim(View s) {
    auto start = s.find_first_not_of(" \t");
    if (start == View::npos) return {};
    return s.substr(start, s.find_last_not_of(" \t") - start + 1);
}
/**
 * @brief Consume a whitespace-delimited token.
 * @param[in,out] s Remaining row, advanced past the token.
 * @return First token or an empty slice.
 */
View word(View& s) {
    auto token = s.substr(0, s.find_first_of(" \t"));
    s = trim(s.substr(token.size()));
    return token;
}
/**
 * @brief Borrowed token with source location.
 */
struct Field {
    /**
     * @brief Token bytes without surrounding whitespace.
     */
    View value;
    /**
     * @brief One-based source line.
     */
    std::size_t line;
    /**
     * @brief Reject this field.
     * @param reason Diagnostic text.
     * @throws ParseError Always.
     */
    [[noreturn]] void error(View reason) const { fail(line, std::string(reason)); }
    /**
     * @brief Require a literal value.
     * @param expected Exact case-sensitive token.
     */
    void require(View expected) const {
        if (value != expected) error("expected " + std::string(expected));
    }
    /**
     * @brief Advance along a sample row.
     * @return Next token and source line.
     */
    Field next() { return {word(value), line}; }
    /**
     * @brief Parse a fixed-width date component.
     * @param part Decimal digits.
     * @return Unsigned component value.
     */
    unsigned digits(View part) const {
        unsigned n{};
        auto [end, ec] = std::from_chars(part.data(), part.data() + part.size(), n);
        if (ec != std::errc{} || end != part.data() + part.size()) error("invalid UTC digits");
        return n;
    }
    /**
     * @brief Validate an ordinary date or a leap label awaiting table verification.
     * @param ordinal Permit year and day-of-year spelling.
     * @param leap Permit a final second 60 for subsequent table validation.
     * @return Date and nanoseconds since midnight.
     */
    Utc utc(bool ordinal = false, bool leap = false) const {
        auto v = value;
        if (v.ends_with('Z')) v.remove_suffix(1);
        if (v.size() < 17 || v[4] != '-') error("expected UTC timestamp");
        auto y = year{int(digits(v.substr(0, 4)))};
        if (y < year{1972} || y > year{2261}) error("unsupported UTC year");
        year_month_day date{};
        if (ordinal && v[8] == 'T') {
            auto day = digits(v.substr(5, 3));
            if (day < 1 || day > (y.is_leap() ? 366u : 365u)) error("invalid ordinal date");
            date = year_month_day{sys_days{y / January / 1} + days{day - 1}};
            v.remove_prefix(9);
        } else {
            if (v.size() < 19 || v[7] != '-' || v[10] != 'T')
                error("expected UTC calendar timestamp");
            date = y / digits(v.substr(5, 2)) / digits(v.substr(8, 2));
            v.remove_prefix(11);
        }
        if (!date.ok() || v[2] != ':' || v[5] != ':') error("invalid UTC timestamp");
        auto h = digits(v.substr(0, 2)), m = digits(v.substr(3, 2)), s = digits(v.substr(6, 2));
        if (h >= 24 || m >= 60 || (s >= 60 && !(leap && h == 23 && m == 59 && s == 60)))
            error("unsupported UTC epoch");
        unsigned fraction = 0;
        if (v.size() > 8) {
            if (v[8] != '.' || v.size() < 10 || v.size() > 18) error("invalid UTC precision");
            fraction = digits(v.substr(9));
            for (auto i = v.size(); i < 18; ++i)
                fraction *= 10;
        }
        return {date, hours{h} + minutes{m} + seconds{s} + nanoseconds{fraction}};
    }
    /**
     * @brief Validate a frame label.
     * @return Corresponding source frame.
     */
    Frame frame() const {
        static constexpr View names[] = {"GCRF",     "EME2000",  "ITRF",    "ITRF2000",
                                         "ITRF2008", "ITRF2014", "ITRF2020"};
        for (std::size_t i = 0; i < std::size(names); ++i)
            if (value == names[i]) return static_cast<Frame>(i);
        error("unsupported frame");
    }
    /**
     * @brief Separate a dimensional scalar from its units.
     * @return Numeric field and unit without brackets.
     */
    std::pair<Field, View> quantity() const {
        auto v = value;
        auto number = word(v);
        if (v.size() < 3 || v.front() != '[' || v.back() != ']')
            error("missing or malformed units");
        return {{number, line}, v.substr(1, v.size() - 2)};
    }
    /**
     * @brief Validate an explicit base-ten exponent without integer wraparound.
     * @param digits Signed characters after the exponent marker.
     * @return Exponent within the supported product range.
     */
    int power(View digits) const {
        if (digits.starts_with('+')) {
            digits.remove_prefix(1);
            if (digits.starts_with('-')) error("invalid exponent");
        }
        int e{};
        auto [end, ec] = std::from_chars(digits.data(), digits.data() + digits.size(), e);
        if (ec != std::errc{} || end != digits.data() + digits.size() || e < -999 || e > 999)
            error("invalid exponent");
        return e;
    }
    /**
     * @brief Apply a decimal unit shift before rounding the signed significand once.
     * @param scale Exact power of ten from source units to SI.
     * @return Finite binary64 scalar in SI units.
     */
    double real(int scale = 0) const {
        if (value.empty() || value.size() > 128) error("invalid scalar");
        const auto marker = value.find_first_of("eE");
        const auto mantissa = value.substr(0, marker);
        auto digits = mantissa;
        if (digits.starts_with('+') || digits.starts_with('-')) digits.remove_prefix(1);
        if (digits.empty() || digits == "." ||
            digits.find_first_not_of("0123456789.") != View::npos ||
            digits.find('.') != digits.rfind('.'))
            error("invalid scalar");
        if (marker != View::npos) scale += power(value.substr(marker + 1));
        // Keep all source digits, including those beyond a 64-bit decimal coefficient.
        std::string si(mantissa);
        if (scale != 0) {
            si += 'e';
            si += std::to_string(scale);
        }
        std::istringstream in{std::move(si)};
        in.imbue(std::locale::classic());
        double x{};
        in >> x;
        // Some standard libraries signal range loss even when a nonzero subnormal
        // has been rounded correctly. Accept it only after checking the full token.
        const bool tiny = x != 0 && std::abs(x) <= std::numeric_limits<double>::min();
        if (in.bad() || !in.eof() || (in.fail() && !tiny) || !std::isfinite(x) ||
            (x == 0 && digits.find_first_of("123456789") != View::npos))
            error("invalid or out-of-range scalar");
        return x;
    }
    /**
     * @brief Parse a nonnegative decimal without binary rounding.
     * @param scale Base-ten exponent adjustment for unit conversion.
     * @return Exact coefficient and adjusted exponent.
     */
    Decimal decimal(int scale = 0) const {
        auto v = value;
        if (v.starts_with('+')) v.remove_prefix(1);
        std::int64_t n = 0;
        bool dot = false, digit = false;
        int exponent = scale;
        if (value.size() > 128) error("decimal too long");
        while (!v.empty() && v.front() != 'e' && v.front() != 'E') {
            char c = v.front();
            v.remove_prefix(1);
            if (c == '.' && !dot) {
                dot = true;
                continue;
            }
            if (c < '0' || c > '9' ||
                n > (std::numeric_limits<std::int64_t>::max() - (c - '0')) / 10)
                error("invalid nonnegative decimal or coefficient overflow");
            digit = true;
            n = n * 10 + (c - '0');
            if (dot) --exponent;
        }
        if (!digit) error("missing decimal digits");
        if (!v.empty()) exponent += power(v.substr(1));
        return {n, exponent};
    }
};

/**
 * @brief Single-line lookahead for ordered KVN products.
 */
struct Reader {
    /**
     * @brief Unread bytes.
     */
    View remaining;
    bool extended;               ///< Enable the named provider grammar only on explicit request.
    std::vector<Field> comments; ///< Recognized provider comments with source locations.
    /**
     * @brief Current non-comment row or empty end marker.
     */
    Field current{{}, 0};
    /**
     * @brief Read the first row.
     * @param bytes Entire borrowed message.
     * @param provider Enable extended provider fields.
     */
    explicit Reader(View bytes, bool provider = false) : remaining(bytes), extended(provider) {
        advance();
    }
    /**
     * @brief Consume blank rows and comments through the next record.
     */
    void advance() {
        while (!remaining.empty()) {
            auto pos = remaining.find('\n');
            auto row = remaining.substr(0, pos);
            remaining.remove_prefix(row.size() + (pos != View::npos));
            ++current.line;
            if (pos != View::npos && row.ends_with('\r')) row.remove_suffix(1);
            for (unsigned char c : row)
                if (c != '\t' && (c < 32 || c > 126)) current.error("invalid KVN byte");
            current.value = trim(row);
            auto copy = current.value;
            if (copy.empty()) continue;
            if (word(copy) != "COMMENT") return;
            if (extended) comments.push_back({copy, current.line});
        }
        current.value = {};
        ++current.line;
    }
    /**
     * @brief Check end of input.
     * @return True when no records remain.
     */
    bool done() const { return current.value.empty(); }
    /**
     * @brief Inspect the current assignment.
     * @return Trimmed keyword or marker.
     */
    View key() const { return trim(current.value.substr(0, current.value.find('='))); }
    /**
     * @brief Consume a required assignment.
     * @param k Expected keyword.
     * @return Nonempty right-hand side with line number.
     */
    Field take(View k) {
        auto pos = current.value.find('=');
        if (pos == View::npos || key() != k) current.error("expected " + std::string(k));
        Field f{trim(current.value.substr(pos + 1)), current.line};
        if (f.value.empty() || f.value.contains('=')) f.error("invalid assignment");
        advance();
        return f;
    }
    /**
     * @brief Consume a standalone delimiter.
     * @param name Required marker text.
     */
    void marker(View name) {
        current.require(name);
        advance();
    }
};

/**
 * @brief Consume version and provider fields.
 * @param[in,out] r Product cursor.
 * @param cdm Select CDM 1.0 when true and OEM 2.0 otherwise.
 * @return Provider metadata.
 */
Header header(Reader& r, bool cdm) {
    r.take(cdm ? "CCSDS_CDM_VERS" : "CCSDS_OEM_VERS").require(cdm ? "1.0" : "2.0");
    Header h{
        r.take("CREATION_DATE").utc(r.extended), std::string(r.take("ORIGINATOR").value), {}, {}};
    if (cdm) {
        if (r.key() == "MESSAGE_FOR") h.message_for = r.take("MESSAGE_FOR").value;
        h.message_id = r.take("MESSAGE_ID").value;
    }
    return h;
}

/**
 * @brief Decode a position or velocity scalar.
 * @param f Dimensional token.
 * @param velocity Require speed units when true.
 * @return Meters or meters per second.
 */
double component(Field f, bool velocity) {
    auto [number, unit] = f.quantity();
    if (unit == (velocity ? "km/s" : "km")) return number.real(3);
    if (unit == (velocity ? "m/s" : "m")) return number.real();
    f.error("wrong state units");
}

/**
 * @brief Consume a complete RTN triple.
 * @param[in,out] r Current KVN cursor.
 * @param prefix Component keyword prefix.
 * @param velocity Select rates.
 * @return RTN components in meters or meters per second.
 */
std::array<double, 3> rtn_vector(Reader& r, const std::string& prefix, bool velocity) {
    std::array<double, 3> values{};
    for (int i = 0; i < 3; ++i)
        values[i] = component(r.take(prefix + "RTN"[i]), velocity);
    return values;
}
/// @brief Factor a supplied covariance without modifying any reported values.
/// @param matrix Original lower triangle in SI units.
/// @param[in,out] lower Factor built in input order.
/// @param i Current row.
/// @param j Current column.
/// @return Whether this pivot is positive or belongs to an exactly deterministic velocity.
bool covariance_entry(const Matrix6& matrix, Matrix6& lower, int i, int j) noexcept {
    if (j >= 3 && matrix[j][j] == 0.) {
        // An exact zero variance requires every covariance in its row and column to vanish.
        if (i == j)
            for (int k = 0; k < j; ++k)
                if (matrix[j][k] != 0.) return false;
        return matrix[i][j] == 0.;
    }
    double x = matrix[i][j];
    for (int k = 0; k < j; ++k)
        x -= lower[i][k] * lower[j][k];
    if (i == j && !(x > 0.)) return false;
    lower[i][j] = i == j ? std::sqrt(x) : x / lower[j][j];
    return std::isfinite(lower[i][j]);
}

/**
 * @brief Validate the complete RTN lower triangle by Cholesky factorization.
 * @param[in,out] r Cursor at CR_R.
 * @return Symmetric matrix in m², m²/s and m²/s².
 */
RtnCovariance covariance(Reader& r) {
    constexpr View axes[] = {"R", "T", "N", "RDOT", "TDOT", "NDOT"};
    RtnCovariance matrix{}, lower{};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j <= i; ++j) {
            auto f = r.take("C" + std::string(axes[i]) + "_" + std::string(axes[j]));
            auto [number, unit] = f.quantity();
            View suffix = i < 3 ? "m**2" : j < 3 ? "m**2/s" : "m**2/s**2";
            std::string alt = i < 3 ? "m^2" : j < 3 ? "m^2/s" : "m^2/s^2";
            if (unit != suffix && unit != "k" + std::string(suffix) &&
                !(r.extended && (unit == alt || unit == "k" + alt)))
                f.error("wrong covariance units");
            double x = number.real(unit.starts_with('k') ? 6 : 0);
            matrix[i][j] = matrix[j][i] = x;
            if (!covariance_entry(matrix, lower, i, j)) f.error("invalid covariance pivot");
        }
    }
    return matrix;
}

/**
 * @brief Parse a count or polynomial degree.
 * @param f Unsigned decimal token.
 * @return Checked nonnegative integer.
 */
unsigned count(Field f) {
    unsigned n{};
    auto end = f.value.data() + f.value.size();
    auto [last, ec] = std::from_chars(f.value.data(), end, n);
    if (ec != std::errc{} || last != end) f.error("invalid unsigned count");
    return n;
}

/**
 * @brief Validate the optional ordered force model and OD block.
 * @param[in,out] r KVN input at the first optional field.
 * @param[out] o Object retaining original field text.
 */
void extensions(Reader& r, CdmObject& o) {
    std::optional<Utc> observation_start;
    std::optional<unsigned> observations, tracks;
    for (View key : {"GRAVITY_MODEL",
                     "ATMOSPHERIC_MODEL",
                     "N_BODY_PERTURBATIONS",
                     "SOLAR_RAD_PRESSURE",
                     "EARTH_TIDES",
                     "INTRACK_THRUST",
                     "TIME_LASTOB_START",
                     "TIME_LASTOB_END",
                     "RECOMMENDED_OD_SPAN",
                     "ACTUAL_OD_SPAN",
                     "OBS_AVAILABLE",
                     "OBS_USED",
                     "TRACKS_AVAILABLE",
                     "TRACKS_USED",
                     "RESIDUALS_ACCEPTED",
                     "WEIGHTED_RMS",
                     "AREA_PC",
                     "AREA_DRG",
                     "AREA_SRP",
                     "MASS",
                     "CD_AREA_OVER_MASS",
                     "CR_AREA_OVER_MASS",
                     "THRUST_ACCELERATION",
                     "SEDR"}) {
        if (r.key() != key) continue;
        auto f = r.take(key);
        o.extensions.push_back({std::string(key), std::string(f.value)});
        if (key.starts_with("TIME_LASTOB")) {
            auto epoch = f.utc(true);
            if (key.ends_with("START"))
                observation_start = epoch;
            else if (observation_start && *observation_start > epoch)
                f.error("reversed observation span");
        } else if (key.starts_with("OBS_") || key.starts_with("TRACKS_")) {
            auto& available = key.starts_with("OBS_") ? observations : tracks;
            auto n = count(f);
            if (key.ends_with("AVAILABLE"))
                available = n;
            else if (available && *available < n)
                f.error("used count exceeds available count");
        } else if (key == "WEIGHTED_RMS") {
            if (f.real() < 0) f.error("negative RMS");
        } else if (key == "SOLAR_RAD_PRESSURE" || key == "EARTH_TIDES" || key == "INTRACK_THRUST") {
            if (f.value != "YES" && f.value != "NO") f.error("invalid force flag");
        } else if (key != "GRAVITY_MODEL" && key != "ATMOSPHERIC_MODEL" &&
                   key != "N_BODY_PERTURBATIONS") {
            auto [number, unit] = f.quantity();
            View expected = key.ends_with("_SPAN")         ? "d"
                            : key == "RESIDUALS_ACCEPTED"  ? "%"
                            : key.starts_with("AREA_")     ? "m**2"
                            : key == "MASS"                ? "kg"
                            : key == "SEDR"                ? "W/kg"
                            : key == "THRUST_ACCELERATION" ? "m/s**2"
                                                           : "m**2/kg";
            double x = number.real();
            bool signed_value = key == "CD_AREA_OVER_MASS" || key == "SEDR";
            o.extensions.back().negative_estimate = signed_value && x < 0;
            if (unit != expected || (x < 0 && !signed_value) || (unit == "%" && x > 100))
                f.error("invalid provider quantity");
        }
    }
}

/**
 * @brief Decode selected provider comments in their message or object scope.
 * @param r Collected comment records.
 * @param[out] c Product with the corresponding source object order.
 * @param lines Source line of each OBJECT delimiter.
 */
void metadata(const Reader& r, Cdm& c, std::array<std::size_t, 2> lines) {
    std::array<unsigned, 2> components{};
    for (auto f : r.comments) {
        auto pos = f.value.find('=');
        auto key = trim(f.value.substr(0, pos));
        if (key != "HBR" && key != "SCREENING_OPTION" && key != "COVARIANCE_SCALE_FACTOR" &&
            key != "EXCLUSION_VOLUME_RADIUS" && key != "OD_DATA_SOURCE" &&
            key != "DCP Density Forecast Uncertainty" && key != "DCP Sensitivity Vector RTN Pos" &&
            key != "DCP Sensitivity Vector RTN Vel")
            continue;
        if (pos == View::npos) f.error("missing comment assignment");
        f.value = trim(f.value.substr(pos + 1));
        if (f.value.empty() || f.value.contains('=')) f.error("malformed provider comment");
        if (key == "HBR" || key == "SCREENING_OPTION") {
            if (f.line >= lines[0]) f.error("misplaced message comment");
            if (key == "HBR") {
                double radius = component(f, false);
                if (c.hbr_m || radius <= 0) f.error("invalid or repeated HBR");
                c.hbr_m = radius;
            } else {
                if (c.screening_option) f.error("duplicate screening option");
                c.screening_option = f.value;
            }
        } else {
            if (f.line < lines[0]) f.error("misplaced object comment");
            auto& obj = c.objects[f.line >= lines[1]];
            if (key.starts_with("DCP ")) {
                auto& mask = components[f.line >= lines[1]];
                unsigned bit = key.ends_with("Pos") ? 2u : key.ends_with("Vel") ? 4u : 1u;
                if (mask & bit) f.error("repeated density parameter");
                mask |= bit;
                if (!obj.density) obj.density.emplace();
                auto& data = *obj.density;
                if (bit == 1) {
                    data.uncertainty = f.real();
                    if (data.uncertainty < 0) f.error("negative density uncertainty");
                } else {
                    auto& values = bit == 2 ? data.position_m : data.velocity_m_s;
                    for (auto& x : values)
                        x = f.next().real();
                    if (bit == 2)
                        f.require("[m]");
                    else if (f.value != "[m/s]" && f.value != "[m/sec]")
                        f.error("invalid sensitivity units");
                }
            } else if (key == "COVARIANCE_SCALE_FACTOR") {
                double scale = f.real();
                if (obj.covariance_scale || scale <= 0)
                    f.error("invalid or repeated covariance scale");
                obj.covariance_scale = scale;
            } else if (key == "EXCLUSION_VOLUME_RADIUS") {
                double radius = component(f, false);
                if (obj.exclusion_radius_m || radius <= 0)
                    f.error("invalid or repeated exclusion radius");
                obj.exclusion_radius_m = radius;
            } else {
                if (!obj.extensions.empty() && obj.extensions.back().key == key)
                    f.error("duplicate OD source");
                obj.extensions.push_back({std::string(key), std::string(f.value)});
            }
        }
    }
    for (int i = 0; i < 2; ++i)
        if (components[i] && components[i] != 7) fail(lines[i], "incomplete density metadata");
}

/**
 * @brief Read one ordered CDM segment.
 * @param[in,out] r Cursor at OBJECT.
 * @param label Required role token.
 * @return Catalog identity, SI state and optional SI covariance.
 */
CdmObject object(Reader& r, View label) {
    r.take("OBJECT").require(label);
    CdmObject o{};
    o.designator = r.take("OBJECT_DESIGNATOR").value;
    o.catalog = r.take("CATALOG_NAME").value;
    o.name = r.take("OBJECT_NAME").value;
    o.international_designator = r.take("INTERNATIONAL_DESIGNATOR").value;
    if (r.key() == "OBJECT_TYPE") o.object_type = r.take("OBJECT_TYPE").value;
    if (r.extended) {
        for (View name : {"OPERATOR_CONTACT_POSITION", "OPERATOR_ORGANIZATION", "OPERATOR_PHONE",
                          "OPERATOR_EMAIL"}) {
            if (r.key() == name)
                o.extensions.push_back({std::string(name), std::string(r.take(name).value)});
        }
    }
    o.ephemeris_name = r.take("EPHEMERIS_NAME").value;
    o.covariance_method = r.take("COVARIANCE_METHOD").value;
    o.maneuverable = r.take("MANEUVERABLE").value;
    if (r.key() == "ORBIT_CENTER") r.take("ORBIT_CENTER").require("EARTH");
    o.frame = r.take("REF_FRAME").frame();
    if (r.extended) extensions(r, o);
    for (int i = 0; i < 3; ++i)
        o.state.position_m[i] = component(r.take(std::array{"X", "Y", "Z"}[i]), false);
    for (int i = 0; i < 3; ++i)
        o.state.velocity_m_s[i] = component(r.take(std::array{"X_DOT", "Y_DOT", "Z_DOT"}[i]), true);
    if (r.key() == "CR_R") o.covariance_si = covariance(r);
    return o;
}

/**
 * @brief Decode Cartesian covariance rows in implicit kilometer units.
 * @param[in,out] r Reader positioned at the block opener.
 * @param[in,out] s Owning segment and its validated time bounds.
 */
void oem_covariance(Reader& r, Segment& s) {
    r.marker("COVARIANCE_START");
    do {
        auto label = r.take("EPOCH");
        OemCovariance c{label.utc(r.extended), s.frame, Covariance6{}};
        if (c.epoch < s.start || c.epoch > s.stop ||
            (!s.covariances.empty() && c.epoch <= s.covariances.back().epoch))
            label.error("invalid covariance epoch");
        if (r.key() == "COV_REF_FRAME") c.frame = r.take("COV_REF_FRAME").frame();
        auto& matrix = std::get<Covariance6>(c.matrix_si);
        RtnCovariance lower{};
        for (int i = 0; i < 6; ++i) {
            auto row = r.current;
            for (int j = 0; j <= i; ++j) {
                double x = row.next().real(6);
                matrix[i][j] = matrix[j][i] = x;
                if (!covariance_entry(matrix, lower, i, j))
                    row.error("invalid OEM covariance pivot");
            }
            if (!row.value.empty()) row.error("extra covariance columns");
            r.advance();
        }
        s.covariances.push_back(c);
    } while (r.key() == "EPOCH");
    r.marker("COVARIANCE_STOP");
}

/**
 * @brief Check one OEM block against earlier intervals.
 * @param[in,out] r Cursor at META_START.
 * @param[in,out] product Accumulator receiving the first object identity.
 * @return Validated UTC interval with SI samples.
 */
Segment segment(Reader& r, Oem& product) {
    r.marker("META_START");
    auto name = r.take("OBJECT_NAME"), id = r.take("OBJECT_ID");
    if (product.segments.empty()) {
        product.object_name = name.value;
        product.object_id = id.value;
    } else if (product.object_name != name.value || product.object_id != id.value)
        id.error("object changed between segments");
    const auto center = r.take("CENTER_NAME");
    if (!r.extended || center.value != "Earth") center.require("EARTH");
    Segment s{};
    s.frame = r.take("REF_FRAME").frame();
    r.take("TIME_SYSTEM").require("UTC");
    auto start = r.take("START_TIME");
    s.start = start.utc(r.extended);
    if (r.extended && r.key() == "USEABLE_START_TIME")
        s.usable_start = r.take("USEABLE_START_TIME").utc(r.extended);
    if (r.extended && r.key() == "USEABLE_STOP_TIME")
        s.usable_stop = r.take("USEABLE_STOP_TIME").utc(r.extended);
    s.stop = r.take("STOP_TIME").utc(r.extended);
    if (s.usable_start.value_or(s.start) < s.start || s.usable_stop.value_or(s.stop) > s.stop ||
        s.usable_start.value_or(s.start) > s.usable_stop.value_or(s.stop))
        start.error("invalid usable window");
    if (r.extended && r.key() == "INTERPOLATION") {
        auto method = r.take("INTERPOLATION");
        if (method.value != "LAGRANGE" && method.value != "HERMITE" && method.value != "LINEAR")
            method.error("unsupported interpolation label");
        s.interpolation = method.value;
        if (r.key() == "INTERPOLATION_DEGREE") {
            auto degree = r.take("INTERPOLATION_DEGREE");
            s.degree = count(degree);
            if (*s.degree == 0 || (s.interpolation == "LINEAR" && *s.degree != 1))
                degree.error("invalid interpolation degree");
        }
    }
    if (s.stop < s.start) start.error("reversed segment");
    if (!product.segments.empty() && s.start <= product.segments.back().stop)
        start.error("OEM state epochs must increase strictly across segments");
    r.marker("META_STOP");
    while (!r.done() && r.current.value != "META_START") {
        if (r.extended && r.current.value == "COVARIANCE_START") {
            oem_covariance(r, s);
            break;
        }
        auto row = r.current;
        Sample sample{row.next().utc(r.extended), {}};
        if (!s.samples.empty() && sample.epoch <= s.samples.back().epoch)
            r.current.error("OEM state epochs must increase strictly");
        if (sample.epoch > s.stop || (s.samples.empty() && sample.epoch != s.start))
            r.current.error("inconsistent sample epoch");
        for (auto& x : sample.state.position_m)
            x = row.next().real(3);
        for (auto& x : sample.state.velocity_m_s)
            x = row.next().real(3);
        if (r.extended && !row.value.empty()) {
            auto& acceleration = sample.acceleration_m_s2.emplace();
            for (auto& x : acceleration)
                x = row.next().real(3);
        }
        if (!s.samples.empty() &&
            bool(sample.acceleration_m_s2) != bool(s.samples.front().acceleration_m_s2))
            row.error("inconsistent acceleration columns");
        if (!row.value.empty()) r.current.error("unsupported extra sample columns");
        s.samples.push_back(sample);
        r.advance();
    }
    if (s.samples.empty() || s.samples.back().epoch != s.stop)
        start.error("missing endpoint samples");
    return s;
}
/**
 * @brief Read one complete period with optional volume and crossing epochs.
 * @param[in,out] r Reader positioned at the screening period start.
 * @return Closed UTC period and original dimension conventions in meters.
 */
ScreenPeriod screening(Reader& r) {
    auto start = r.take("START_SCREEN_PERIOD");
    ScreenPeriod p{start.utc(true), r.take("STOP_SCREEN_PERIOD").utc(true)};
    if (p.stop < p.start) start.error("reversed screening period");
    if (r.key() == "SCREEN_VOLUME_FRAME") {
        auto axes = r.take("SCREEN_VOLUME_FRAME");
        if (axes.value != "RTN" && axes.value != "TVN") axes.error("unsupported screen frame");
        p.axes = axes.value;
        auto shape = r.take("SCREEN_VOLUME_SHAPE");
        if (shape.value != "BOX" && shape.value != "ELLIPSOID")
            shape.error("unsupported screen shape");
        p.shape = shape.value;
        auto& dim = p.dimensions_m.emplace();
        for (int i = 0; i < 3; ++i) {
            auto field = r.take(std::string("SCREEN_VOLUME_") + "XYZ"[i]);
            dim[i] = component(field, false);
            if (dim[i] <= 0) field.error("nonpositive screen dimension");
        }
    }
    if (r.key() == "SCREEN_ENTRY_TIME") p.entry = r.take("SCREEN_ENTRY_TIME").utc(true);
    if (r.key() == "SCREEN_EXIT_TIME") p.exit = r.take("SCREEN_EXIT_TIME").utc(true);
    if (p.entry.value_or(p.start) < p.start || p.exit.value_or(p.stop) > p.stop ||
        p.entry.value_or(p.start) > p.exit.value_or(p.stop))
        start.error("invalid screen crossing");
    return p;
}

/**
 * @brief Decode a CDM with exact scalar evidence.
 * @param bytes Complete KVN document.
 * @param provider Enable explicit provider extensions.
 * @return Owned CDM or first parse error.
 */
Parsed<Cdm> decode_cdm(View bytes, bool provider) try {
    Reader r(bytes, provider);
    auto h = header(r, true);
    auto tca = r.take("TCA").utc(r.extended);
    auto [token, unit] = r.take("MISS_DISTANCE").quantity();
    if (unit != "m" && unit != "km") token.error("wrong miss units");
    auto d = token.decimal(unit == "km" ? 3 : 0);
    auto miss = MissMeters::decimal(d.coefficient, d.exponent);
    if (!miss) token.error("invalid miss distance");
    Cdm c{std::string(bytes),
          std::move(h),
          tca,
          *miss,
          std::string(token.value),
          std::string(unit),
          {},
          {},
          {},
          {},
          {},
          {},
          {}};
    if (r.key() == "RELATIVE_SPEED") {
        auto f = r.take("RELATIVE_SPEED");
        c.relative_speed_m_s = component(f, true);
        if (*c.relative_speed_m_s < 0) f.error("negative relative speed");
    }
    if (r.key() == "RELATIVE_POSITION_R")
        c.relative_position_rtn_m = rtn_vector(r, "RELATIVE_POSITION_", false);
    if (r.key() == "RELATIVE_VELOCITY_R")
        c.relative_velocity_rtn_m_s = rtn_vector(r, "RELATIVE_VELOCITY_", true);
    if (provider && r.key() == "START_SCREEN_PERIOD") c.period = screening(r);
    if (r.key() == "COLLISION_PROBABILITY") {
        auto f = r.take("COLLISION_PROBABILITY");
        auto p = f.decimal();
        auto pc = Probability::decimal(p.coefficient, p.exponent);
        if (!pc) f.error("probability outside [0,1]");
        c.pc = *pc;
        c.pc_token = f.value;
    }
    if (r.key() == "COLLISION_PROBABILITY_METHOD")
        c.pc_method = r.take("COLLISION_PROBABILITY_METHOD").value;
    auto first = r.current.line;
    c.objects[0] = object(r, "OBJECT1");
    auto second = r.current.line;
    c.objects[1] = object(r, "OBJECT2");
    if (c.objects[0].catalog == c.objects[1].catalog &&
        c.objects[0].designator == c.objects[1].designator)
        r.current.error("identical catalog objects");
    if (!r.done()) r.current.error("unexpected trailing field");
    if (provider) metadata(r, c, {first, second});
    return c;
} catch (const ParseError& e) {
    return std::unexpected(e);
}

/**
 * @brief Decode one or more OEM segments.
 * @param bytes Complete KVN document.
 * @param provider Enable explicit provider extensions.
 * @return Owned OEM or first parse error.
 */
Parsed<Oem> decode_oem(View bytes, bool provider) try {
    Reader r(bytes, provider);
    Oem o{std::string(bytes), header(r, false), {}, {}, {}};
    do {
        o.segments.push_back(segment(r, o));
    } while (!r.done());
    return o;
} catch (const ParseError& e) {
    return std::unexpected(e);
}
} // namespace
Parsed<Cdm> parse_cdm_kvn(std::string_view bytes) {
    return decode_cdm(bytes, false);
}
Parsed<Cdm> parse_provider_cdm_kvn(std::string_view bytes) {
    return decode_cdm(bytes, true);
}
Parsed<Oem> parse_oem_kvn(std::string_view bytes) {
    return decode_oem(bytes, false);
}
Parsed<Oem> parse_provider_oem_kvn(std::string_view bytes) {
    return decode_oem(bytes, true);
}
Parsed<Utc> parse_utc_label(std::string_view text, OffsetTable table) try {
    Field token{text, 1};
    auto label = token.utc(true, true);
    if (!resolve(label, table)) token.error("invalid UTC label or offset table");
    return label;
} catch (const ParseError& e) {
    return std::unexpected(e);
}
} // namespace conjkit::io
