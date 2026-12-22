/**
 * @file xml.cpp
 * @brief Restricted XML grammar with shared KVN validation.
 * @author Watson
 */
#include <conjkit/io/products.hpp>

#include <utility>

namespace conjkit::io {
namespace {
/**
 * @brief Borrowed XML text.
 */
using View = std::string_view;

// Recognize a fixed, entity-free grammar. Each leaf maps to one KVN field,
// so the same product reader checks order, multiplicity, units and values.
/**
 * @brief Fixed-depth reader retaining a mapping to original XML lines.
 */
class Xml {
    /**
     * @brief Unconsumed XML bytes.
     */
    View remaining;
    bool extended; ///< Enable extended named containers and inert schema attributes.
    /**
     * @brief One-based source line.
     */
    std::size_t line = 1;
    /**
     * @brief Intermediate KVN representation.
     */
    std::string kvn;
    /**
     * @brief XML source line for each generated row.
     */
    std::vector<std::size_t> source_lines;
    /**
     * @brief Reject the current XML construct.
     * @param reason Diagnostic text.
     * @throws ParseError Always.
     */
    [[noreturn]] void error(std::string reason) const { throw ParseError{line, std::move(reason)}; }
    /**
     * @brief Consume XML whitespace and count line feeds.
     */
    void whitespace() {
        while (!remaining.empty() && View(" \t\r\n").contains(remaining.front())) {
            line += remaining.front() == '\n';
            remaining.remove_prefix(1);
        }
    }
    /**
     * @brief Try an exact prefix.
     * @param s Literal bytes without line breaks.
     * @return True if matched and consumed.
     */
    bool consume(View s) {
        if (!remaining.starts_with(s)) return false;
        remaining.remove_prefix(s.size());
        return true;
    }
    /**
     * @brief Require a literal after whitespace.
     * @param s Exact construct to consume.
     */
    void expect(View s) {
        whitespace();
        if (!consume(s)) error("expected " + std::string(s));
    }
    /**
     * @brief Inspect the next construct after whitespace.
     * @param s Expected prefix.
     * @return True if the prefix matches.
     */
    bool at(View s) {
        whitespace();
        return remaining.starts_with(s);
    }
    /**
     * @brief Append one mapped KVN row.
     * @param s Row without line ending.
     */
    void emit(View s) {
        source_lines.push_back(line);
        kvn.append(s);
        kvn += '\n';
    }
    /**
     * @brief Consume a scalar element.
     * @param name Exact tag name.
     * @param unit Required unit attribute or empty for none.
     * @return Single-line element content.
     */
    View leaf(View name, View unit = {}) {
        expect("<" + std::string(name) +
               (unit.empty() ? "" : " units=\"" + std::string(unit) + "\"") + ">");
        auto end = remaining.find('<');
        if (end == View::npos) error("unterminated XML field");
        auto text = remaining.substr(0, end);
        if (text.empty() || text.find_first_of("\r\n&<>") != View::npos ||
            (name != "COMMENT" && text.contains('=')) || text.front() == ' ' ||
            text.back() == ' ' || text.contains('\t'))
            error("unsupported XML text");
        remaining.remove_prefix(end);
        expect("</" + std::string(name) + ">");
        return text;
    }
    /// @brief Retain provider COMMENT leaves alongside their container's fields.
    void comments() {
        if (extended)
            while (at("<COMMENT>"))
                emit("COMMENT " + std::string(leaf("COMMENT")));
    }
    /**
     * @brief Read an ordered group of scalar fields.
     * @param closing Required closing tag.
     * @param allowed Space-delimited allowed names.
     * @param dimensional Names requiring units.
     */
    void fields(View closing, View allowed, View dimensional = {}) {
        while (!at(closing)) {
            comments();
            if (at(closing)) break;
            if (!remaining.starts_with('<')) error("expected XML field");
            auto tag = remaining.substr(1);
            auto name =
                tag.substr(0, tag.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZ_0123456789"));
            if (name.empty() || !allowed.contains(" " + std::string(name) + " "))
                error("unsupported XML field");
            View unit;
            if (dimensional.contains(" " + std::string(name) + " ")) {
                auto attr = tag.substr(name.size());
                if (!attr.starts_with(" units=\"")) error("expected XML units");
                attr.remove_prefix(8);
                unit = attr.substr(0, attr.find('"'));
                if (unit.empty() ||
                    unit.find_first_not_of(extended ? "kms*/2^dg%W" : "kms*/2") != View::npos)
                    error("invalid XML units");
            }
            auto value = leaf(name, unit);
            if (value.contains('[') || value.contains(']')) error("unexpected inline XML units");
            emit(std::string(name) + " = " + std::string(value) +
                 (unit.empty() ? "" : " [" + std::string(unit) + "]"));
        }
        expect(closing);
    }
    /**
     * @brief Parse a restricted root without interpreting schema hints or resolving URLs.
     * @param cdm True for CDM 1.0 and false for OEM 2.0.
     */
    void root(bool cdm) {
        expect(cdm ? "<cdm" : "<oem");
        bool id = false, version = false, ns = false, hint = false;
        while (!consume(">")) {
            if (remaining.empty() || !View(" \t\r\n").contains(remaining.front()))
                error("missing attribute separator");
            whitespace();
            if (consume(">")) break;
            auto length = remaining.find_first_not_of(
                "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz:");
            if (!length || length == View::npos) error("invalid root attribute");
            auto name = remaining.substr(0, length);
            remaining.remove_prefix(length);
            expect("=");
            expect("\"");
            auto end = remaining.find('"');
            if (!end || end == View::npos) error("invalid attribute text");
            auto value = remaining.substr(0, end);
            for (unsigned char c : value)
                if (c < 33 || c > 126 || c == '<' || c == '>' || c == '&')
                    error("unsupported attribute text");
            remaining.remove_prefix(end + 1);
            if (name == "id" && !id && value == (cdm ? "CCSDS_CDM_VERS" : "CCSDS_OEM_VERS"))
                id = true;
            else if (name == "version" && !version && value == (cdm ? "1.0" : "2.0"))
                version = true;
            else if (name == "xmlns:xsi" && !ns &&
                     value == "http://www.w3.org/2001/XMLSchema-instance")
                ns = true;
            else if (name == "xsi:noNamespaceSchemaLocation" && !hint)
                hint = true;
            else
                error("unsupported or repeated root attribute");
        }
        if (!id || !version || (hint && !ns)) error("incomplete XML root");
    }

    /**
     * @brief Decode relative metadata and two ordered CDM segments.
     */
    void cdm_body() {
        expect("<relativeMetadataData>");
        std::string dimensions =
            " MISS_DISTANCE RELATIVE_SPEED RELATIVE_POSITION_R RELATIVE_POSITION_T "
            "RELATIVE_POSITION_N RELATIVE_VELOCITY_R RELATIVE_VELOCITY_T RELATIVE_VELOCITY_N ";
        std::string names = " TCA COLLISION_PROBABILITY COLLISION_PROBABILITY_METHOD ";
        if (extended) {
            dimensions += "SCREEN_VOLUME_X SCREEN_VOLUME_Y SCREEN_VOLUME_Z ";
            names += "START_SCREEN_PERIOD STOP_SCREEN_PERIOD SCREEN_VOLUME_FRAME "
                     "SCREEN_VOLUME_SHAPE SCREEN_ENTRY_TIME SCREEN_EXIT_TIME ";
        }
        fields("</relativeMetadataData>", names + dimensions, dimensions);
        for (View role : {"OBJECT1", "OBJECT2"}) {
            expect("<segment>");
            expect("<metadata>");
            // KVN scopes comments by OBJECT row. XML scopes them by segment,
            // including any comments preceding the required OBJECT element.
            // Emit the delimiter first and validate its original leaf in place.
            const auto delimiter = source_lines.size();
            emit("OBJECT = " + std::string(role));
            comments();
            if (leaf("OBJECT") != role) error("unexpected CDM object role");
            source_lines[delimiter] = line;
            std::string metadata_keys =
                " OBJECT_DESIGNATOR CATALOG_NAME OBJECT_NAME INTERNATIONAL_DESIGNATOR "
                "OBJECT_TYPE EPHEMERIS_NAME COVARIANCE_METHOD MANEUVERABLE ORBIT_CENTER REF_FRAME ";
            if (extended)
                metadata_keys +=
                    "OPERATOR_CONTACT_POSITION OPERATOR_ORGANIZATION OPERATOR_PHONE OPERATOR_EMAIL "
                    "GRAVITY_MODEL ATMOSPHERIC_MODEL N_BODY_PERTURBATIONS SOLAR_RAD_PRESSURE "
                    "EARTH_TIDES INTRACK_THRUST ";
            fields("</metadata>", metadata_keys);
            expect("<data>");
            comments();
            if (extended && at("<odParameters>")) {
                expect("<odParameters>");
                comments();
                if (at("</odParameters>")) error("empty OD section");
                fields("</odParameters>",
                       " TIME_LASTOB_START TIME_LASTOB_END RECOMMENDED_OD_SPAN ACTUAL_OD_SPAN "
                       "OBS_AVAILABLE OBS_USED TRACKS_AVAILABLE TRACKS_USED RESIDUALS_ACCEPTED "
                       "WEIGHTED_RMS ",
                       " RECOMMENDED_OD_SPAN ACTUAL_OD_SPAN RESIDUALS_ACCEPTED ");
            }
            if (extended && at("<additionalParameters>")) {
                expect("<additionalParameters>");
                comments();
                if (at("</additionalParameters>")) error("empty additional section");
                constexpr View keys = " AREA_PC AREA_DRG AREA_SRP MASS CD_AREA_OVER_MASS "
                                      "CR_AREA_OVER_MASS THRUST_ACCELERATION SEDR ";
                fields("</additionalParameters>", keys, keys);
            }
            expect("<stateVector>");
            constexpr View axes = " X Y Z X_DOT Y_DOT Z_DOT ";
            fields("</stateVector>", axes, axes);
            if (at("<covarianceMatrix>")) {
                expect("<covarianceMatrix>");
                constexpr View keys =
                    " CR_R CT_R CT_T CN_R CN_T CN_N CRDOT_R CRDOT_T CRDOT_N CRDOT_RDOT "
                    "CTDOT_R CTDOT_T CTDOT_N CTDOT_RDOT CTDOT_TDOT CNDOT_R CNDOT_T CNDOT_N "
                    "CNDOT_RDOT CNDOT_TDOT CNDOT_NDOT ";
                comments();
                if (at("</covarianceMatrix>")) error("empty XML covariance");
                fields("</covarianceMatrix>", keys, keys);
            }
            expect("</data>");
            expect("</segment>");
        }
    }
    /**
     * @brief Decode OEM blocks with distances in km and velocities in km/s.
     */
    void oem_body() {
        while (at("<segment>")) {
            expect("<segment>");
            expect("<metadata>");
            emit("META_START");
            fields("</metadata>", extended
                                      ? " OBJECT_NAME OBJECT_ID CENTER_NAME REF_FRAME TIME_SYSTEM "
                                        "START_TIME USEABLE_START_TIME USEABLE_STOP_TIME STOP_TIME "
                                        "INTERPOLATION INTERPOLATION_DEGREE "
                                      : " OBJECT_NAME OBJECT_ID CENTER_NAME REF_FRAME TIME_SYSTEM "
                                        "START_TIME STOP_TIME ");
            emit("META_STOP");
            expect("<data>");
            comments();
            while (at("<stateVector>")) {
                expect("<stateVector>");
                std::string sample;
                for (View key : {"EPOCH", "X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"}) {
                    auto value = leaf(key, key == "EPOCH"          ? ""
                                           : key.ends_with("_DOT") ? "km/s"
                                                                   : "km");
                    if (value.contains(' ') || value == "COMMENT")
                        error("invalid XML sample token");
                    if (!sample.empty()) sample += ' ';
                    sample += value;
                }
                if (extended && at("<X_DDOT ")) {
                    for (View axis : {"X_DDOT", "Y_DDOT", "Z_DDOT"}) {
                        auto value = leaf(axis, "km/s**2");
                        if (value.contains(' ')) error("invalid acceleration");
                        sample += " " + std::string(value);
                    }
                }
                emit(sample);
                expect("</stateVector>");
            }
            if (extended && at("<covarianceMatrix>")) {
                emit("COVARIANCE_START");
                do {
                    expect("<covarianceMatrix>");
                    comments();
                    emit("EPOCH = " + std::string(leaf("EPOCH")));
                    if (at("<COV_REF_FRAME>"))
                        emit("COV_REF_FRAME = " + std::string(leaf("COV_REF_FRAME")));
                    constexpr View keys[] = {"X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"};
                    for (int i = 0; i < 6; ++i) {
                        std::string row;
                        for (int j = 0; j <= i; ++j) {
                            auto component =
                                leaf("C" + std::string(keys[i]) + "_" + std::string(keys[j]),
                                     i < 3   ? "km**2"
                                     : j < 3 ? "km**2/s"
                                             : "km**2/s**2");
                            if (component.contains(' ') || component == "COMMENT")
                                error("invalid covariance component");
                            if (j) row += ' ';
                            row += component;
                        }
                        emit(row);
                    }
                    expect("</covarianceMatrix>");
                } while (at("<covarianceMatrix>"));
                emit("COVARIANCE_STOP");
            }
            expect("</data>");
            expect("</segment>");
        }
    }

  public:
    /**
     * @brief Initialize the XML cursor.
     * @param bytes Complete borrowed XML message.
     * @param provider Enable extended containers and schema hints.
     */
    explicit Xml(View bytes, bool provider = false) : remaining(bytes), extended(provider) {}
    /**
     * @brief Validate document structure and restore original bytes.
     * @tparam T Product type.
     * @param cdm Select CDM when true or OEM otherwise.
     * @param parse Corresponding KVN validator.
     * @return Owning product or diagnostic with XML source line.
     */
    template <class T> Parsed<T> read(bool cdm, Parsed<T> (*parse)(View)) try {
        auto bytes = remaining;
        if (!extended || !consume("<?xml version=\"1.0\"?>"))
            consume("<?xml version=\"1.0\" encoding=\"UTF-8\"?>");
        if (extended)
            root(cdm);
        else
            expect(cdm ? "<cdm id=\"CCSDS_CDM_VERS\" version=\"1.0\">"
                       : "<oem id=\"CCSDS_OEM_VERS\" version=\"2.0\">");
        emit(cdm ? "CCSDS_CDM_VERS = 1.0" : "CCSDS_OEM_VERS = 2.0");
        expect("<header>");
        fields("</header>", cdm ? " CREATION_DATE ORIGINATOR MESSAGE_FOR MESSAGE_ID "
                                : " CREATION_DATE ORIGINATOR ");
        expect("<body>");
        if (cdm)
            cdm_body();
        else
            oem_body();
        expect("</body>");
        expect(cdm ? "</cdm>" : "</oem>");
        whitespace();
        if (!remaining.empty()) error("trailing XML content");
        auto product = parse(kvn);
        if (product)
            product->raw = bytes;
        else {
            auto& n = product.error().line;
            n = n <= source_lines.size() ? source_lines[n - 1] : line;
        }
        return product;
    } catch (const ParseError& e) {
        return std::unexpected(e);
    }
};
} // namespace
/**
 * @brief Decode CDM XML.
 * @param bytes Complete XML document.
 * @return Owned CDM or first parse error.
 */
Parsed<Cdm> parse_cdm_xml(View bytes) {
    return Xml(bytes).read(true, parse_cdm_kvn);
}
/**
 * @brief Decode OEM XML.
 * @param bytes Complete XML document.
 * @return Owned OEM or first parse error.
 */
Parsed<Oem> parse_oem_xml(View bytes) {
    return Xml(bytes).read(false, parse_oem_kvn);
}
Parsed<Cdm> parse_provider_cdm_xml(std::string_view bytes) {
    return Xml(bytes, true).read(true, parse_provider_cdm_kvn);
}
Parsed<Oem> parse_provider_oem_xml(std::string_view bytes) {
    return Xml(bytes, true).read(false, parse_provider_oem_kvn);
}
} // namespace conjkit::io
