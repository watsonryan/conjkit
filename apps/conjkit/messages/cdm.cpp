/**
 * @file cdm.cpp
 * @brief Decode provider CDMs, estimate independent disk probabilities and report both.
 * @author Watson
 */
#include "messages/revisions.hpp"
#include "inputs/identity.hpp"
#include "inputs/trajectory.hpp"
#include "json.hpp"
#include <conjkit/analysis.hpp>
#include <conjkit/encounter.hpp>
#include <conjkit/io/products.hpp>
#include <conjkit/plane.hpp>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <locale>
#include <optional>
#include <ostream>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace conjkit::case_io::revision {
namespace {
using json::fail;
using json::flag;
using json::number;
using json::obj;
using json::q;

/// @brief Preserve decimal tokens separately when SI values exceed binary64 range.
/// @param evidence Exact CDM decimal after unit conversion.
/// @return Binary64 value, or no value if conversion would overflow or lose a nonzero value.
std::optional<double> rounded(NumericEvidence evidence) {
    const auto d = std::get<Decimal>(evidence);
    if (!d.coefficient) return 0.;
    std::istringstream input(std::to_string(d.coefficient) + "e" + std::to_string(d.exponent));
    input.imbue(std::locale::classic());
    double value{};
    input >> value;
    // Some implementations set failbit on correctly rounded subnormal results.
    const bool tiny = std::abs(value) <= std::numeric_limits<double>::min();
    if (input.bad() || !input.eof() || (input.fail() && !tiny) || !std::isfinite(value) ||
        value == 0.)
        return {};
    return value;
}

/// @brief Reject duplicate or contradictory identities before using a CDM as a pair.
/// @param message Original provider fields, including both catalog namespaces.
void check_pair(const io::Cdm& message) {
    const auto identity = [](const io::CdmObject& o) {
        return pair::ObjectIdentity{pair::ProductFormat::cdm,   o.designator, {}, o.catalog,
                                    o.international_designator, o.name};
    };
    const auto& [a, b] = message.objects;
    if (pair::compare_identity(identity(a), identity(b)).match == pair::IdentityMatch::same)
        fail(2, "CDM identifies the same spacecraft in both roles");
}

/// @brief Minimum relative speed in m/s and maximum absolute TCA correction in seconds.
constexpr encounter::Limits limits{1., 1.};

/// @brief Retain the failed analysis stage without substituting a different region or model.
/// @param error Preparation or analysis error.
/// @return Stable failure label.
std::string_view reason(const analysis::Failure& error) {
    if (auto e = std::get_if<encounter::Error>(&error)) return encounter::error_name(*e);
    switch (std::get<analysis::Error>(error)) {
    case analysis::Error::bad_epoch:
        return "bad_epoch";
    case analysis::Error::unsupported_frame:
        return "unsupported_frame";
    case analysis::Error::missing_covariance:
        return "missing_covariance";
    case analysis::Error::invalid_scale:
        return "invalid_scale";
    case analysis::Error::invalid_radius:
        return "invalid_radius";
    }
    return "analysis_failed";
}

/// @brief Apply the unscaled RTN position blocks and a combined radius to the local model.
/// @param[in,out] row Decoded evidence and the resulting geometry and probability.
/// @return Estimate status, including the reason for any missing result.
std::string_view estimate(Row& row) {
    if (!row.radius) return "missing_radius";
    const auto offset = pair::utc_offset(row.source.tca);
    if (!offset) return "tca_outside_utc_table";
    const analysis::Model model{{1., 1.}, encounter::Independent{}, limits, *row.radius};
    const auto result = analysis::estimate(row.source, *offset, model);
    if (!result) return reason(result.error());
    row.geometry = result->geometry;
    if (!result->disk) return pc::error_name(result->disk.error());
    row.local_pc = result->disk->probability;
    if (row.provider_pc) row.difference = *row.local_pc - *row.provider_pc;
    return "estimated";
}

/// @brief Summarize the marginal position scales without assuming inter-object independence.
/// @param body Provider object with an optional covariance.
/// @return Radial, transverse and normal standard deviations in meters.
std::optional<Vec3> sigma(const io::CdmObject& body) {
    if (!body.covariance_si) return {};
    const auto& m = *body.covariance_si;
    return Vec3{std::sqrt(m[0][0]), std::sqrt(m[1][1]), std::sqrt(m[2][2])};
}

/// @brief Preserve component order and full binary64 precision.
/// @param values Vector or matrix row in SI units.
/// @return JSON array.
std::string components(std::span<const double> values) {
    json::List out;
    for (auto x : values)
        out.push_back(number(x));
    return json::list(out);
}

/// @brief Keep the complete input matrix so changes in correlations remain visible.
/// @param body One decoded CDM object.
/// @return JSON object with original identity, state and uncertainty.
std::string object_json(const io::CdmObject& body) {
    const auto scales = sigma(body);
    json::List matrix;
    if (body.covariance_si)
        for (const auto& row : *body.covariance_si)
            matrix.push_back(components(row));
    return obj({{"id", q(body.designator)},
                {"name", q(body.name)},
                {"catalog", q(body.catalog)},
                {"international_designator", q(body.international_designator)},
                {"frame", q(frame(body.frame))},
                {"position_m", components(body.state.position_m)},
                {"velocity_m_s", components(body.state.velocity_m_s)},
                {"covariance_method", q(body.covariance_method)},
                {"provider_scale", scalar(body.covariance_scale)},
                {"covariance_rtn_si", matrix.empty() ? "null" : json::list(matrix)},
                {"sigma_rtn_m", scales ? components(*scales) : "null"}});
}

/// @brief Store provider evidence even when an independent estimate cannot be formed.
/// @param r One CDM and any local result.
/// @return Serialized revision.
std::string row_json(const Row& r) {
    const auto& c = r.source;
    return obj({{"message_id", q(*c.header.message_id)},
                {"originator", q(c.header.originator)},
                {"source_sha256", q(json::hash(c.raw))},
                {"created_utc", q(pair::format_utc(c.header.creation_date))},
                {"tca_utc", q(pair::format_utc(c.tca))},
                {"creation_gap_s", scalar(r.creation_gap)},
                {"gap", flag(r.gap)},
                {"tca_shift_s", scalar(r.tca_shift)},
                {"objects", json::list({object_json(c.objects[0]), object_json(c.objects[1])})},
                {"miss_m", scalar(r.miss)},
                {"miss_token", q(c.miss_token)},
                {"miss_unit", q(c.miss_unit)},
                {"relative_speed_m_s", scalar(c.relative_speed_m_s)},
                {"relative_position_rtn_m",
                 c.relative_position_rtn_m ? components(*c.relative_position_rtn_m) : "null"},
                {"relative_velocity_rtn_m_s",
                 c.relative_velocity_rtn_m_s ? components(*c.relative_velocity_rtn_m_s) : "null"},
                {"provider_hbr_m", scalar(c.hbr_m)},
                {"radius_m", scalar(r.radius)},
                {"provider_pc", scalar(r.provider_pc)},
                {"provider_pc_token", c.pc_token ? q(*c.pc_token) : "null"},
                {"provider_method", c.pc_method ? q(*c.pc_method) : "null"},
                {"status", q(r.status)},
                {"plane", r.geometry ? plane_json(r.geometry->plane) : "null"},
                {"local_miss_m", r.geometry ? number(r.geometry->miss_m) : "null"},
                {"local_relative_speed_m_s", r.geometry ? number(r.geometry->speed_mps) : "null"},
                {"local_tca_offset_s", r.geometry ? number(r.geometry->offset_s) : "null"},
                {"local_pc", scalar(r.local_pc)},
                {"pc_difference", scalar(r.difference)}});
}

/// @brief Write a spreadsheet-friendly summary with empty cells for absent values.
/// @param rows Ordered CDMs and local assessments.
/// @return Header and one record per message.
std::string csv(std::span<const Row> rows) {
    std::ostringstream out;
    out << "message_id,created_utc,tca_utc,creation_gap_s,gap,tca_shift_s,miss_m,"
           "relative_speed_m_s,provider_pc,radius_m,local_miss_m,local_pc,pc_difference,status,"
           "primary_sigma_r_m,primary_sigma_t_m,primary_sigma_n_m,"
           "secondary_sigma_r_m,secondary_sigma_t_m,secondary_sigma_n_m\n";
    for (const auto& r : rows) {
        const auto& c = r.source;
        out << std::quoted(*c.header.message_id, '"', '"') << ','
            << pair::format_utc(c.header.creation_date) << ',' << pair::format_utc(c.tca) << ','
            << cell(r.creation_gap) << ',' << flag(r.gap) << ',' << cell(r.tca_shift) << ','
            << cell(r.miss) << ',' << cell(c.relative_speed_m_s) << ',' << c.pc_token.value_or("")
            << ',' << cell(r.radius) << ',' << (r.geometry ? number(r.geometry->miss_m) : "") << ','
            << cell(r.local_pc) << ',' << cell(r.difference) << ',' << r.status;
        for (const auto& body : c.objects) {
            if (const auto s = sigma(body))
                for (double x : *s)
                    out << ',' << number(x);
            else
                out << ",,,";
        }
        out << '\n';
    }
    return out.str();
}

/// @brief Show provider fields and their units before presenting the separate local estimate.
/// @param[out] out Accumulated console summary.
/// @param row One message and its analysis.
/// @param independent Whether the local calculation was requested.
void print(std::ostream& out, const Row& row, bool independent) {
    const auto& c = row.source;
    out << *c.header.message_id << "   " << c.header.originator << "   created "
        << pair::format_utc(c.header.creation_date) << '\n';
    if (row.creation_gap)
        out << "  Update after " << *row.creation_gap << " s"
            << (row.gap ? " (gap exceeds limit)" : "") << "   TCA shift " << *row.tca_shift
            << " s\n";
    out << "  TCA " << pair::format_utc(c.tca) << "   miss "
        << (row.miss ? number(*row.miss) + " m" : c.miss_token + " " + c.miss_unit);
    if (c.relative_speed_m_s) out << "   relative speed " << *c.relative_speed_m_s << " m/s";
    out << "\n  Provider Pc " << c.pc_token.value_or("unavailable");
    if (c.pc_method) out << " (" << *c.pc_method << ')';
    if (c.hbr_m) out << "   provider HBR " << *c.hbr_m << " m";
    out << '\n';
    for (const auto& b : c.objects) {
        out << "  " << b.catalog << ' ' << b.designator << " (" << b.name << ")   "
            << frame(b.frame) << "   ";
        if (const auto s = sigma(b))
            out << "RTN sigma " << (*s)[0] << " / " << (*s)[1] << " / " << (*s)[2] << " m";
        else
            out << "covariance unavailable";
        if (b.covariance_scale) out << "   unapplied scale " << *b.covariance_scale;
        out << '\n';
    }
    if (!independent) return;
    out << "  Local Pc (independent disk) ";
    if (row.local_pc)
        out << *row.local_pc;
    else
        out << "unavailable (" << row.status << ')';
    if (!row.radius)
        out << "   supply --radius-m";
    else
        out << "   radius " << *row.radius << " m";
    if (row.difference) out << "   local minus provider " << *row.difference;
    if (row.geometry)
        out << "\n  Local miss " << row.geometry->miss_m << " m   TCA correction "
            << row.geometry->offset_s << " s   relative speed " << row.geometry->speed_mps
            << " m/s";
    out << '\n';
}

/// @brief Describe just the requested calculations and the evidence needed for interpretation.
/// @param history Include revision association assumptions.
/// @param o Requested model and display options.
/// @return Selected lines of guidance.
std::vector<std::string> explain(bool history, const Options& o) {
    std::vector<std::string> notes;
    if (!o.explain) return notes;
    if (history)
        notes.emplace_back(
            "Updates follow provider creation time. Verify the pair and TCA identify one "
            "encounter. A time gap alone cannot establish a missing revision.");
    if (o.independent) {
        notes.emplace_back(
            "Local disk Pc uses independent Gaussian errors and the supplied RTN position "
            "covariance blocks without additional scaling. Check any provider scale factors.");
        notes.emplace_back(
            "Use matching GCRF or EME2000 states, both covariances and a combined radius. "
            "Straight-line projection requires at least 1 m/s and at most 1 s of TCA correction.");
        notes.emplace_back("Review radius, covariance conventions and methods before interpreting "
                           "local minus provider Pc.");
    } else
        notes.emplace_back("Provider Pc is optional. Request a local estimate with --independent "
                           "and --radius-m M after checking the model assumptions.");
    return notes;
}

} // namespace

Row read_message(const std::filesystem::path& file, const Options& o, bool history) {
    const auto raw = json::bytes(file);
    const auto first = raw.find_first_not_of(" \t\r\n");
    auto message = first != std::string::npos && raw[first] == '<'
                       ? io::parse_provider_cdm_xml(raw)
                       : io::parse_provider_cdm_kvn(raw);
    if (!message)
        fail(2, file.string() + ":" + std::to_string(message.error().line) + " " +
                    message.error().reason);
    if (history || o.independent) {
        try {
            check_pair(*message);
        } catch (const Diagnostic& d) {
            fail(d.code, file.string() + ": " + d.message);
        }
    }
    Row row{.source = std::move(*message)};
    row.miss = rounded(row.source.miss.evidence());
    if (row.source.pc) row.provider_pc = rounded(row.source.pc->evidence());
    row.radius = o.radius ? o.radius : row.source.hbr_m;
    return row;
}

std::string scalar(std::optional<double> x) {
    return x ? number(*x) : "null";
}

std::string cell(std::optional<double> x) {
    return x ? number(*x) : "";
}

std::string_view frame(io::Frame axes) {
    constexpr std::array names{"GCRF",     "EME2000",  "ITRF",    "ITRF2000",
                               "ITRF2008", "ITRF2014", "ITRF2020"};
    return names.at(static_cast<std::size_t>(axes));
}

std::string plane_json(const pc::Plane& p) {
    return obj({{"mean_m", components(p.mean_m)},
                {"xx_m2", number(p.xx_m2)},
                {"xy_m2", number(p.xy_m2)},
                {"yy_m2", number(p.yy_m2)}});
}

Report cdm_report(std::span<Row> rows, const Options& o, bool history) {
    bool complete = true;
    json::List records;
    for (auto& r : rows) {
        if (o.independent) r.status = estimate(r);
        if (r.gap || (o.independent && !r.local_pc)) complete = false;
        records.push_back(row_json(r));
    }
    json::Object result{{"source", q("cdm")},
                        {"rows", json::list(records)},
                        {"independent", flag(o.independent)},
                        {"radius_m", scalar(o.radius)},
                        {"local_method", o.independent ? q("conjkit.pc.disk") : "null"}};
    if (o.independent) {
        result["min_speed_mps"] = number(limits.min_speed_mps);
        result["max_abs_offset_s"] = number(limits.max_abs_offset_s);
        result["covariance_factors"] = "[1,1]";
    }
    std::ostringstream text;
    if (!o.json) {
        text << std::setprecision(10);
        if (history) text << "CDM history   " << rows.size() << " messages in creation order\n";
        for (const auto& r : rows)
            print(text, r, o.independent);
    }
    return {complete, std::move(result), o.output ? csv(rows) : "", text.str(),
            explain(history, o)};
}
} // namespace conjkit::case_io::revision
