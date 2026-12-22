/**
 * @file ensemble.cpp
 * @brief Normalize externally sampled pairs on the requested observation interval.
 * @author Watson
 */
#include "probability/ensemble.hpp"
#include "screening/options.hpp"
#include "json.hpp"
#include "inputs/trajectory.hpp"
#include "yaml_fields.hpp"
#include <map>
#include <set>

namespace conjkit::case_io::pair {
namespace {
namespace fs = std::filesystem;
namespace mc = trajectory_mc;
using Paths = std::array<fs::path, 2>; ///< Primary and secondary files of one draw.

/// @brief Retain only file references and comparable identity fields between draws.
struct EnsembleReader {
    std::vector<Paths> paths;      ///< Resolved paths in manifest order.
    std::array<Object, 2> objects; ///< Per-role labels and frame requirements.
    std::chrono::nanoseconds gap;  ///< Maximum accepted original sample spacing.
    Window window;                 ///< Requested interval before checking support.
    std::size_t next{};            ///< Zero-based index of the next draw.
    std::optional<std::pair<bool, ReferenceFrame>> basis{}; ///< Time origin and axes.
    std::vector<IdentityKeys> keys{}; ///< Provider identifiers in alternating roles.

    /// @brief Retain per-role identity evidence even when later draws supply a missing ID.
    /// @param product Decoded trajectory.
    /// @param role Manifest column, the only identity evidence for CSV.
    void remember(const Product& product, std::string_view role) {
        if (product.identity.format == ProductFormat::csv)
            keys.push_back({"csv", std::string(role), {}});
        else
            keys.push_back(product.identity.keys());
    }

    /// @brief Require the same physical objects, time convention and axes for all draws.
    /// @param files Paired source paths for this realization.
    /// @return Complete requested interval or a coverage error if clipping would be necessary.
    std::expected<trajectory::Ledger, mc::Error> load(const Paths& files) {
        auto pair = objects;
        pair[0].ephemeris = files[0];
        pair[1].ephemeris = files[1];
        const auto a = read_product(pair[0], "A"), b = read_product(pair[1], "B");
        const std::pair current{a.relative, a.frame};
        if (basis && *basis != current)
            json::fail(Exit::usage,
                       "ensemble trials must share a time convention and reference frame",
                       Remedy::frame);
        basis = current;
        remember(a, "primary");
        remember(b, "secondary");
        auto inputs = normalize_pair(a, b, gap, nullptr, window);
        if (!inputs.full || (window.start.empty() && a.first != b.first) ||
            (window.stop.empty() && a.last != b.last))
            return std::unexpected(mc::Error::incomplete_coverage);
        return std::move(inputs.ledger);
    }

    /// @brief Keep missing trials in the denominator and reject contradictory identities.
    /// @param draw Next manifest index. External draws need no random variates.
    /// @return One normalized pair or an explicit per-trial failure.
    std::expected<trajectory::Ledger, mc::Error> operator()(const mc::Draw& draw) {
        if (draw.index != next || next >= paths.size())
            return std::unexpected(mc::Error::source_failure);
        const auto& files = paths[next++];
        std::expected<trajectory::Ledger, mc::Error> result =
            std::unexpected(mc::Error::incomplete_coverage);
        try {
            result = load(files);
        } catch (const Diagnostic& d) {
            if (d.code != Exit::input && d.code != Exit::incomplete) throw;
        }
        if (next == paths.size()) {
            // Resolve links between provider and international IDs across all trials.
            const auto groups = identity_groups(keys);
            for (std::size_t i = 0; i < groups.size(); ++i)
                if (groups[i] != i % 2)
                    json::fail(Exit::usage,
                               "ensemble trials must identify the same ordered object pair");
        }
        return result;
    }
};
} // namespace

std::optional<bool> Ensemble::relative() const {
    const auto* reader = source.target<EnsembleReader>();
    if (!reader || !reader->basis) return std::nullopt;
    return reader->basis->first;
}

Ensemble read_ensemble(const std::filesystem::path& manifest, const Options& o) {
    const yaml::Document doc(manifest.string(), json::bytes(manifest));
    doc.root.object({"trials"});
    const auto& trials = doc.root["trials"].list();
    if (trials.empty()) doc.root["trials"].fail("empty ensemble");
    if (trials.size() > sampling::max_shard_trials)
        doc.root["trials"].fail("ensemble exceeds the fixed trial limit");
    std::set<std::string> ids;
    std::set<Paths> pairs;
    std::map<fs::path, std::size_t> roles;
    Ensemble result;
    EnsembleReader reader{{}, o.objects, o.max_gap, o.window};
    result.ids.reserve(trials.size());
    reader.paths.reserve(trials.size());
    for (const auto& item : trials) {
        item.object({"id", "primary", "secondary"});
        const auto& id = item["id"].text();
        if (!ids.emplace(id).second) item["id"].fail("duplicate trial ID");
        Paths files{item["primary"].text(), item["secondary"].text()};
        std::error_code ec;
        for (std::size_t i = 0; i < files.size(); ++i) {
            auto& path = files[i];
            path = manifest.parent_path() / path;
            auto resolved = fs::weakly_canonical(path, ec);
            if (!ec) path = std::move(resolved);
            if (roles.emplace(path, i).first->second != i)
                item.fail("a trajectory cannot serve as both primary and secondary");
        }
        if (fs::equivalent(files[0], files[1], ec)) item.fail("two distinct files are required");
        if (!pairs.insert(files).second) item.fail("duplicate trajectory pair");
        result.ids.push_back(id);
        reader.paths.push_back(std::move(files));
    }
    result.source = std::move(reader);
    return result;
}
} // namespace conjkit::case_io::pair
