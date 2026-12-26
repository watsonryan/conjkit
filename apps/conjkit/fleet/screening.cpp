/**
 * @file screening.cpp
 * @brief Stage normalized ephemerides by time and stream ordered all-pairs screening results.
 * @author Watson
 */
#include "fleet/screening.hpp"
#include "fleet/index.hpp"
#include "screening/report.hpp"
#include "covariance_json.hpp"
#include "remedy.hpp"
#include "inputs/trajectory.hpp"
#include <zlib.h>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <memory>
#include <sstream>
#include <tuple>
#if defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif

namespace conjkit::case_io::tracss {
namespace {
using namespace json;
using Clock = std::chrono::steady_clock; ///< Monotonic clock for throughput and remaining time.
namespace fs = std::filesystem;
namespace tr = trajectory;

/// @brief Match physical properties by report label, with numeric keys for the TraCSS tables.
/// @param s Fleet input convention.
/// @param id Source label or table entry.
/// @return Key in the radius or volume table.
std::string property_key(const Settings& s, const std::string& id) {
    return s.official ? std::string(pair::decimal_id(id)) : id;
}

/// @brief Read positive decimal half widths or physical radii, allowing a leading decimal point.
/// @param token Unquoted numeric cell.
/// @return Parsed finite value in the original units.
double positive(std::string_view token) {
    double x{};
    std::istringstream in{std::string(token)};
    in.imbue(std::locale::classic());
    if (!(in >> x) || !in.eof() || !(x > 0 && std::isfinite(x)))
        fail(Exit::usage, "expected positive finite half width or radius", Remedy::radii);
    return x;
}

/// @brief Physical assumptions keyed by object, shared by all candidate ephemerides.
/// @param s Locations and shape mode.
/// @return Explicit overrides of per-object metadata.
std::map<std::string, Source> catalog(const Settings& s) {
    std::map<std::string, Source> entries;
    if (!s.radii.empty()) {
        for (const auto& [id, radius] : pair::read_radii(s.radii)) {
            auto [it, unique] = entries.try_emplace(property_key(s, id));
            if (!unique) fail(Exit::usage, "duplicate radius for " + id, Remedy::radii);
            it->second.radius_m = radius;
        }
    }
    if (s.volumes.empty()) return entries;
    std::istringstream input(bytes(s.volumes));
    std::string line;
    bool header = false;
    while (std::getline(input, line)) {
        if (line.ends_with('\r')) line.pop_back();
        if (line.empty() || line.starts_with('#')) continue;
        if (!header) {
            if (line != "id,u_km,v_km,w_km,radius_m")
                fail(Exit::usage, "expected id,u_km,v_km,w_km,radius_m");
            header = true;
            continue;
        }
        std::array<std::string_view, 5> cells;
        std::string_view rest(line);
        for (unsigned i = 0; i < 4; ++i) {
            const auto end = rest.find(',');
            if (end == rest.npos) fail(Exit::usage, "missing volume column");
            cells[i] = rest.substr(0, end);
            rest.remove_prefix(end + 1);
        }
        cells[4] = rest;
        if (cells[0].empty() || rest.contains(',')) fail(Exit::usage, "invalid volume row");
        auto [it, unique] = entries.try_emplace(property_key(s, std::string(cells[0])));
        if (!unique) fail(Exit::usage, "duplicate volume designator");
        auto& def = it->second;
        if (!rest.empty()) def.radius_m = positive(rest);
        if (!cells[1].empty() || !cells[2].empty() || !cells[3].empty()) {
            const Vec3 box{positive(cells[1]) * 1000, positive(cells[2]) * 1000,
                           positive(cells[3]) * 1000};
            def.box_m = box;
            const auto bound = def.enclosing_radius();
            if (!bound) fail(Exit::usage, "volume too large");
            def.bound_m = *bound;
        }
    }
    if (entries.empty()) fail(Exit::usage, "empty volume catalog");
    return entries;
}

/// @brief List trajectories in a stable order and pair covariance sidecars by exact stem.
/// @param s Root and metadata files to exclude.
/// @param[out] ignored Unsupported non-trajectory files.
/// @return One source specification per ephemeris.
std::vector<pair::Object> discover(const Settings& s, std::size_t& ignored) {
    if (!fs::is_directory(s.folder))
        fail(Exit::input, "unavailable ephemeris directory " + s.folder.string());
    std::vector<pair::Object> files;
    std::map<Path, Path> companions;
    for (const auto& entry : fs::recursive_directory_iterator(s.folder)) {
        const auto& path = entry.path();
        if (entry.is_directory() && !entry.is_symlink()) continue;
        if (!entry.is_regular_file())
            fail(Exit::input,
                 "expected a readable regular file in the fleet directory: " + path.string());
        if ((!s.volumes.empty() && fs::equivalent(path, s.volumes)) ||
            (!s.radii.empty() && fs::equivalent(path, s.radii)))
            continue;
        auto ext = path.extension().string();
        for (auto& c : ext)
            if (c >= 'A' && c <= 'Z') c += 'a' - 'A';
        const auto stem = path.stem().string();
        if (ext == ".csv" && stem.ends_with("_cov")) {
            if (!companions.emplace(path.parent_path() / stem.substr(0, stem.size() - 4), path)
                     .second)
                fail(Exit::usage, "duplicate covariance file " + path.string(), Remedy::covariance);
            continue;
        }
        if (ext != ".csv" && ext != ".oem" && ext != ".ocm" && ext != ".kvn" && ext != ".xml") {
            std::ifstream in(path, std::ios::binary);
            if (!in) fail(Exit::input, "cannot read " + path.string());
            char tag[14]{};
            in >> std::ws;
            in.read(tag, sizeof(tag));
            const std::string_view start(tag, in.gcount());
            if (start != "CCSDS_OCM_VERS" && start != "CCSDS_OEM_VERS") {
                if (ext == ".gz" || ext == ".zip" || ext == ".tar")
                    fail(Exit::usage,
                         "extract the ephemeris archive before screening " + path.string());
                ++ignored;
                continue;
            }
        }
        auto& o = files.emplace_back();
        o.ephemeris = path;
        o.frame = s.options.objects[0].frame;
    }
    std::ranges::sort(files, {}, &pair::Object::ephemeris);
    for (auto& file : files) {
        const auto& path = file.ephemeris;
        auto it = companions.find(path.parent_path() / path.stem());
        if (it == companions.end()) continue;
        if (it->second.empty())
            fail(Exit::usage, "ambiguous covariance companion for " + path.string(),
                 Remedy::covariance);
        file.covariance = it->second;
        it->second.clear();
    }
    for (const auto& [stem, path] : companions)
        if (!path.empty())
            fail(Exit::usage, "unpaired covariance " + path.string(), Remedy::covariance);
    if (files.size() < 2) fail(Exit::usage, "fleet requires at least two trajectories");
    return files;
}

/// @brief Private compressed scratch storage. No binary representation crosses a process boundary.
/// @details Keep one original ledger during ingestion and one search tile during screening.
/// Each block includes one extra stencil on either side to classify extrema at knots.
class Tiles {
    /// @brief Index entry for a single source slice.
    struct Block {
        long offset;          ///< Seek position in the anonymous temporary file.
        std::uint32_t source, ///< Index in deterministic source order.
            count,            ///< Number of original arcs including neighboring stencils.
            size;             ///< Compressed payload size in bytes.
    };
    /// @brief Close the scratch file when the tile store is destroyed.
    using FileCloser = decltype([](std::FILE* file) noexcept { std::fclose(file); });

    /// @brief Scratch handle for compressed tiles.
    std::unique_ptr<std::FILE, FileCloser> file_{std::tmpfile()};
    std::vector<Bytef> raw_;        ///< Uncompressed edges and arcs.
    std::vector<Bytef> compressed_; ///< Shared compression buffer.
    static_assert(std::is_trivially_copyable_v<tr::Arc> && std::is_trivially_copyable_v<Instant>);

    /// @brief Append a slice of the normalized source without reducing its precision.
    /// @param source Index of this source.
    /// @param tile Tile on the common timeline.
    /// @param edges Breakpoints of the retained arcs.
    /// @param arcs Interpolation and covariance supports, including boundary neighbors.
    void save(std::size_t source, std::int64_t tile, std::span<const Instant> edges,
              std::span<const tr::Arc> arcs) {
        const auto size = edges.size_bytes() + arcs.size_bytes();
        if (!file_ || size > INT32_MAX || source > UINT32_MAX)
            fail(Exit::output, "fleet scratch storage unavailable or tile too large");
        raw_.resize(size);
        std::memcpy(raw_.data(), edges.data(), edges.size_bytes());
        std::memcpy(raw_.data() + edges.size_bytes(), arcs.data(), arcs.size_bytes());
        uLongf length = compressBound(size);
        compressed_.resize(length);
        const auto offset = std::ftell(file_.get());
        if (offset < 0 ||
            compress2(compressed_.data(), &length, raw_.data(), size, Z_BEST_SPEED) != Z_OK ||
            std::fwrite(compressed_.data(), 1, length, file_.get()) != length)
            fail(Exit::output, "cannot write fleet scratch data, check temporary disk space");
        index[tile].push_back(
            {offset, std::uint32_t(source), std::uint32_t(arcs.size()), std::uint32_t(length)});
        stored += length;
    }

  public:
    std::map<std::int64_t, std::vector<Block>> index; ///< Byte ranges in time and source order.
    std::uint64_t stored{};                           ///< Compressed bytes written.

    /// @brief Partition at tile boundaries without changing the original polynomial segments.
    /// @param source Current source number.
    /// @param ledger One normalized object.
    /// @param width Tile duration in nanoseconds.
    void stage(std::size_t source, const tr::Ledger& ledger, std::int64_t width) {
        const auto edges = ledger.edges();
        const std::span<const tr::Arc> arcs = ledger.tracks()[0].arcs;
        std::optional<std::int64_t> active;
        std::size_t first{}, last{};
        const auto flush = [&] {
            if (!active) return;
            const auto begin = first - (first > 0), end = last + 1 + (last + 1 < arcs.size());
            save(source, *active, edges.subspan(begin, end - begin + 1),
                 arcs.subspan(begin, end - begin));
        };
        for (std::size_t i = 0; i < arcs.size(); ++i) {
            if (arcs[i].status != tr::Status::available) continue;
            const auto stop = tile_of({edges[i + 1].tai_ns - 1}, width);
            for (auto tile = tile_of(edges[i], width); tile <= stop; ++tile) {
                if (active != tile) {
                    flush();
                    first = i;
                    active = tile;
                }
                last = i;
            }
        }
        flush();
    }

    /// @brief Decode one time tile from the private file.
    /// @param blocks Index entries for all sources in this tile.
    /// @return Original interpolation and covariance data for the local search.
    std::vector<Slice> load(const std::vector<Block>& blocks) {
        std::vector<Slice> result;
        result.reserve(blocks.size());
        for (const auto& b : blocks) {
            const std::size_t n = b.count, split = (n + 1) * sizeof(Instant);
            uLongf size = split + n * sizeof(tr::Arc);
            raw_.resize(size);
            compressed_.resize(b.size);
            if (std::fseek(file_.get(), b.offset, SEEK_SET) != 0 ||
                std::fread(compressed_.data(), 1, b.size, file_.get()) != b.size ||
                uncompress(raw_.data(), &size, compressed_.data(), b.size) != Z_OK ||
                size != raw_.size())
                fail(Exit::output, "cannot recover fleet scratch data");
            auto& t = result.emplace_back();
            t.source = b.source;
            t.edges.resize(n + 1);
            t.arcs.resize(n);
            std::memcpy(t.edges.data(), raw_.data(), split);
            std::memcpy(t.arcs.data(), raw_.data() + split, size - split);
        }
        return result;
    }
};

/// @brief Source interval and identity for counting pairs with positive common duration.
struct Span {
    Instant begin;      ///< First usable epoch after clipping.
    Instant end;        ///< Last usable epoch after clipping.
    std::size_t source; ///< Stable file identity.
};

/// @brief Positive-duration overlaps and missing time coverage among eligible file pairs.
struct PairCounts {
    std::size_t pairs{};            ///< Overlaps before spatial filtering.
    std::size_t no_overlap_pairs{}; ///< Pairs with no shared interval, including touching spans.
};

/// @brief Count earlier sources that can pair with a newly admitted file.
struct Population {
    std::size_t all{};       ///< All earlier sources in this population.
    std::size_t primaries{}; ///< Earlier sources with a directional volume.

    /// @brief Add a source to this population.
    /// @param src Screened source with its assigned volume.
    void add(const Source& src) {
        ++all;
        primaries += src.box_m.has_value();
    }
};

/// @brief Count screened and disjoint file pairs without enumerating every pair.
/// @param spans All nominal file ranges, before accounting for interior gaps.
/// @param roster IDs and volume assignments.
/// @param boxes Whether a pair needs at least one mapped volume.
/// @return Counts excluding same-object alternatives and pairs of secondary-only sources.
PairCounts eligible(std::vector<Span>& spans, const std::vector<Source>& roster, bool boxes) {
    std::ranges::sort(spans, {}, &Span::begin);
    std::multimap<Instant, std::size_t> active;
    std::vector<Population> seen_by_group(roster.size()), expired_by_group(roster.size());
    Population seen, expired;
    PairCounts counts;
    for (const auto& span : spans) {
        while (!active.empty() && active.begin()->first <= span.begin) {
            const auto& src = roster[active.begin()->second];
            expired.add(src);
            expired_by_group[*src.group].add(src);
            active.erase(active.begin());
        }
        const auto& src = roster[span.source];
        const auto peers = [&](const Population& total, const Population& same) {
            return boxes && !src.box_m ? total.primaries - same.primaries : total.all - same.all;
        };
        const auto missed = peers(expired, expired_by_group[*src.group]);
        counts.no_overlap_pairs += missed;
        counts.pairs += peers(seen, seen_by_group[*src.group]) - missed;
        active.emplace(span.end, span.source);
        seen.add(src);
        seen_by_group[*src.group].add(src);
    }
    return counts;
}

/// @brief Identify alternate trajectories even when only one produced a conjunction.
/// @param roster All admitted files, in stable path order.
/// @return Relative paths for each repeated TraCSS comparison key.
Object alternatives(const std::vector<Source>& roster) {
    std::map<std::string_view, std::size_t> counts;
    for (const auto& src : roster)
        ++counts[pair::decimal_id(src.id)];
    std::map<std::string_view, List> files;
    for (const auto& src : roster) {
        const auto key = pair::decimal_id(src.id);
        if (counts.at(key) > 1) files[key].push_back(q(src.file));
    }
    Object result;
    for (const auto& [key, paths] : files)
        result.emplace(key, list(paths));
    return result;
}

/// @brief Return peak resident memory as bytes on supported hosts.
/// @return JSON integer or null when the host has no supported measurement.
std::string peak_memory() {
#if defined(__APPLE__) || defined(__linux__)
    rusage peak{};
    if (getrusage(RUSAGE_SELF, &peak) == 0) {
#if defined(__APPLE__)
        return std::to_string(peak.ru_maxrss);
#else
        return std::to_string(peak.ru_maxrss * 1024LL);
#endif
    }
#endif
    return "null";
}

/// @brief Report whole percentage changes and an estimated remaining phase duration.
struct Progress {
    bool enabled;                           ///< Allow progress on standard error.
    std::string_view phase;                 ///< Current ingestion or search phase.
    Clock::time_point start = Clock::now(); ///< Start of this phase.
    std::size_t last{};                     ///< Last whole percentage emitted.

    /// @brief Emit at most one message per percentage point.
    /// @param done Completed files or time tiles.
    /// @param count Number of planned files or tiles.
    void update(std::size_t done, std::size_t count) {
        if (!enabled || !done || !count || 100 * done / count <= last) return;
        last = 100 * done / count;
        const auto seconds = std::chrono::duration<double>(Clock::now() - start).count();
        std::cerr << phase << " " << last << "% (" << done << "/" << count << "), ETA "
                  << std::llround(seconds * double(count - done) / double(done)) << " s\n";
    }
};
} // namespace

Object screen_fleet(const Settings& settings, const std::function<void(const Event&)>& out) {
    const auto start = Clock::now();
    const auto& o = settings.options;
    const bool boxes = !settings.volumes.empty();
    const auto metadata = catalog(settings);
    std::size_t ignored{}, clipped{}, outside{}, stale{}, unavailable{}, refined{}, unresolved{};
    auto files = discover(settings, ignored);
    std::optional<bool> relative;
    std::optional<ReferenceFrame> frame;
    const auto epoch = settings.official ? pair::absolute_utc(o.window.start) : Instant{};
    Tiles tiles;
    std::vector<Source> roster;
    std::vector<Span> spans;
    std::vector<pair::IdentityKeys> identities;
    List issues;
    digest::Sha256 inputs;
    Progress reading{settings.progress, "Ingest"};
    double bound = boxes ? 0. : o.request.sphere.radius_m;
    for (std::size_t i = 0; i < files.size(); ++i) {
        auto& file = files[i];
        const auto path = file.ephemeris.lexically_relative(settings.folder).generic_string();
        const auto p = pair::read_product(file, file.ephemeris.stem().string());
        if ((relative && *relative != p.relative) || (frame && *frame != p.frame))
            fail(Exit::usage, "mixed time conventions or inertial frames at " + path,
                 Remedy::frame);
        relative = p.relative;
        frame = p.frame;
        Source src;
        const auto properties = metadata.find(property_key(settings, p.id));
        if (properties != metadata.end()) src = properties->second;
        src.id = p.id;
        src.file = path;
        if (settings.radius) src.radius_m = settings.radius;
        if (!boxes) src.bound_m = bound;
        const auto spec =
            obj({{"file", q(path)},
                 {"id", q(p.id)},
                 {"digest", q(digest::hex(p.provenance))},
                 {"radius_m", src.radius_m ? number(*src.radius_m) : "null"},
                 {"box_m", src.box_m ? list({number((*src.box_m)[0]), number((*src.box_m)[1]),
                                             number((*src.box_m)[2])})
                                     : "null"}}) +
            "\n";
        inputs.update(std::as_bytes(std::span(spec)));
        const auto issue = [&](std::string_view why) {
            if (issues.size() < 32) issues.push_back(obj({{"file", q(path)}, {"reason", q(why)}}));
        };
        if (settings.official) {
            if (p.relative || !p.od_epoch)
                fail(Exit::usage, "--tracss requires absolute OCM data with OD_EPOCH in " + path);
            constexpr std::int64_t limit = 14LL * 86400 * 1000000000;
            if (p.od_epoch->tai_ns <= epoch.tai_ns - limit ||
                p.od_epoch->tai_ns >= epoch.tai_ns + limit) {
                ++stale;
                issue("od_epoch_outside_limit");
                reading.update(i + 1, files.size());
                continue;
            }
        }
        try {
            const auto data = pair::normalize_single(p, o.max_gap, o.window);
            // Only an explicit row with three blank widths is secondary-only.
            if (boxes && properties == metadata.end())
                fail(Exit::usage,
                     "missing --volumes row for " + p.id + " (" + path +
                         "). Leave all three widths blank for a secondary-only object.");
            if (!src.radius_m && (!settings.radii.empty() || o.require_pc))
                fail(Exit::usage, "missing radius for " + p.id + " (" + path + ")", Remedy::radii);
            if (!data.full) {
                ++clipped;
                issue("window_clipped");
            }
            const auto edges = data.ledger.edges();
            const auto& arcs = data.ledger.tracks()[0].arcs;
            for (std::size_t j = 0; j < arcs.size(); ++j) {
                if (arcs[j].status == tr::Status::available) continue;
                ++unavailable;
                if (issues.size() < 32)
                    issues.push_back(
                        obj({{"file", q(path)},
                             {"begin_ns", integer(edges[j].tai_ns)},
                             {"end_ns", integer(edges[j + 1].tai_ns)},
                             {"reason", q(trajectory::status_reason(arcs[j].status))}}));
            }
            tiles.stage(roster.size(), data.ledger, settings.tile_ns);
            spans.push_back({edges.front(), edges.back(), roster.size()});
        } catch (const Diagnostic& d) {
            if (d.code != Exit::incomplete) throw;
            ++outside;
            issue("outside_window");
            reading.update(i + 1, files.size());
            continue;
        }
        bound = std::max(bound, src.bound_m);
        if (p.identity.format == pair::ProductFormat::csv)
            identities.push_back({"CSV", p.id, {}});
        else
            identities.push_back(p.identity.keys(settings.official));
        roster.push_back(std::move(src));
        reading.update(i + 1, files.size());
    }
    const auto groups = pair::identity_groups(identities);
    std::map<std::string, std::size_t> labels;
    std::vector<double> radii(roster.size());
    std::size_t objects{};
    for (std::size_t i = 0; i < roster.size(); ++i) {
        auto& src = roster[i];
        src.group = groups[i];
        if (labels.emplace(property_key(settings, src.id), groups[i]).first->second != groups[i])
            fail(Exit::usage,
                 "ambiguous fleet object ID " + src.id + " identifies different groups");
        objects += groups[i] == i;
        radii[groups[i]] = std::max(radii[groups[i]], src.radius_m.value_or(0.));
    }
    double largest{}, second{};
    for (double radius : radii) {
        if (radius > largest) {
            second = largest;
            largest = radius;
        } else
            second = std::max(second, radius);
    }
    if (!boxes && largest + second > bound)
        fail(Exit::usage, "combined radii exceed the screening radius", Remedy::radii);
    if (boxes && !roster.empty() && bound == 0.)
        fail(Exit::usage, "no screened object has a volume");
    if (boxes && objects > 1) {
        for (const auto& src : roster) {
            if (!src.box_m) continue;
            // An enclosing sphere cannot guarantee that every face clears the contact radius.
            const auto peer = radii[*src.group] == largest ? second : largest;
            if (src.radius_m.value_or(0.) + peer > std::ranges::min(*src.box_m))
                fail(Exit::usage,
                     "combined radii exceed a screening half width for " + src.id + " (" +
                         src.file + ")",
                     Remedy::radii);
        }
    }
    const auto [pairs, no_overlap] = eligible(spans, roster, boxes);
    if (no_overlap)
        issues.push_back(
            obj({{"reason", q("no_time_overlap")}, {"pairs", std::to_string(no_overlap)}}));
    if (!pairs && issues.size() < 32) issues.push_back(obj({{"reason", q("no_eligible_pair")}}));
    std::size_t events{}, directions{}, pc_count{}, remediated{};
    std::array<std::size_t, 10> bins{};
    std::map<pair_screen::Reason, std::size_t> reasons;
    List sample;
    const auto publish = [&](const Event& e) {
        out(e);
        ++events;
        directions += e.criteria[0] + e.criteria[1];
        if (e.pc)
            ++pc_count;
        else
            ++reasons[e.pc_reason];
        if (e.covariance_audit && e.covariance_audit->remediated) ++remediated;
        const auto bin = std::min(double(bins.size() - 1), e.miss_m / bound * bins.size());
        ++bins[static_cast<std::size_t>(bin)];
        if (sample.size() < 100)
            sample.push_back(obj({{"obj1", q(e.ids[0])},
                                  {"obj2", q(e.ids[1])},
                                  {"tca", q(pair::timestamp(e.tca, *relative))},
                                  {"miss_m", number(e.miss_m)},
                                  {"speed_mps", number(e.speed_mps)},
                                  {"pc", e.pc ? number(*e.pc) : "null"},
                                  {"covariance", covariance_json(e.covariance_audit)},
                                  {"pc_reason", q(reason_name(e.pc_reason))}}));
    };
    Progress searching{settings.progress, "Screen"};
    std::size_t done{};
    std::vector<Event> pending;
    const auto order = [](const Event& e) { return std::tie(e.tca, e.ids, e.files); };
    for (const auto& [tile, blocks] : tiles.index) {
        if (blocks.size() > 1) {
            auto batch = search(settings, roster, tiles.load(blocks), tile);
            refined += batch.refined;
            unresolved += batch.unresolved;
            for (const auto& issue : batch.issues)
                if (issues.size() < 64) issues.push_back(issue);
            const auto old = pending.size();
            pending.insert(pending.end(), std::make_move_iterator(batch.events.begin()),
                           std::make_move_iterator(batch.events.end()));
            std::ranges::inplace_merge(pending, pending.begin() + old, {}, order);
        }
        // A minimum can occur in a later tile than the start of its original overlap.
        const auto cutoff = std::ranges::find_if(
            pending, [&](const auto& e) { return tile_of(e.tca, settings.tile_ns) > tile; });
        for (auto it = pending.begin(); it != cutoff; ++it)
            publish(*it);
        pending.erase(pending.begin(), cutoff);
        searching.update(++done, tiles.index.size());
    }
    for (const auto& e : pending)
        publish(e);
    const bool complete = pairs && !no_overlap && !unresolved && !unavailable &&
                          (!o.window.require_full || (!clipped && !outside)) &&
                          (!o.require_pc || events == pc_count);
    List histogram;
    for (std::size_t i = 0; i < bins.size(); ++i)
        histogram.push_back(obj({{"upper_m", number(bound * (double(i + 1) / bins.size()))},
                                 {"count", std::to_string(bins[i])}}));
    Object pc_reasons, advice;
    for (const auto& [reason, count] : reasons) {
        const std::string name{reason_name(reason)};
        pc_reasons[name] = std::to_string(count);
        if (o.explain) advice[name] = q(pair::advice(remedy_of(reason)));
    }
    const auto seconds = std::chrono::duration<double>(Clock::now() - start).count();
    return {{"schema", q("conjkit.fleet.v1")},
            {"complete", flag(complete)},
            {"inputs_sha256", q(digest::hex(inputs.finish()))},
            {"frame", q(*frame == ReferenceFrame::gcrf ? "GCRF" : "EME2000")},
            {"relative", flag(*relative)},
            {"start", q(o.window.start)},
            {"stop", q(o.window.stop)},
            {"require_full_coverage", flag(o.window.require_full)},
            {"tracss", flag(settings.official)},
            {"source_files", std::to_string(files.size())},
            {"sources", std::to_string(roster.size())},
            {"objects", std::to_string(objects)},
            {"alternative_files", obj(alternatives(roster))},
            {"pairs", std::to_string(pairs)},
            {"no_overlap_pairs", std::to_string(no_overlap)},
            {"ignored_files", std::to_string(ignored)},
            {"clipped", std::to_string(clipped)},
            {"outside_window", std::to_string(outside)},
            {"excluded_od_age", std::to_string(stale)},
            {"unavailable_intervals", std::to_string(unavailable)},
            {"refined_intervals", std::to_string(refined)},
            {"unresolved", std::to_string(unresolved)},
            {"issues", list(issues)},
            {"screen_radius_m", boxes ? "null" : number(bound)},
            {"uniform_radius_m", settings.radius ? number(*settings.radius) : "null"},
            {"max_gap_s", number(double(o.max_gap.count()) / 1.e9)},
            {"min_speed_mps", number(o.request.minimum_speed_mps)},
            {"independent", flag(o.request.independent)},
            {"require_pc", flag(o.require_pc)},
            {"pc_method", o.request.method ? q(pair::method_id(*o.request.method)) : "null"},
            {"covariance_policy", q(policy_name(o.request.covariance_policy))},
            {"pc_available", std::to_string(pc_count)},
            {"pc_remediated", std::to_string(remediated)},
            {"pc_unavailable", obj(pc_reasons)},
            {"advice", obj(advice)},
            {"events", std::to_string(events)},
            {"directional_events", std::to_string(directions)},
            {"sample", list(sample)},
            {"miss_histogram", list(histogram)},
            {"elapsed_s", number(seconds)},
            {"events_per_s", seconds > 0 ? number(events / seconds) : "null"},
            {"peak_rss_bytes", peak_memory()},
            {"jobs", std::to_string(settings.jobs)},
            {"tile_ns", integer(settings.tile_ns)},
            {"scratch_bytes", std::to_string(tiles.stored)}};
}
} // namespace conjkit::case_io::tracss
