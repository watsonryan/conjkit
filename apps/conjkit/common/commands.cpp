/**
 * @file commands.cpp
 * @brief Print program information and run examples without a source checkout.
 * @author Watson
 */
#include "common/commands.hpp"
#include "common/configuration.hpp"
#include "publication.hpp"
#include "resources.hpp"
#include "revision.hpp"
#include "screening/screen.hpp"
#include <conjkit/methods.hpp>
#include <iostream>
#include <random>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

namespace conjkit::case_io {
namespace {
using json::fail;
using json::Path;
using namespace std::string_literals;

/// @brief Editable settings for direct files from the initializer.
constexpr auto defaults = R"(# @file conjkit.yaml
# @brief Settings for the bundled synthetic pair. Review before reuse.
# @author Watson
defaults:
  screen_radius_m: 100
  primary_radius_m: 2
  secondary_radius_m: 3
  independent: true
  max_gap_s: 10
screen:
  pc_method: disk
pc:
  methods: foster,elrod,disk
catalog:
  sort: pc
  jobs: 2
)";
/// @brief Publish the sample inputs together without replacing an existing file.
/// @param path Fresh directory for the synthetic pair and configuration files.
void initialize(const Path& path) {
    Publication(path).commit({{"encounter.yaml", resources::encounter},
                              {"A.oem", resources::primary},
                              {"B.oem", resources::secondary},
                              {"conjkit.yaml", defaults}},
                             false);
}
} // namespace

std::string version(bool identify_binary) {
    auto value = "conjkit "s + resources::build;
    if (!identify_binary) return value;
    Path executable;
#ifdef __APPLE__
    std::uint32_t length{};
    _NSGetExecutablePath(nullptr, &length);
    std::vector<char> path(length);
    if (length && _NSGetExecutablePath(path.data(), &length) == 0) executable = path.data();
#elif defined(__linux__)
    executable = "/proc/self/exe";
#endif
    if (!executable.empty()) {
        try {
            return value + "\nSHA-256 " + json::hash(json::bytes(executable));
        } catch (const Diagnostic&) {
            // Execution may be allowed without permission to read the installed file.
        }
    }
    return value + "\nExecutable digest unavailable";
}

Exit example(const Args& tokens) {
    Args args(tokens.begin() + 1, tokens.end());
    const bool demo = tokens.front() == "demo";
    if (args.size() == 1 && (args.front() == "--help" || args.front() == "-h")) {
        std::cout
            << "conjkit init [NEW_DIR]     Write editable OEM, pair and defaults files\n"
               "conjkit demo [--out NEW_DIR] [--open] [--json]   Run the synthetic encounter\n";
        return Exit::success;
    }
    const bool machine = take(args, "--json");
    Path target = "conjkit-example";
    if (args.size() == 2 && args[0] == "--out")
        target = argument(args, args.begin());
    else if (!demo && args.size() == 1 && !args[0].starts_with("--"))
        target = args.front();
    else if (demo || !args.empty())
        fail(Exit::usage, "see conjkit init --help or conjkit demo --help");
    if (!demo) {
        initialize(target);
        if (machine)
            std::cout << json::obj({{"directory", json::q(target.string())}}) << '\n';
        else
            std::cout << "Run conjkit screen \"" << (target / "encounter.yaml").string() << "\"\n";
        return Exit::success;
    }
    const auto tmp = std::filesystem::temp_directory_path() /
                     ("conjkit-demo-" + std::to_string(std::random_device{}()));
    initialize(tmp);
    /// @brief Own only the private inputs created by this invocation.
    struct Scratch {
        const Path& dir; ///< Temporary synthetic files.
        ~Scratch() {
            std::error_code ec;
            std::filesystem::remove_all(dir, ec);
        }
    } cleanup{tmp};
    Args request{(tmp / "encounter.yaml").string(), "--out", target.string(), "--html"};
    if (machine) request.emplace_back("--json");
    return pair::run("screen", request);
}

void help() {
    std::cout
        << version()
        << "\n\n"
           "conjkit init [NEW_DIR]     Create editable inputs and command defaults\n"
           "conjkit demo [--out NEW_DIR] [--open]    Run an offline example\n"
           "conjkit inspect --help    Check epochs, sampling, frame and uncertainty\n"
           "conjkit closest --help    Find the minimum separation without a screen radius\n"
           "conjkit cdm --help        Check a provider message and recompute local Pc\n"
           "conjkit history --help    Compare revisions of the same encounter\n"
        << "conjkit screen --help     Screen two trajectories from CSV, OEM, OCM or a YAML "
           "pair "
           "file\n"
           "conjkit catalog --help    Screen a trajectory against a directory of tracks\n"
           "conjkit fleet --help      Find local minima for all pairs in a directory\n"
           "conjkit benchmark tracss --help    Compare a fleet run to a CSieve key\n"
           "conjkit compare-trajectories --help    Compare two paths against the same tracks\n"
           "conjkit pc --help         Compute local Pc, sample contact or count expected "
           "entries\n"
        << "conjkit methods --help    List " << methods::registry().size()
        << " native and reference methods\n"
           "conjkit methods --json\nconjkit methods --markdown\n"
           "conjkit validate CASE --json     Check inputs without running estimators\n"
           "conjkit run CASE --out DIR [--stream]  Save results in a new directory\n"
           "conjkit compare DIR_A DIR_B --json\nconjkit assess DIR --policy FILE --as-of UTC "
           "--out NEW_DIR\n"
           "conjkit render DIR --out NEW_DIR [--open]\nconjkit verify DIR --reference FILE "
           "--json\n"
           "\nUse --version for build identity, --quiet to suppress routine text.\n"
           "Trajectory and CDM options include --config FILE and --explain.\n"
           "Use --out DIR --open for trajectory screens, fleet, benchmark, cdm and history.\n"
           "\nCASE is a YAML file. Exit 4 indicates missing required work in run or verify.\n"
           "Exit 5 means at least one reference comparison failed.\n";
}
} // namespace conjkit::case_io
