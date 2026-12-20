/**
 * @file main.cpp
 * @brief Compose the study input, directory and report adapters for the host command line.
 * @author Watson
 */
#include "reports.hpp"
#include "publication.hpp"
#include "screen.hpp"
#include "commands.hpp"
#include "messages.hpp"
#include "viewer.hpp"
#include "geometry.hpp"
#include "fleet.hpp"
#include <iostream>

namespace conjkit::case_io {
namespace {
using namespace json;
namespace st = study;

/// @brief Check syntax before reading files or starting any work.
/// @param args Exact argument tokens without executable name.
/// @return Command exit code.
int invoke(const std::vector<std::string>& args) {
    const auto size = args.size();
    if (size == 1 && (args.front() == "--version" || args.front() == "-V")) {
        std::cout << version(true) << '\n';
        return 0;
    }
    if (size && (args[0] == "demo" || args[0] == "init")) return example(args);
    if (size && (args[0] == "fleet" || args[0] == "benchmark"))
        return tracss::run(args[0] == "benchmark", std::span(args).subspan(1));
    if (size && (args[0] == "cdm" || args[0] == "history"))
        return messages(args.front(), std::span(args).subspan(1));
    if (size && (args[0] == "closest" || args[0] == "inspect"))
        return pair::geometry(args.front(), std::span(args).subspan(1));
    if (size && (args[0] == "screen" || args[0] == "pc" || args[0] == "catalog" ||
                 args[0] == "compare-trajectories"))
        return pair::run(args.front(), std::span(args).subspan(1));
    if (size == 2 && args[0] == "methods" && (args[1] == "--help" || args[1] == "--markdown")) {
        std::cout << reports::method_help(args[1] == "--markdown");
        return 0;
    }
    if (size == 2 && args[0] == "methods" && args[1] == "--json") {
        std::cout << reports::capabilities() << '\n';
        return 0;
    }
    if ((size == 3 && args[0] == "validate" && args[2] == "--json") ||
        ((size == 4 || (size == 5 && args[4] == "--stream")) && args[0] == "run" &&
         args[2] == "--out")) {
        auto c = read(args[1]);
        if (!c) throw c.error();
        st::PreparationIssue issue;
        auto p = st::prepare(std::move(c->spec), &issue);
        if (!p) {
            std::string message{st::error_name(p.error())};
            message += " input=" + std::string(issue.input);
            if (issue.object) message += " object=" + std::to_string(*issue.object);
            if (issue.epoch) message += " tai_ns=" + std::to_string(issue.epoch->tai_ns);
            fail(p.error() == st::Error::unavailable_revision ? 3 : 2, message);
        }
        if (args[0] == "validate") {
            std::cout << obj(manifest(*c, *p)) << '\n';
            return 0;
        }
        const auto receipt = run(*c, *p, args[3], size == 5);
        std::cout << obj({{"complete", flag(receipt.work.complete())},
                          {"scientific_sha256", q(receipt.scientific)},
                          {"rows", std::to_string(receipt.work.attempts)}})
                  << '\n';
        return receipt.work.complete() ? 0 : 4;
    }
    if (size == 5 && args[0] == "verify" && args[2] == "--reference" && args[4] == "--json") {
        auto run = load(args[1]);
        const auto result = reports::verify(run, parse(bytes(args[3])));
        std::cout << result.json << '\n';
        if (!result.values_passed) return 5;
        return result.coverage_complete ? 0 : 4;
    }
    if (size == 4 && args[0] == "compare" && args[3] == "--json") {
        std::cout << reports::compare(load(args[1]), load(args[2])) << '\n';
        return 0;
    }
    if (size == 4 && args[0] == "render" && args[2] == "--out") {
        auto html = render_report(args[1]);
        Publication(args[3]).commit({{"index.html", std::move(html)}}, false);
        return 0;
    }
    if (size == 8 && args[0] == "assess" && args[2] == "--policy" && args[4] == "--as-of" &&
        args[6] == "--out") {
        reassess(load(args[1]), args[3], args[5], args[7]);
        return 0;
    }
    if (size == 2 && args[0] == "render" && args[1] == "--help") {
        std::cout << "conjkit render DIR --out NEW_DIR [--open]     Render a saved study, "
                     "trajectory or CDM report\n";
        return 0;
    }
    if (size == 1 && (args[0] == "--help" || args[0] == "-h")) {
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
        return 0;
    }
    fail(2, "invalid arguments, use conjkit --help");
}
} // namespace

/// @brief Translate adapter diagnostics and unexpected I/O errors to process exit codes.
/// @param arguments Raw command arguments without the program name.
/// @return Stable process status.
int dispatch(std::span<char*> arguments) noexcept {
    bool explain = false;
    try {
        Command command({arguments.begin(), arguments.end()});
        explain = command.explain;
        if (command.quiet) std::cout.setstate(std::ios::failbit);
        const auto status = invoke(command.args);
        if (!command.open.empty() && (status == 0 || status == 4 || status == 5))
            open_report(command.open);
        return status;
    } catch (const Diagnostic& e) {
        json::Object error{{"code", std::to_string(e.code)}, {"error", json::q(e.message)}};
        if (explain) error["advice"] = json::q(pair::advice(e.message));
        std::cerr << json::obj(error) << '\n';
        return e.code;
    } catch (const std::exception& e) {
        std::cerr << "internal or output failure: " << e.what() << '\n';
        return 6;
    } catch (...) {
        std::cerr << "unknown internal failure\n";
        return 6;
    }
}
} // namespace conjkit::case_io

/// @brief Invoke the host application without exposing parser dependencies to the libraries.
/// @param argc Number of arguments including the program.
/// @param argv UTF-8 command and file names.
/// @return Status of the requested operation.
int main(int argc, char** argv) {
    return conjkit::case_io::dispatch({argv + 1, static_cast<std::size_t>(argc - 1)});
}
