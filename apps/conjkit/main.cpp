/**
 * @file main.cpp
 * @brief Compose the study input, directory and report adapters for the host command line.
 * @author Watson
 */
#include "reports.hpp"
#include "publication.hpp"
#include "screen.hpp"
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
        return result.passed ? 0 : 5;
    }
    if (size == 4 && args[0] == "compare" && args[3] == "--json") {
        std::cout << reports::compare(load(args[1]), load(args[2])) << '\n';
        return 0;
    }
    if (size == 4 && args[0] == "render" && args[2] == "--out") {
        auto html = reports::render(load(args[1]));
        Publication(args[3]).commit({{"index.html", std::move(html)}}, false);
        return 0;
    }
    if (size == 8 && args[0] == "assess" && args[2] == "--policy" && args[4] == "--as-of" &&
        args[6] == "--out") {
        reassess(load(args[1]), args[3], args[5], args[7]);
        return 0;
    }
    if (size == 1 && (args[0] == "--help" || args[0] == "-h")) {
        std::cout
            << "conjkit screen --help     Screen two trajectories from CSV, OEM or a YAML pair "
               "file\n"
               "conjkit catalog --help    Screen a trajectory against a directory of tracks\n"
               "conjkit compare-trajectories --help    Compare two paths against the same tracks\n"
               "conjkit pc --help         Compare local 2D Pc methods at each encounter\n"
            << "conjkit methods --help    List " << methods::registry().size()
            << " native and reference methods\n"
               "conjkit methods --json\nconjkit methods --markdown\n"
               "conjkit validate CASE --json     Check inputs without running estimators\n"
               "conjkit run CASE --out DIR [--stream]  Save results in a new directory\n"
               "conjkit compare DIR_A DIR_B --json\nconjkit assess DIR --policy FILE --as-of UTC "
               "--out NEW_DIR\n"
               "conjkit render DIR --out NEW_DIR\nconjkit verify DIR --reference FILE --json\n"
               "\nCASE is a YAML file. Exit 4 leaves an incomplete run for review.\n"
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
    try {
        return invoke({arguments.begin(), arguments.end()});
    } catch (const Diagnostic& e) {
        std::cerr << json::obj({{"code", std::to_string(e.code)}, {"error", json::q(e.message)}})
                  << '\n';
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
