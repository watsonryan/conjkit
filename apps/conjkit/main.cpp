/**
 * @file main.cpp
 * @brief Dispatch CLI commands and translate diagnostics into process exit codes.
 * @author Watson
 */
#include "common/commands.hpp"
#include "common/configuration.hpp"
#include "fleet/commands.hpp"
#include "geometry/geometry.hpp"
#include "messages/messages.hpp"
#include "screening/report.hpp"
#include "screening/screen.hpp"
#include "study/commands.hpp"
#include "viewer/viewer.hpp"
#include "json.hpp"
#include <iostream>
#include <span>

namespace conjkit::case_io {
namespace {
/// @brief Check syntax before reading files or starting any work.
/// @param args Exact argument tokens without executable name.
/// @return Command exit code.
Exit invoke(const std::vector<std::string>& args) {
    const auto size = args.size();
    if (size == 1 && (args.front() == "--version" || args.front() == "-V")) {
        std::cout << version(true) << '\n';
        return Exit::success;
    }
    if (size == 1 && (args[0] == "--help" || args[0] == "-h")) {
        help();
        return Exit::success;
    }
    if (args.empty()) json::fail(Exit::usage, "invalid arguments, use conjkit --help");
    const auto& command = args.front();
    const auto tokens = std::span(args).subspan(1);
    if (command == "demo" || command == "init") return example(args);
    if (command == "fleet" || command == "benchmark")
        return tracss::run(command == "benchmark", tokens);
    if (command == "cdm" || command == "history") return messages(command, tokens);
    if (command == "closest" || command == "inspect") return pair::geometry(command, tokens);
    if (command == "screen" || command == "pc" || command == "catalog" ||
        command == "compare-trajectories")
        return pair::run(command, tokens);
    if (command == "render") return render_command(args);
    return study_command(args);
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
        if (!command.open.empty() &&
            (status == Exit::success || status == Exit::incomplete || status == Exit::disagreement))
            open_report(command.open);
        return static_cast<int>(status);
    } catch (const Diagnostic& e) {
        const auto code = static_cast<int>(e.code);
        json::Object error{{"code", std::to_string(code)}, {"error", json::q(e.message)}};
        if (explain) error["advice"] = json::q(pair::advice(e));
        std::cerr << json::obj(error) << '\n';
        return code;
    } catch (const std::exception& e) {
        std::cerr << "internal or output failure: " << e.what() << '\n';
        return static_cast<int>(Exit::output);
    } catch (...) {
        std::cerr << "unknown internal failure\n";
        return static_cast<int>(Exit::output);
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
