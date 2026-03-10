#include "app/cli.h"
#include "core/config.h"
#include "core/simulation_runner.h"

#include <exception>
#include <filesystem>
#include <iostream>
#include <utility>
#include <vector>

int main(int argc, char** argv) {
    try {
        std::vector<std::string> args;
        for (int index = 1; index < argc; ++index) {
            args.emplace_back(argv[index]);
        }

        const auto options = pmagnet::app::parse_cli(args);
        if (options.show_help) {
            std::cout << pmagnet::app::help_text();
            return 0;
        }
        if (options.show_version) {
            std::cout << "pmagnet 0.1.0\n";
            return 0;
        }

        auto config = pmagnet::load_config(options.input_path);
        config.runtime.input_path = options.input_path;
        config.runtime.dry_run = options.dry_run;
        config.runtime.validate_only = options.validate_config;
        if (options.threads.has_value()) {
            config.runtime.threads = *options.threads;
        }
        if (options.output_dir_override.has_value()) {
            config.output.output_path =
                std::filesystem::path(*options.output_dir_override) / config.output.output_path.filename();
        }

        pmagnet::SimulationRunner runner(std::move(config));
        return runner.run();
    } catch (const std::exception& exception) {
        std::cerr << "pmagnet error: " << exception.what() << '\n';
        return 1;
    }
}
