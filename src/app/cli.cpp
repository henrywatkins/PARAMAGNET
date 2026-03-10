#include "app/cli.h"

#include <boost/program_options.hpp>

#include <sstream>
#include <stdexcept>

namespace pmagnet::app {

CliOptions parse_cli(const std::vector<std::string>& args) {
    namespace po = boost::program_options;

    po::options_description options("pmagnet options");
    options.add_options()("help,h", "Show help")("version,v", "Show version")(
        "validate-config", "Validate a config file and exit")("dry-run", "Parse config and summarize run only")(
        "threads", po::value<std::size_t>(), "Override OpenMP thread count")(
        "output-dir", po::value<std::string>(), "Override output directory")(
        "input", po::value<std::string>(), "Input config file");

    po::positional_options_description positional;
    positional.add("input", 1);

    po::variables_map variables;
    po::store(po::command_line_parser(args).options(options).positional(positional).run(), variables);
    po::notify(variables);

    CliOptions parsed;
    parsed.show_help = variables.count("help") > 0;
    parsed.show_version = variables.count("version") > 0;
    parsed.validate_config = variables.count("validate-config") > 0;
    parsed.dry_run = variables.count("dry-run") > 0;

    if (variables.count("threads") > 0) {
        parsed.threads = variables["threads"].as<std::size_t>();
    }
    if (variables.count("output-dir") > 0) {
        parsed.output_dir_override = variables["output-dir"].as<std::string>();
    }
    if (variables.count("input") > 0) {
        parsed.input_path = variables["input"].as<std::string>();
    }

    if (!parsed.show_help && !parsed.show_version && parsed.input_path.empty()) {
        throw std::invalid_argument("Missing required input config path");
    }

    return parsed;
}

std::string help_text() {
    std::ostringstream stream;
    stream << "Usage: pmagnet [options] input.config\n\n";
    stream << "Options:\n";
    stream << "  --validate-config   Validate config and exit\n";
    stream << "  --dry-run           Summarize run and exit\n";
    stream << "  --threads N         Override OpenMP thread count\n";
    stream << "  --output-dir PATH   Override output directory\n";
    stream << "  --help              Show help\n";
    stream << "  --version           Show version\n";
    return stream.str();
}

}  // namespace pmagnet::app
