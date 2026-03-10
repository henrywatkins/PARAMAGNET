#pragma once

#include "core/config.h"

#include <optional>
#include <string>
#include <vector>

namespace pmagnet::app {

struct CliOptions {
    std::string input_path;
    bool show_help = false;
    bool show_version = false;
    bool validate_config = false;
    bool dry_run = false;
    std::optional<std::size_t> threads;
    std::optional<std::string> output_dir_override;
};

CliOptions parse_cli(const std::vector<std::string>& args);
std::string help_text();

}  // namespace pmagnet::app
