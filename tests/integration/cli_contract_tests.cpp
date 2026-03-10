#include "app/cli.h"

#include <catch2/catch_test_macros.hpp>

TEST_CASE("cli accepts positional config input", "[cli]") {
    const auto options = pmagnet::app::parse_cli({"examples/input.config"});
    REQUIRE(options.input_path == "examples/input.config");
}

TEST_CASE("cli parses dry-run and override flags", "[cli]") {
    const auto options =
        pmagnet::app::parse_cli({"--dry-run", "--threads", "8", "--output-dir", "results", "examples/input.config"});
    REQUIRE(options.dry_run);
    REQUIRE(options.threads.has_value());
    REQUIRE(*options.threads == 8);
    REQUIRE(options.output_dir_override == "results");
}
