#pragma once

#include <string>
#include "walk_parameters.hpp"

struct CliResult {
    BenchmarkConfig config;
    std::string     walk_choice;
    bool            exit_now  = false;  // true: caller should return exit_code immediately
    int             exit_code = 0;
};

// Reads argv and the JSON config, applies the CLI overrides (-p, -j, -l, -d, -w),
// and runs the interactive menu when it applies.
CliResult parse_cli(int argc, char** argv);