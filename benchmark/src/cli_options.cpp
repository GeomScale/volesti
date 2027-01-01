#include <iostream>
#include <string>
#include <vector>
#include <boost/program_options.hpp>

#include "../include/menu.hpp"
#include "../include/cli_options.hpp"

using namespace std;
namespace po = boost::program_options;

static CliResult exit_with(CliResult r, int code) {
    r.exit_now  = true;
    r.exit_code = code;
    return r;
}

CliResult parse_cli(int argc, char** argv) {
    CliResult out;

    unsigned int cli_dim = 0;
    string config_file = "../config/walk_config.json";
    string walk_choice;
    string polytope_cli_choice;
    string json_cli_path;
    string lp_cli_path;

    // We first pre-parse only the config file flag so we can load the JSON defaults first
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if ((arg == "-c" || arg == "--config") && i + 1 < argc) {
            config_file = argv[i + 1];
            break;
        }
    }

    // Load the Configuration
    cout << "Loading configuration from: " << config_file << "\n";
    BenchmarkConfig config = load_benchmark_config(config_file);

    // Setup Command Line Options (using JSON values as our defaults)
    po::options_description desc("Benchmark Options");
    desc.add_options()
        ("help,h", "Produce help message")
        ("config,c", po::value<string>(&config_file)->default_value(config_file), "Path to JSON config")
        ("dim,d", po::value<unsigned int>(&cli_dim), "Dimension of the polytope")
        ("polytope,p", po::value<string>(&polytope_cli_choice)->default_value(config.polytope_choice),
            "Choose polytope: Cube, Simplex, Birkhoff, Cross, OrderPolytope, Custom, Json, LP_model")
        ("json,j", po::value<string>(&json_cli_path), "Path to a JSON model. Selects the Json polytope and overrides json_model from the config")
        ("lp,l", po::value<string>(&lp_cli_path), "Path to an LP model (.mps, .mps.gz, .lp). Selects the LP_model polytope and overrides lp_model from the config")
        ("walk,w", po::value<string>(&walk_choice)->default_value("AcceleratedBilliardWalk"),
            "Specific walk to run, or 'All'. Valid options:\n"
            "  - BallWalk\n"
            "  - BilliardWalk\n"
            "  - AcceleratedBilliardWalk\n"
            "  - SparseBilliardWalk\n"
            "  - CDHRWalk\n"
            "  - RDHRWalk\n"
            "  - DikinWalk\n"
            "  - JohnWalk\n"
            "  - VaidyaWalk\n"
            "  - GaussianBallWalk\n"
            "  - GaussianCDHRWalk\n"
            "  - BilliardShakeAndBakeWalk\n"
            "  - ShakeAndBakeWalk\n"
            "  - BCDHRWalk\n"
            "  - BRDHRWalk\n"
            "  - CRHMCWalk");

    // Error-Checking Block
    po::variables_map vm;
    try {
        po::store(po::parse_command_line(argc, argv, desc), vm);
        po::notify(vm);
    } catch (const exception& e) {
        cerr << "Error parsing arguments: " << e.what() << "\n";
        return exit_with(out, 1);
    }

    // Apply the -p choice first, so the checks below see the polytope that will really run
    config.polytope_choice = polytope_cli_choice;

    if (vm.count("json") && vm.count("lp")) {
        cerr << "Error: -j and -l cannot be used together.\n";
        return exit_with(out, 1);
    }
    // -j <file> selects the Json polytope and overrides json_model; it wins over -p
    if (vm.count("json")) {
        if (!vm["polytope"].defaulted() && polytope_cli_choice != "Json") {
            cerr << "Warning: -j overrides -p " << polytope_cli_choice << ".\n";
        }
        config.polytope_choice = "Json";
        config.json_model = json_cli_path;
    }

    if (vm.count("lp")) {
        if (!vm["polytope"].defaulted() && polytope_cli_choice != "LP_model") {
            cerr << "Warning: -l overrides -p " << polytope_cli_choice << ".\n";
        }
        config.polytope_choice = "LP_model";
        config.lp_model = lp_cli_path;
    }

    if (vm.count("dim")) {
        if (is_file_polytope(config.polytope_choice)) {
            cerr << "Warning: -d is ignored for Custom, Json and LP_model polytopes.\n";
        } else {
            config.dimensions = { cli_dim };
        }
    }

    if (vm.count("help")) {
        cout << desc << "\n";
        return exit_with(out, 0);
    }

    // If the user gave any argument (except the config path), disable the menu
    bool user_gave_args = false;
    for (const auto& opt : vm) {
        if (opt.first == "config") continue;
        if (!opt.second.defaulted()) {
            user_gave_args = true;
            break;
        }
    }
    if (user_gave_args) {
        config.show_menu = false;
    }

    // MENU LOGIC
    if (config.show_menu) {
        bool continue_to_benchmark = run_interactive_menu(config, walk_choice);
        if (!continue_to_benchmark) {
            return exit_with(out, 0);
        }
    }

    out.config      = config;
    out.walk_choice = walk_choice;
    return out;
}