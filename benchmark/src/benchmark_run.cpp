#include <iostream>
#include <string>
#include <vector>
#include <tuple>
#include <filesystem>
#include <boost/program_options.hpp>

#include "../include/core_types.hpp"
#include "../include/walk_parameters.hpp"
#include "../include/benchmark_utils.hpp"
#include "../include/geometry_utils.hpp"
#include "../include/walk_result.hpp"
#include "../include/walk_registry.hpp"
#include "../include/menu.hpp"
#include "../include/rounding.hpp"
#include "../include/evaluate.hpp"
#include "../include/polytope_generation.hpp"

#include "known_polytope_generators.h"
#include "order_polytope_generator.h"

#include "benchmark_run.hpp"

using namespace std;

namespace po = boost::program_options;

int run_benchmark(int argc, char** argv) {

    unsigned int cli_dim = 0;
    initialize_all_walks();

    string config_file = "../config/walk_config.json"; // Base default
    unsigned int dimension;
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
        return 1;
    }

    // Apply the -p choice first, so the checks below see the polytope that will really run
    config.polytope_choice = polytope_cli_choice;

    if (vm.count("json") && vm.count("lp")) {
        cerr << "Error: -j and -l cannot be used together.\n";
        return 1;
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
        return 0;
    }
    // The following few lines check if user gave any arguments (except a path) and disable the menu accordingly.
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
            return 0;
        }
    }

    std::vector<unsigned int> dimensions_to_run;
    if (is_file_polytope(config.polytope_choice)) {
        dimensions_to_run = { 0 };
    } else {
        dimensions_to_run = config.dimensions;
    }

    for (unsigned int current_dim : dimensions_to_run) {

        config.dimension = current_dim;
        HPOLYTOPE Polytope_simple;
        Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic> model_N;
        VT model_shift;
        bool model_loaded = false;

        Timer simplification_timer("Simplification");
        Timer rounding_timer("Rounding");

        try {
            if (is_model_polytope(config.polytope_choice)) {
                // Model files always go through the simplifier
                config.simplify = true;
                config.angle = 0.0;
                config.rounding = true;
                JsonModel model = create_constrained_polytope(config, simplification_timer);
                Polytope_simple = model.polytope;
                model_N          = model.N;
                model_shift      = model.shift;
                model_loaded     = true;
            } else {
                Polytope_simple = create_polytope(config.polytope_choice, config.dimension, config);
            }
        } 
        catch (const std::exception& e) {
            std::cerr << e.what() << "\n";
            std::cerr << ">>> Error. Please fix the config or file paths.\n";
            return 1; 
        }

        config.dimension = Polytope_simple.dimension();
        dimension = config.dimension;

        double angle = config.angle; 

        // Print basic info
        if (config.show_console_logs) {
            cout << "Target ESS: " << config.target_ESS << "\n";
            cout << "Dimension: " << dimension << "\n";
            cout << "Polytope: " << config.polytope_choice << "\n";
            cout << "Rotation angle is: " << angle << "\n";
            cout << "Dynamic batch size is on: " << (config.use_dynamic_batch ? "true" : "false") << "\n";
            cout << "Simplification is on: " << (config.simplify ? "true" : "false") << "\n";
            cout << "Rounding is on: " << (config.rounding ? "true" : "false") << "\n";
            cout << "Evaluation is on: " << (config.evaluate ? "true" : "false") << "\n";
            cout << "Auto-walk is on: " << (config.auto_walk ? "true" : "false") << "\n";
            cout << "\n" << string(40, '=') << "\n";
            cout << "*** Running for dimension " << dimension << " ***\n";
        }
        // We need this copy to pass the original polytope to the metrics if rounding was on.
        constexpr double kPi = 3.14159265358979323846;
        double angle_rad = config.angle * kPi / 180.0;
        HPOLYTOPE Polytope_rotated = rotate_all_dims(Polytope_simple, angle_rad);
        HPOLYTOPE Polytope = Polytope_rotated;

        // SIMPLIFICATION (Clarkson)
        // Json and LP_model polytopes are skipped: they were already simplified in create_constrained_polytope
        Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic> simp_N;
        VT simp_shift;
        bool simplified = false;
        unsigned int sampling_dim = dimension;   // dimension the walks actually sample in

        if (config.simplify && !is_model_polytope(config.polytope_choice)) {
            try {
                simplification_timer.start();
                ConstrainedPolytope<Point> CP = to_constrained(Polytope);
                SimplifierConfig simp_config;
                cout << "[Simplification] Running Simplification...\n";
                auto res = simplify(CP, simp_config);

                if (res.status != SimplifierStatus::OK) {
                    simplification_timer.stop("");
                    cerr << "Simplifier failed (" << status_to_string(res.status)
                         << "), continuing without simplification.\n";
                } else {
                    auto tr = transform(res.polytope);
                    simplification_timer.stop("");
                    HPOLYTOPE Polytope_simplified = std::get<0>(tr);

                    if (Polytope_simplified.dimension() == 0) {
                        cerr << "Simplified polytope has dimension 0, continuing without simplification.\n";
                    } else {
                        if (config.show_console_logs) {
                            cout << "[Simplification] Done. Facets: " << Polytope.num_of_hyperplanes()
                                 << " -> " << Polytope_simplified.num_of_hyperplanes()
                                 << ", Dimension: " << Polytope.dimension()
                                 << " -> " << Polytope_simplified.dimension()
                                 << ", Time: " << simplification_timer.get_total_time() << " s\n";
                        }
                        Polytope   = Polytope_simplified;
                        simp_shift = std::get<1>(tr);
                        simp_N     = std::get<2>(tr);
                        simplified = true;

                        sampling_dim = Polytope.dimension();
                        // Walks read the dimension from the config, so keep it consistent
                        config.dimension = sampling_dim;
                    }
                }
            } catch (const std::exception& e) {
                cerr << "Simplification error: " << e.what()
                     << ", continuing without simplification.\n";
            }
        }
        // --------------------------------------

        // LEts check InnerBall time
        Timer InnerBall_timer("InnerBall");
        InnerBall_timer.start();
        auto inner = Polytope.ComputeInnerBall();
        InnerBall_timer.stop();
        cout << "Inner Ball time: " << InnerBall_timer.get_total_time() << "\n";
        Point center = inner.first;

        // Variables to store transformation data
        MT T;
        VT shift;
        NT round_val = 1.0;
        // ****ROUNDING***** 
        if (config.rounding) {
            rounding_timer.start();
            apply_polytope_rounding<MT, VT, NT>(
                config.rounding_method, 
                Polytope, 
                center, 
                T, 
                shift, 
                round_val,
                config.show_console_logs
            );
            rounding_timer.stop("");
        }
        // --------------------------
        // Setup RNG 
        RNGType rng(Polytope.dimension());
        unsigned int seed = static_cast<unsigned int>(config.base_seed);

        auto run_method = [&](const string& method_name) {

            // Set the base seed chosen by the user
            rng.set_seed(seed);
            // Access registry
            auto& registry = get_walk_registry();
            auto walk_it = registry.find(method_name);

            if (walk_it != registry.end()) {
                
                WalkResult result = walk_it->second(
                    Polytope,
                    center,
                    rng,
                    config,
                    method_name
                );

                if (!result.samples.empty()) {

                    // The following metrics are evaluated in the rounded space
                    EvaluationMetrics eval_metrics;
                    if (config.evaluate) {
                        eval_metrics = evaluate_samples(
                            result.samples,
                            config.rounding ? Eigen::MatrixXd(T.cast<double>()) : Eigen::MatrixXd(),
                            result.final_ess,
                            result.generation_time
                        );
}

                    // Reverse rounding
                    if (config.rounding) {
                        for (auto& pt : result.samples) {
                    
                            // Apply the reverse transformation (for rounding): T * vector + shift
                            pt = T * pt.getCoefficients() + shift; 
                        }
                    }
                    // ----------------------------------

                    // Reverse simplification: y = N * x + shift
                    if (simplified) {
                        for (auto& pt : result.samples) {
                            VT y = simp_N * pt.getCoefficients() + simp_shift;
                            pt = Point(y);
                        }
                    }
                    // ----------------------------------

                    // Write samples to txt file for later use
                    if (config.write_to_file) {
                        std::filesystem::create_directory("results");
                        std::string filename = "results/" + config.polytope_choice + "_" + 
                                               std::to_string(dimension) + "_" + 
                                               method_name + "_samples.txt";
                        
                        if (config.show_console_logs) {                       
                        std::cout << "[" << method_name << "] Saving " << result.samples.size() 
                                << " points to " << filename << "...\n";
                        }
                                
                        // Json models: the file gets the samples in the model's original
                        // variables (y = N x + shift). The metrics below stay in the reduced space.
                        const auto* out_samples = &result.samples;
                        decltype(result.samples) samples_orig;
                        if (model_loaded) {
                            if (config.angle == 0.0) {
                                for (auto& pt : result.samples) {
                                    VT y = model_N * pt.getCoefficients() + model_shift;
                                    samples_orig.push_back(Point(y));
                                }
                                out_samples = &samples_orig;
                            } else {
                                cerr << "Warning: rotation is on, so the samples are written in the "
                                        "reduced (rotated) space, not the model's original variables.\n";
                            }
                        }
                        write_to_file(filename, *out_samples);
                        if (config.show_console_logs) {
                            std::cout << "[" << method_name << "] File saved successfully.\n";
                        }
                    }

                    // Process results (samples are back in the space of Polytope_rotated)
                    process_and_print_results(
                        result.samples, 
                        Polytope_rotated, 
                        method_name, 
                        result.generation_time, 
                        result.final_ess,
                        result.ess_time,
                        result.walk_len,
                        config.polytope_choice,
                        config.show_console_logs        
                    );

                    // Total time = simplification + rounding + sampling (ESS not included)
                    double const simplification_time = simplification_timer.get_total_time();
                    double const rounding_time = rounding_timer.get_total_time();
                    double const total_time = simplification_time + rounding_time + result.generation_time;

                    if (config.show_console_logs) {
                        cout << "[" << method_name << "] Total Time: " << total_time << " seconds"
                        << " (simplification " << simplification_time
                        << " + rounding " << rounding_time
                        << " + sampling " << result.generation_time << ")\n";
                    }

                    if (config.evaluate) {
                        write_evaluation_csv("results/evaluation.csv", config, method_name,
                                             dimension, sampling_dim, simplified || model_loaded,
                                             eval_metrics, simplification_time, rounding_time, total_time);
                    }
                } 
                else {
                    cout << "!!! " << method_name << " failed to generate points.\n";
                }
                
            } else {
                cout << "!!! Unknown walk type skipped: " << method_name << "\n";
                return;
            }
        };
        // Auto-walk handles the selection if enabled
        if (config.auto_walk) {
            // Uses the dimension the walks actually sample in
            string auto_selected_walk = determine_auto_walk(sampling_dim);
            if (config.show_console_logs) {
                cout << "\n[Auto-Walk] Dimension " << sampling_dim << " overriding config to run: " << auto_selected_walk << "\n";
            }
            run_method(auto_selected_walk);
        }
        // If the user picked "All", iterate through the JSON keys. Otherwise, just run the one they requested.
        else if (walk_choice == "All") {
            for (const auto& pair : config.walk_settings) {

                if(pair.second.enabled) {
                    run_method(pair.first);
                } 
                else {
                // cout << "--- Skipping " << pair.first << " (Disabled in JSON) ---\n";
                }
            }
        } else {
            run_method(walk_choice);
        }
    }
    cout << "\nBenchmark Complete.\n";
    return 0;
}
