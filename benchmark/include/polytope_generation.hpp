#pragma once

#include "core_types.hpp"
#include "walk_parameters.hpp"

#include <string>
#include <map>
#include <functional>
#include <iostream>
#include <filesystem>
#include <stdexcept>

#include "known_polytope_generators.h"
#include "order_polytope_generator.h"
#include "custom_generators.h"

#include "preprocess/constrained_polytope/bigg_parser.hpp"
#include "preprocess/constrained_polytope/transformation.hpp"
#include "preprocess/constrained_polytope/lp_parser.hpp" 
#include "preprocess/constrained_polytope/highs_polytope.hpp"

using PolytopeGeneratorFn = std::function<HPOLYTOPE(unsigned int, const BenchmarkConfig&)>;

inline HPOLYTOPE create_polytope(const std::string& choice, unsigned int dim, const BenchmarkConfig& config) {

    static std::map<std::string, PolytopeGeneratorFn> factory = {
        {"Cube", [](unsigned int d, const BenchmarkConfig&) {
            return generate_cube<HPOLYTOPE>(d, false);
        }},
        {"Simplex", [](unsigned int d, const BenchmarkConfig&) {
            return generate_simplex<HPOLYTOPE>(d, false);
        }},
        {"Birkhoff", [](unsigned int d, const BenchmarkConfig&) {
            return generate_birkhoff<HPOLYTOPE>(d);
        }},
        {"Cross", [](unsigned int d, const BenchmarkConfig&) {
            return generate_cross<HPOLYTOPE>(d, false);
        }},
        {"OrderPolytope", [](unsigned int d, const BenchmarkConfig& cfg) {
            unsigned int m = 3 * d;
            int seed = cfg.base_seed + d;
            return random_orderpoly<HPOLYTOPE, double>(d, m, seed);
        }},
{       "Custom", [](unsigned int /*ignored_d*/, const BenchmarkConfig& cfg) {
            if (cfg.custom_A_file.empty() || cfg.custom_b_file.empty()) {
                throw std::runtime_error("\n[CRITICAL ERROR] Custom polytope chosen but CSV file paths are missing in the config JSON!\n");
            }

            // verify files exist on disk before touching them
            if (!std::filesystem::exists(cfg.custom_A_file)) {
                throw std::runtime_error(
                    "\n[CRITICAL ERROR] Cannot find A matrix file: " + cfg.custom_A_file + 
                    "\n-> Hint: Ensure the CSV is in the same directory you are running the executable from, or use an absolute path in your config.\n"
                );
            }
            if (!std::filesystem::exists(cfg.custom_b_file)) {
                throw std::runtime_error(
                    "\n[CRITICAL ERROR] Cannot find b vector file: " + cfg.custom_b_file + 
                    "\n-> Hint: Ensure the CSV is in the same directory you are running the executable from, or use an absolute path in your config.\n"
                );
            }

            return load_custom_polytope<HPOLYTOPE>(cfg.custom_A_file, cfg.custom_b_file);
        }}
    };

    auto it = factory.find(choice);
    if (it != factory.end()) {
        return it->second(dim, config); // Call the matched lambda
    } else {
        std::cerr << "!!! Unknown polytope choice: " << choice << ". Defaulting to Cube.\n";
        return generate_cube<HPOLYTOPE>(dim, false);
    }
}

// Same as parse_from_lp_model, but replaces infinite variable bounds with a cap
template <typename Point>
ConstrainedPolytope<Point> parse_from_lp_model_capped(std::string const& model_path, double cap)
{
    Highs highs;
    highs.setOptionValue("output_flag", false);

    if (highs.readModel(model_path) == HighsStatus::kError)
        throw std::runtime_error("Cannot read the model " + model_path);

    for (HighsVarType t : highs.getLp().integrality_)
        if (t != HighsVarType::kContinuous)
            throw std::runtime_error("The model " + model_path + " is not an LP");

    // Copies, because changeColBounds modifies the model
    std::vector<double> lo = highs.getLp().col_lower_;
    std::vector<double> hi = highs.getLp().col_upper_;
    int capped_lb = 0, capped_ub = 0;

    for (size_t j = 0; j < lo.size(); ++j) {
        if (!std::isfinite(hi[j])) { hi[j] =  cap; ++capped_ub; }
        if (!std::isfinite(lo[j])) { lo[j] = -cap; ++capped_lb; }
        highs.changeColBounds(static_cast<HighsInt>(j), lo[j], hi[j]);
    }

    std::cout << "  capped ub: " << capped_ub << ", capped lb: " << capped_lb
              << " of " << lo.size() << " vars (cap = " << cap << ")\n";

    return extract_polytope<Point>(highs);
}

// JSON model. When we use a json model from Bigg, simplify is enforced. 
struct JsonModel {
    HPOLYTOPE polytope;
    VT shift;
    Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic> N;
};
 
inline JsonModel create_constrained_polytope(const BenchmarkConfig& cfg, Timer& timer)
{
    const bool is_lp = (cfg.polytope_choice == "LP_model");
    const std::string& path = is_lp ? cfg.lp_model : cfg.json_model;
    const std::string  field = is_lp ? "lp_model" : "json_model";

    if (path.empty()) {
        throw std::runtime_error(
            "\n[CRITICAL ERROR] \"" + field + "\" is empty in the config!\n");
    }
    if (!std::filesystem::exists(path)) {
        throw std::runtime_error(
            "\n[CRITICAL ERROR] Cannot find model: " + path +
            "\n-> Hint: Use a path relative to the directory you run the executable from, or an absolute path.\n");
    }

    if (is_lp && cfg.cap_lp_model && !(std::isfinite(cfg.cap_value) && cfg.cap_value > 0)) {
        throw std::runtime_error(
            "\n[CRITICAL ERROR] \"cap_value\" must be a positive finite number!\n");
    }

    ConstrainedPolytope<Point> P =
        !is_lp             ? parse_from_json<Point>(path)
        : cfg.cap_lp_model ? parse_from_lp_model_capped<Point>(path, cfg.cap_value)
                           : parse_from_lp_model<Point>(path);

    SimplifierConfig simp_config;
    std::cout << "RUNNING SIMPLIFICATION...\n";
    timer.start();   // simplify + transform
    auto res = simplify(P, simp_config);
 
    if (res.status != SimplifierStatus::OK) {
        timer.stop("");
        throw std::runtime_error(
            "\n[CRITICAL ERROR] Simplifier failed on " + path +
            " (" + status_to_string(res.status) + ").\n");
    }
 
    // No structured bindings, to keep things simple for later lambda captures
    auto tr = transform(res.polytope);
    timer.stop("");
    HPOLYTOPE HP = std::get<0>(tr);
 
    if (HP.dimension() == 0) {
        throw std::runtime_error("\n[CRITICAL ERROR] The simplified model has dimension 0.\n");
    }
 
    if (cfg.show_console_logs) {
        std::cout << "--------------------------------------------------\n";
        std::cout << "SIMPLIFICATION AND TRANSFORMATION\n" 
                  << "  Model:           " << path << "\n"
                  << "  Variables:       " << P.getDimension() << "\n"
                  << "  Equalities:      " << P.getNumEqualities() << " -> " << res.polytope.getNumEqualities() << "\n"
                  << "  Finite bounds:   " << P.getNumFiniteBounds() << " -> " << res.polytope.getNumFiniteBounds() << "\n"
                  << "  Time:            " << res.times.total() << " s\n"
                  << "  full-dimensional polytope: dimension " << HP.dimension()
                  << ", " << HP.num_of_hyperplanes() << " facets\n";
        std::cout << "--------------------------------------------------\n";
    }
 
    JsonModel model;
    model.polytope = HP;
    model.shift    = std::get<1>(tr);
    model.N        = std::get<2>(tr);
    return model;
}