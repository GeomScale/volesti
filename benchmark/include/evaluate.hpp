#pragma once

#include "core_types.hpp"
#include "walk_parameters.hpp"

#include <vector>
#include <string>
#include <limits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <filesystem>
#include "Eigen/Eigen"

// Quality metrics of a sample set, ported from the Python evaluate_rounding_quality.
// Meant to be computed in the space the walk ran in (the rounded space), BEFORE the
// samples are mapped back through T / simplification.

inline constexpr double kEvalNaN = std::numeric_limits<double>::quiet_NaN();

struct EvaluationMetrics {
    unsigned int n_samples = 0;
    unsigned int dimension = 0;

    double T_cond         = kEvalNaN;   // condition number of the rounding matrix T (NaN if rounding is off)
    double cov_ratio      = kEvalNaN;   // max eigenvalue / min eigenvalue of the sample covariance
    double ess_min        = kEvalNaN;   // minimum ESS (taken from the walk, not recomputed)
    double cov_trace      = kEvalNaN;

    double diag_min       = kEvalNaN;
    double diag_max       = kEvalNaN;
    double diag_mean      = kEvalNaN;
    double diag_std       = kEvalNaN;

    double dist_to_I_fro  = kEvalNaN;   // ||cov - I||_F
    double dist_to_I_mean = kEvalNaN;   // mean |cov - I|

    double non_diag_min   = kEvalNaN;
    double non_diag_max   = kEvalNaN;
    double non_diag_mean  = kEvalNaN;
    double non_diag_std   = kEvalNaN;

    double sampling_time  = kEvalNaN;   // seconds
    double min_eigenvalue = kEvalNaN;
};

// Computes the metrics.
// @param samples       the samples, in the space the walk ran in
// @param T             the rounding matrix; we pass an empty (0x0) matrix when rounding is off
// @param ess_min       the minimum ESS already computed by the walk
// @param sampling_time the walk's sampling time in seconds
inline EvaluationMetrics evaluate_samples(std::vector<Point> const& samples,
                                          Eigen::MatrixXd const& T,
                                          double ess_min,
                                          double sampling_time)
{
    double const INF = std::numeric_limits<double>::infinity();

    EvaluationMetrics m;
    m.ess_min = ess_min;
    m.sampling_time = sampling_time;
    m.n_samples = static_cast<unsigned int>(samples.size());

    // Condition number of T
    if (T.size() > 0) {
        Eigen::BDCSVD<Eigen::MatrixXd> svd(T);
        Eigen::VectorXd const& sv = svd.singularValues();
        double const smin = sv.minCoeff();
        m.T_cond = (smin > 0.0) ? sv.maxCoeff() / smin : INF;
    }

    if (samples.size() < 2) return m;   // covariance needs at least 2 samples

    Eigen::Index const n = static_cast<Eigen::Index>(samples.size());
    Eigen::Index const d = static_cast<Eigen::Index>(samples[0].getCoefficients().size());
    m.dimension = static_cast<unsigned int>(d);

    // Samples as rows
    Eigen::MatrixXd X(n, d);
    for (Eigen::Index i = 0; i < n; ++i) {
        X.row(i) = samples[i].getCoefficients().transpose().cast<double>();
    }

    // Sample covariance (same normalization as np.cov: n - 1)
    Eigen::MatrixXd Xc = X.rowwise() - X.colwise().mean();
    Eigen::MatrixXd cov = (Xc.transpose() * Xc) / double(n - 1);
    cov = (cov + cov.transpose()) / 2.0;

    // Eigenvalues
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(cov, Eigen::EigenvaluesOnly);
    if (es.info() == Eigen::Success) {
        Eigen::VectorXd const& ev = es.eigenvalues();   // ascending
        m.min_eigenvalue = ev(0);
        m.cov_ratio = (ev(0) > 1e-30) ? ev(d - 1) / ev(0) : INF;
    }

    // Trace and diagonal statistics
    Eigen::VectorXd const diag = cov.diagonal();
    m.cov_trace = diag.sum();
    m.diag_min  = diag.minCoeff();
    m.diag_max  = diag.maxCoeff();
    m.diag_mean = diag.mean();
    m.diag_std  = std::sqrt((diag.array() - m.diag_mean).square().mean());   // population std, like np.std

    // Distance to the identity
    Eigen::MatrixXd const diff = cov - Eigen::MatrixXd::Identity(d, d);
    m.dist_to_I_fro  = diff.norm();
    m.dist_to_I_mean = diff.cwiseAbs().mean();

    // Off-diagonal statistics
    if (d > 1) {
        double const count = double(d) * double(d - 1);
        double sum = 0.0;
        double mn = INF, mx = -INF;
        for (Eigen::Index i = 0; i < d; ++i) {
            for (Eigen::Index j = 0; j < d; ++j) {
                if (i == j) continue;
                double const v = cov(i, j);
                sum += v;
                mn = std::min(mn, v);
                mx = std::max(mx, v);
            }
        }
        double const mean = sum / count;
        double sq = 0.0;
        for (Eigen::Index i = 0; i < d; ++i) {
            for (Eigen::Index j = 0; j < d; ++j) {
                if (i == j) continue;
                double const v = cov(i, j) - mean;
                sq += v * v;
            }
        }
        m.non_diag_min = mn;
        m.non_diag_max = mx;
        m.non_diag_mean = mean;
        m.non_diag_std = std::sqrt(sq / count);
    } else {
        m.non_diag_min = m.non_diag_max = m.non_diag_mean = m.non_diag_std = 0.0;
    }

    return m;
}

inline void write_evaluation_csv(const std::string& path,
                                 const BenchmarkConfig& config,
                                 const std::string& walk_name,
                                 unsigned int original_dim,
                                 unsigned int sampling_dim,
                                 bool simplified,
                                 EvaluationMetrics const& m,
                                 double simplification_time,
                                 double rounding_time,
                                 double total_time)
{
    std::filesystem::path const p(path);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }

    bool const write_header = !std::filesystem::exists(p) || std::filesystem::file_size(p) == 0;

    std::ofstream out(path, std::ios::app);
    if (!out) {
        std::cerr << "Could not open " << path << " for writing the evaluation.\n";
        return;
    }

    if (write_header) {
        out << "polytope,model,walk,original_dim,sampling_dim,n_samples,"
               "simplify,rounding,rounding_method,seed,"
               "T_cond,cov_ratio,ess_min,cov_trace,"
               "diag_min,diag_max,diag_mean,diag_std,"
               "dist_to_I_fro,dist_to_I_mean,"
               "non_diag_min,non_diag_max,non_diag_mean,non_diag_std,"
               "min_eigenvalue,"
               "simplification_time,rounding_time,sampling_time,total_time\n";
    }

    std::string model;
    if (config.polytope_choice == "Json")        model = config.json_model;
    else if (config.polytope_choice == "Custom") model = config.custom_A_file;

    out << std::setprecision(12);
    out << config.polytope_choice << ",\"" << model << "\"," << walk_name << ","
        << original_dim << "," << sampling_dim << "," << m.n_samples << ","
        << (simplified ? 1 : 0) << "," << (config.rounding ? 1 : 0) << ","
        << (config.rounding ? config.rounding_method : std::string("none")) << ","
        << config.base_seed << ","
        << m.T_cond << "," << m.cov_ratio << "," << m.ess_min << "," << m.cov_trace << ","
        << m.diag_min << "," << m.diag_max << "," << m.diag_mean << "," << m.diag_std << ","
        << m.dist_to_I_fro << "," << m.dist_to_I_mean << ","
        << m.non_diag_min << "," << m.non_diag_max << "," << m.non_diag_mean << "," << m.non_diag_std << ","
        << m.min_eigenvalue << ","
        << simplification_time << "," << rounding_time << "," << m.sampling_time << "," << total_time
        << "\n";
}