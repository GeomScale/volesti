// VolEsti (volume computation and sampling library)

// Copyright (c) 2026 Kavyansh Singh

// Licensed under GNU LGPL.3, see LICENCE file

#include "doctest.h"
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>

#include <Eigen/Eigen>
#include <boost/random.hpp>

#include "generators/z_polytopes_generators.h"

// The generators only need the matrix of the segments, so no LP solver here
struct Segments
{
    typedef double NT;
    typedef Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT, Eigen::Dynamic, 1> VT;

    MT G;

    Segments(int, MT const& A, VT const&) : G(A) {}
};

void call_test_exponential_lengths()
{
    const int d = 5, m = 20000;
    Segments Z = gen_zonotope_exponential<Segments, boost::mt19937>(d, m, 7);
    Segments::VT lengths = Z.G.rowwise().norm();

    // Exp(1/30) truncated to [0, 100]
    const double beta = 30.0, upper = 100.0;
    const double mass = 1.0 - std::exp(-upper / beta);
    const double mean = beta - upper * (1.0 - mass) / mass;
    const double below_10 = (1.0 - std::exp(-10.0 / beta)) / mass;

    const double sample_mean = lengths.mean();
    const double sample_below_10 = (lengths.array() < 10.0).cast<double>().mean();
    std::cout << "mean length " << sample_mean << ", exact " << mean
              << "; fraction below 10: " << sample_below_10 << ", exact " << below_10 << std::endl;

    CHECK(lengths.minCoeff() > 0.0);
    CHECK(lengths.maxCoeff() < upper + 1e-9);
    // about 6 standard errors
    CHECK(std::abs(sample_mean - mean) < 1.0);
    CHECK(std::abs(sample_below_10 - below_10) < 0.02);
}

TEST_CASE("exponential_lengths") {
    call_test_exponential_lengths();
}
