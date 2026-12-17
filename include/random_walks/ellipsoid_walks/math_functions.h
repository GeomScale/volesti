// VolEsti (volume computation and sampling library)

// Copyright (c) 2020 Vissarion Fisikopoulos
// Copyright (c) 2020 Apostolos Chalkis

// Original C++ code from https://github.com/rzrsk/vaidya-walk by Raaz Dwivedi.

// Modified by Alexandros Manochis to be integrated in volesti, as part of Google Summer of Code 2020 program.

// Licensed under GNU LGPL.3, see LICENCE file

#ifndef PWALK_UTIL_MATH_FUNCTIONS_HPP_
#define PWALK_UTIL_MATH_FUNCTIONS_HPP_

#include <Eigen/Dense>
#include <cmath>

// Random numbers come from the walk's generator, so that seeding it makes
// the walk reproducible and independent chains use independent streams.

// r[i] ~ N(a, sigma^2), i = 0, ..., n - 1
template <typename Dtype, typename RandomNumberGenerator>
void sample_gaussian(const int n, const Dtype a, const Dtype sigma,
                     Eigen::Matrix<Dtype, Eigen::Dynamic, 1>& r,
                     RandomNumberGenerator &rng) {
    for (int i = 0; i < n; ++i) {
        r[i] = a + sigma * rng.sample_ndist();
    }
}

// a draw from U(a, b)
template <typename Dtype, typename RandomNumberGenerator>
Dtype rng_uniform(const Dtype a, const Dtype b, RandomNumberGenerator &rng) {
    return a + (b - a) * rng.sample_urdist();
}

template <typename Dtype>
Dtype gaussian_density(const Eigen::Matrix<Dtype, Eigen::Dynamic, 1>& x, 
                       const Eigen::Matrix<Dtype, Eigen::Dynamic, 1>& mu,
                       const Eigen::Matrix<Dtype, Eigen::Dynamic, Eigen::Dynamic>& sqrt_cov) {
    Eigen::Matrix<Dtype, Eigen::Dynamic, 1> c = sqrt_cov * (x - mu);
    return std::exp(-0.5*c.dot(c)) * sqrt_cov.determinant();
}


#endif // PWALK_UTIL_MATH_FUNTIONS_HPP_
