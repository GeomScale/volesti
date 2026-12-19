// VolEsti (volume computation and sampling library)

// Copyright (c) 2026 Vissarion Fisikopoulos

// Licensed under GNU LGPL.3, see LICENCE file

// Edge cases of H-polytope preprocessing and of the sequence-of-balls volume
// algorithm. Built twice: with HiGHS and with DISABLE_HIGHS, since the
// inner-ball failure path differs between the two.

#include "doctest.h"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "random_walks/random_walks.hpp"
#include "volume/volume_sequence_of_balls.hpp"
#include "volume/volume_cooling_balls.hpp"
#include "volume/volume_cooling_gaussians.hpp"

typedef double NT;
typedef Cartesian<NT> Kernel;
typedef typename Kernel::Point Point;
typedef Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic> MT;
typedef Eigen::Matrix<NT, Eigen::Dynamic, 1> VT;
typedef HPolytope<Point> Hpolytope;
typedef HPolytope<Point, Eigen::SparseMatrix<NT, Eigen::RowMajor>> SparseHpolytope;

// The box [lo, hi]^2 as {x : A x <= b}, optionally with an extra zero row 0 <= b0
template <typename Polytope>
Polytope box2(NT lo, NT hi, bool zero_row = false, NT b0 = NT(0))
{
    int m = zero_row ? 5 : 4;
    MT A = MT::Zero(m, 2);
    VT b(m);
    A << MT::Identity(2, 2), -MT::Identity(2, 2), MT::Zero(m - 4, 2);
    b.head(4) << hi, hi, -lo, -lo;
    if (zero_row) b(4) = b0;
    return Polytope(2, A, b);
}

template <typename Polytope>
void check_ball(Polytope P, NT radius, NT c0, NT c1)
{
    auto ball = P.ComputeInnerBall();
    CHECK(ball.second == doctest::Approx(radius).epsilon(1e-6));
    CHECK(ball.first[0] == doctest::Approx(c0).epsilon(1e-6));
    CHECK(ball.first[1] == doctest::Approx(c1).epsilon(1e-6));
}

template <typename Polytope>
void call_test_zero_rows()
{
    // A zero row 0 <= b_i is not a facet: it must not cap the radius at b_i
    check_ball(box2<Polytope>(-1, 1), 1, 0, 0);
    check_ball(box2<Polytope>(-1, 1, true, 0), 1, 0, 0);
    check_ball(box2<Polytope>(-1, 1, true, 0.5), 1, 0, 0);
    // ... and 0 <= b_i with b_i < 0 makes the polytope empty
    auto ball = box2<Polytope>(-1, 1, true, -1).ComputeInnerBall();
    CHECK(ball.second < 0);
}

template <typename Polytope>
void call_test_inner_ball_failure()
{
    // Empty polytope: the radius must be negative and the center must have
    // the polytope's dimension (callers check second < 0)
    MT A(4, 2);
    A << 1, 0, 0, 1, -1, 0, 0, -1;
    VT b(4);
    b << 1, 1, -2, 1;   // x <= 1 and x >= 2
    Polytope P(2, A, b);
    auto ball = P.ComputeInnerBall();
    CHECK(ball.second < 0);
    CHECK(ball.first.dimension() == 2);
    // The failure is cached, as on the HiGHS path
    CHECK(P.ComputeInnerBall().second < 0);
    // Flat polytope (x = 1): no inscribed ball of positive radius
    b << 1, 1, -1, 1;
    Polytope Q(2, A, b);
    CHECK(!(Q.ComputeInnerBall().second > 0));
}

template <typename Polytope>
void call_test_set_interior_point()
{
    Polytope P = box2<Polytope>(-1, 1, true, 0);
    Point p(2);
    p.set_coord(0, 0.5);
    P.set_interior_point(p);
    // the zero row does not count: the distance to the nearest facet is 0.5
    CHECK(P.InnerBall().second == doctest::Approx(0.5));

    CHECK_THROWS_AS(P.set_interior_point(Point(3)), std::invalid_argument);
    Point q(2);
    q.set_coord(0, std::numeric_limits<NT>::quiet_NaN());
    CHECK_THROWS_AS(P.set_interior_point(q), std::invalid_argument);
    q.set_coord(0, 2);   // outside
    CHECK_THROWS_AS(P.set_interior_point(q), std::invalid_argument);
    q.set_coord(0, 1);   // on the boundary
    CHECK_THROWS_AS(P.set_interior_point(q), std::invalid_argument);
}

void call_test_sob_small_radius()
{
    // Regression: for an inner radius < 1 the first ball index was truncated
    // towards zero, and when it met the last index the "volume" was that of
    // the inner ball alone (pi * 0.5005^2 = 0.787 here, area 1.002001)
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;
    Hpolytope P = box2<Hpolytope>(-0.001, 1);
    NT exact = 1.001 * 1.001;
    NT volume = volume_sequence_of_balls<CDHRWalk, RNGType>(P, 0.1, 1);
    std::cout << "Computed volume " << volume << ", exact " << exact << std::endl;
    CHECK(std::abs(volume - exact) / exact < 0.1);
}

// An empty polytope: x <= 1 and x >= 2
Hpolytope empty_box2()
{
    MT A(4, 2);
    A << 1, 0, 0, 1, -1, 0, 0, -1;
    VT b(4);
    b << 1, 1, -2, 1;
    return Hpolytope(2, A, b);
}

void call_test_sob_inner_ball_failure()
{
    // An empty polytope has no inner ball: SoB throws instead of returning -1
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;
    Hpolytope P = empty_box2();
    CHECK_THROWS_AS((volume_sequence_of_balls<CDHRWalk, RNGType>(P, 0.1, 1)),
                    std::runtime_error);
}

void call_test_cb_cg_inner_ball_failure()
{
    // ... and so do CB and CG
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;
    Hpolytope P = empty_box2();
    CHECK_THROWS_AS((volume_cooling_balls<CDHRWalk, RNGType>(P, 0.1, 1)),
                    std::runtime_error);
    Hpolytope Q = empty_box2();
    CHECK_THROWS_AS((volume_cooling_gaussians<GaussianCDHRWalk, RNGType>(Q, 0.1, 1)),
                    std::runtime_error);
}

void call_test_cg_zero_row()
{
    // A zero row 0 <= 0 is not a facet: its distance in get_dists is
    // infinite, not 0/0 = NaN, which made CG pick a wrong first Gaussian
    // (13.6 instead of 8 for this cube)
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;
    MT A = MT::Zero(7, 3);
    A << MT::Identity(3, 3), -MT::Identity(3, 3), MT::Zero(1, 3);
    VT b(7);
    b << 1, 1, 1, 1, 1, 1, 0;
    Hpolytope P(3, A, b);
    std::vector<NT> dists = P.get_dists(1.0);
    CHECK(std::isinf(dists[6]));
    NT volume = volume_cooling_gaussians<GaussianCDHRWalk, RNGType>(P, 0.1, 1);
    std::cout << "Computed volume " << volume << ", exact 8" << std::endl;
    CHECK(std::abs(volume - 8) / 8 < 0.2);
}

// max_inscribed_ball divided the primal residual by the dual y in its
// Newton step (calcstep), where Zhang's algorithm multiplies.  The residual is
// rounding noise of the size of ulp(|b|), and near the optimum y -> 0 for the
// facets away from the ball, so the step was noise: depending on the scale and
// position of P the iteration diverged or produced NaN, and the caller then
// fell back to HiGHS (or, built without it, failed).  On develop 35 of the
// 140 simplices below failed, and some were accepted with a radius 28% too
// small.
//
// Simplices {x >= -t, sum x <= s - d t}, the standard simplex scaled by s and
// moved by -t: the inradius is s / (d + sqrt(d)).
void call_test_max_inscribed_ball_simplices()
{
    unsigned int checked = 0;
    for (int d : {2, 3, 5, 10, 20, 50, 100})
    {
        for (NT scale : {0.01, 1.0, 49.0, 1000.0})
        {
            for (NT shift : {0.0, 1.0, 3.0, 100.0, 1e4})
            {
                MT A(d + 1, d);
                A.topRows(d) = -MT::Identity(d, d);
                A.row(d).setOnes();
                VT b(d + 1);
                b.head(d).setConstant(shift);
                b(d) = scale - d * shift;
                Hpolytope P(d, A, b);
                P.normalize();
                auto ball = max_inscribed_ball(P.get_mat(), P.get_vec(), 5000,
                                               NT(1e-08));
                const NT r = std::get<1>(ball);
                const NT exact = scale / (d + std::sqrt(NT(d)));
                const VT x = std::get<0>(ball);
                const bool inside = x.allFinite()
                    && (P.get_vec() - P.get_mat() * x).minCoeff() >= 0;
                if (!(std::get<2>(ball) && inside
                      && std::abs(r - exact) <= 1e-5 * exact))
                {
                    std::cout << "d = " << d << ", scale " << scale
                              << ", shift " << shift << ": radius " << r
                              << " (exact " << exact << "), converged "
                              << std::get<2>(ball) << std::endl;
                }
                CHECK(std::get<2>(ball));
                CHECK(inside);
                CHECK(std::abs(r - exact) <= 1e-5 * exact);
                ++checked;
            }
        }
    }
    CHECK(checked == 140);
}

// Every facet tangent to the ball, the case of a fully degenerate optimum:
// m = 4d random unit normals and b = 1, so the largest ball is B(0, 1).  Also
// with A sparse and row-major, as in a sparse HPolytope: update_Bmat filled
// row n - 1 of the Schur matrix with one value there, and the iteration
// diverged (-8.6e26 here, -1.9e25 on the triangle below)
void call_test_max_inscribed_ball_all_tangent()
{
    typedef Eigen::SparseMatrix<NT, Eigen::RowMajor> SpMT;
    boost::mt19937 gen(5);
    boost::normal_distribution<NT> normal;
    for (int d : {5, 20, 50})
    {
        const int m = 4 * d;
        MT A(m, d);
        for (int i = 0; i < m; ++i)
        {
            for (int j = 0; j < d; ++j) A(i, j) = normal(gen);
            A.row(i).normalize();
        }
        auto ball = max_inscribed_ball(A, VT(VT::Ones(m)), 5000, NT(1e-08));
        SpMT A_sparse = A.sparseView();
        auto ball_sparse = max_inscribed_ball(A_sparse, VT(VT::Ones(m)), 5000,
                                              NT(1e-08));
        std::cout << "d = " << d << ", all facets tangent: radius "
                  << std::get<1>(ball) << ", sparse " << std::get<1>(ball_sparse)
                  << " (exact 1)" << std::endl;
        CHECK(std::get<2>(ball));
        CHECK(std::abs(std::get<1>(ball) - 1) < 1e-5);
        CHECK(std::get<0>(ball).norm() < 1e-4);
        CHECK(std::get<2>(ball_sparse));
        CHECK(std::abs(std::get<1>(ball_sparse) - 1) < 1e-5);
        CHECK(std::get<0>(ball_sparse).norm() < 1e-4);
    }
}

// Through ComputeInnerBall, with and without HiGHS: the triangle
// {x >= 0, x1 + x2 <= 49} failed (NaN), and built without HiGHS there was no
// fallback, so the polytope had no inner ball
template <typename Polytope>
void call_test_compute_inner_ball_triangle()
{
    MT A(3, 2);
    A << -1, 0, 0, -1, 1, 1;
    VT b(3);
    b << 0, 0, 49;
    Polytope P(2, A, b);
    std::pair<Point, NT> ball = P.ComputeInnerBall();
    const NT exact = 49 / (2 + std::sqrt(NT(2)));
    std::cout << "triangle of size 49: radius " << ball.second << " (exact "
              << exact << ")" << std::endl;
    CHECK(std::abs(ball.second - exact) <= 1e-5 * exact);
    CHECK(P.is_in(ball.first) == -1);
}

TEST_CASE("zero_rows") {
    call_test_zero_rows<Hpolytope>();
    call_test_zero_rows<SparseHpolytope>();
}

TEST_CASE("inner_ball_failure") {
    call_test_inner_ball_failure<Hpolytope>();
    call_test_inner_ball_failure<SparseHpolytope>();
}

TEST_CASE("set_interior_point") {
    call_test_set_interior_point<Hpolytope>();
    call_test_set_interior_point<SparseHpolytope>();
}

TEST_CASE("sob_small_radius") {
    call_test_sob_small_radius();
}

TEST_CASE("sob_inner_ball_failure") {
    call_test_sob_inner_ball_failure();
}

TEST_CASE("cb_cg_inner_ball_failure") {
    call_test_cb_cg_inner_ball_failure();
}

TEST_CASE("cg_zero_row") {
    call_test_cg_zero_row();
}

TEST_CASE("max_inscribed_ball_simplices") {
    call_test_max_inscribed_ball_simplices();
}

TEST_CASE("max_inscribed_ball_all_tangent") {
    call_test_max_inscribed_ball_all_tangent();
}

TEST_CASE("compute_inner_ball_triangle") {
    call_test_compute_inner_ball_triangle<Hpolytope>();
    call_test_compute_inner_ball_triangle<SparseHpolytope>();
}
