// VolEsti (volume computation and sampling library)

// Copyright (c) 2026 Vissarion Fisikopoulos

// Licensed under GNU LGPL.3, see LICENCE file

// Regression tests for the accelerated billiard walk on a polytope intersected
// with a ball, the body that cooling balls (CB) and the sequence of balls (SoB)
// sample from, and on a zonotope intersected with an H-polytope, the body that
// volume_cooling_hpoly samples from.  After a reflection on the ball (or the
// zonotope) no facet of the H-polytope was hit, so the next segment must not
// skip any facet.  Skipping one let the walk leave the H-polytope, and CB and
// SoB then overestimated, e.g. 10-30 times on the 20-dimensional simplex.
//
// The volume checks compare against exact volumes only, with fixed seeds; each
// tolerance on the log-volume is about twice the largest error over seeds 1-30
// with the fix.

#include "doctest.h"
#include <cmath>
#include <iostream>

#include <boost/random.hpp>

#include "misc/misc.h"
#include "random_walks/random_walks.hpp"
#include "volume/volume_sequence_of_balls.hpp"
#include "volume/volume_cooling_balls.hpp"
#include "generators/known_polytope_generators.h"
#ifndef DISABLE_HIGHS
    #include "convex_bodies/zpolytope.h"
    #include "convex_bodies/zonoIntersecthpoly.h"
    #include "generators/z_polytopes_generators.h"
#endif

template <typename NT>
using SeededRNG = BoostRandomNumberGenerator<boost::mt19937, NT>;

// Run the accelerated billiard walk in P intersected with the ball of radius
// `radius_factor` times the inner radius of P, both centred at the Chebyshev
// center of P, and count the points that fall outside P or outside the ball.
template <typename NT, typename Polytope>
void test_containment(Polytope P, NT const& radius_factor, unsigned int seed)
{
    typedef typename Polytope::PointType Point;
    typedef Ball<Point> BallType;
    typedef BallIntersectPolytope<Polytope, BallType> BallPoly;
    typedef SeededRNG<NT> RNGType;
    typedef typename AcceleratedBilliardWalk::template Walk<Polytope, RNGType>
            WalkType;

    unsigned int d = P.dimension();
    auto inner_ball = P.ComputeInnerBall();
    P.shift(inner_ball.first.getCoefficients());
    NT radius = radius_factor * inner_ball.second;
    BallType B(Point(d), radius * radius);
    BallPoly PB(P, B);

    RNGType rng(d);
    rng.set_seed(seed);
    Point p(d);
    WalkType walk(PB, p, rng);

    unsigned int num_points = 2000, outside_P = 0, outside_B = 0;
    for (unsigned int i = 0; i < num_points; ++i)
    {
        walk.apply(PB, p, 1, rng);
        if (P.is_in(p) == 0) ++outside_P;
        if (B.is_in(p) == 0) ++outside_B;
    }
    std::cout << "d = " << d << ", ball radius " << radius_factor
              << " r: " << outside_P << " of " << num_points
              << " points outside P, " << outside_B << " outside the ball"
              << std::endl;
    CHECK(outside_P == 0);
    CHECK(outside_B == 0);
}

template <typename NT>
void call_test_containment()
{
    typedef Cartesian<NT> Kernel;
    typedef typename Kernel::Point Point;
    typedef HPolytope<Point> Hpolytope;

    test_containment<NT>(generate_simplex<Hpolytope>(20, false), NT(4), 1);
    test_containment<NT>(generate_cross<Hpolytope>(10, false), NT(1.5), 1);
    test_containment<NT>(generate_cube<Hpolytope>(10, false), NT(2), 1);
}

#ifndef DISABLE_HIGHS
// The same for a zonotope intersected with a cube that cuts it.
template <typename NT>
void call_test_zonotope_containment()
{
    typedef Cartesian<NT> Kernel;
    typedef typename Kernel::Point Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Zonotope<Point> Zono;
    typedef ZonoIntersectHPoly<Zono, Hpolytope> ZonoHP;
    typedef SeededRNG<NT> RNGType;
    typedef typename AcceleratedBilliardWalk::template Walk<Zono, RNGType>
            WalkType;

    unsigned int d = 4, m = 8;
    Zono Z = gen_zonotope_uniform<Zono, boost::mt19937>(d, m, 101);
    // the cube [-h, h]^d, with h half the zonotope's extent along e_1
    NT h = NT(0.5) * Z.get_mat().col(0).cwiseAbs().sum();
    Hpolytope HP = generate_cube<Hpolytope>(d, false, h);
    ZonoHP ZP(Z, HP);

    RNGType rng(d);
    rng.set_seed(1);
    Point p(d);
    WalkType walk(ZP, p, rng);

    unsigned int num_points = 1000, outside_HP = 0, outside_Z = 0;
    for (unsigned int i = 0; i < num_points; ++i)
    {
        walk.apply(ZP, p, 1, rng);
        if (HP.is_in(p) == 0) ++outside_HP;
        if (Z.is_in(p) == 0) ++outside_Z;
    }
    std::cout << "zonotope d = " << d << ", m = " << m << ": " << outside_HP
              << " of " << num_points << " points outside the cube, "
              << outside_Z << " outside the zonotope" << std::endl;
    CHECK(outside_HP == 0);
    CHECK(outside_Z == 0);
}
#endif

template <typename NT>
void check_log_volume(std::string const& label, NT const& log_volume,
                      NT const& exact_log_volume, NT const& tolerance)
{
    std::cout << label << ": log volume " << log_volume << ", exact "
              << exact_log_volume << ", error "
              << log_volume - exact_log_volume << std::endl;
    CHECK(std::abs(log_volume - exact_log_volume) < tolerance);
}

template <typename NT>
void call_test_cb_abw()
{
    typedef Cartesian<NT> Kernel;
    typedef typename Kernel::Point Point;
    typedef HPolytope<Point> Hpolytope;
    typedef SeededRNG<NT> RNGType;

    NT error = 0.1;
    unsigned int walk_length = 1;
    RNGType rng(1);

    Hpolytope P = generate_simplex<Hpolytope>(20, false);
    rng.set_seed(1);
    check_log_volume<NT>("CB, simplex d = 20",
        volume_cooling_balls<AcceleratedBilliardWalk>(P, rng, error,
                                                      walk_length).first,
        -std::lgamma(NT(21)), NT(0.8));

    P = generate_cross<Hpolytope>(10, false);
    rng.set_seed(1);
    check_log_volume<NT>("CB, cross-polytope d = 10",
        volume_cooling_balls<AcceleratedBilliardWalk>(P, rng, error,
                                                      walk_length).first,
        10 * std::log(NT(2)) - std::lgamma(NT(11)), NT(0.25));

    P = generate_cube<Hpolytope>(20, false);
    rng.set_seed(1);
    check_log_volume<NT>("CB, cube d = 20",
        volume_cooling_balls<AcceleratedBilliardWalk>(P, rng, error,
                                                      walk_length).first,
        20 * std::log(NT(2)), NT(0.3));
}

template <typename NT>
void call_test_sob_abw()
{
    typedef Cartesian<NT> Kernel;
    typedef typename Kernel::Point Point;
    typedef HPolytope<Point> Hpolytope;
    typedef SeededRNG<NT> RNGType;

    NT error = 1;
    unsigned int walk_length = 1;
    RNGType rng(1);

    Hpolytope P = generate_simplex<Hpolytope>(10, false);
    rng.set_seed(1);
    check_log_volume<NT>("SoB, simplex d = 10",
        std::log(volume_sequence_of_balls<AcceleratedBilliardWalk>(
                 P, rng, error, walk_length)),
        -std::lgamma(NT(11)), NT(0.45));   

    P = generate_cross<Hpolytope>(10, false);
    rng.set_seed(1);
    check_log_volume<NT>("SoB, cross-polytope d = 10",
        std::log(volume_sequence_of_balls<AcceleratedBilliardWalk>(
                 P, rng, error, walk_length)),
        10 * std::log(NT(2)) - std::lgamma(NT(11)), NT(0.2));  
}

TEST_CASE("abw_ball_containment") {
    call_test_containment<double>();
}

#ifndef DISABLE_HIGHS
TEST_CASE("abw_zonotope_containment") {
    call_test_zonotope_containment<double>();
}
#endif

TEST_CASE("cb_abw_exact") {
    call_test_cb_abw<double>();
}

TEST_CASE("sob_abw_exact") {
    call_test_sob_abw<double>();
}
