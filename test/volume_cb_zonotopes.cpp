// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2020 Vissarion Fisikopoulos
// Copyright (c) 2018-2020 Apostolos Chalkis

// Licensed under GNU LGPL.3, see LICENCE file

#include "doctest.h"
#include <fstream>
#include <iostream>

#include <boost/random.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>

#include "misc/misc.h"
#include "random_walks/random_walks.hpp"

#include "volume/volume_sequence_of_balls.hpp"
#include "volume/volume_cooling_gaussians.hpp"
#include "volume/volume_cooling_balls.hpp"
#include "volume/volume_cooling_hpoly.hpp"

#include "volume/exact_vols.h"
#include "generators/z_polytopes_generators.h"

template <typename NT>
NT factorial(NT n)
{
    return (n == 1 || n == 0) ? 1 : factorial(n - 1) * n;
}

template <typename NT>
void test_values(NT volume, NT expected, NT exact)
{
    std::cout << "Computed volume " << volume << std::endl;
    std::cout << "Expected volume = " << expected << std::endl;
    std::cout << "Relative error (expected) = "
              << std::abs((volume-expected)/expected) << std::endl;
    std::cout << "Relative error (exact) = "
              << std::abs((volume-exact)/exact) << std::endl;
    CHECK((std::abs((volume - exact)/exact) < 0.2 || 
           std::abs((volume - expected)/expected) < 0.00001));
}

template <class Polytope>
void test_volume_hpoly(Polytope &P,
                 double const& expectedBall,
                 double const& expectedCDHR,
                 double const& expectedRDHR,
                 double const& expectedBilliard,
                 double const& exact)
{
    typedef typename Polytope::PointType Point;
    typedef typename Point::FT NT;
    typedef typename Polytope::MT MT;
    typedef typename Polytope::VT VT;
    typedef HPolytope<Point> Hpolytope;

    // Setup the parameters
    int walk_len = 1, dim = P.dimension();
    NT e = 0.1, volume;
    MT G = P.get_mat();
    VT b = P.get_vec();

    // Estimate the volume
    std::cout << "Number type: " << typeid(NT).name() << std::endl;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 5> RNGType;

    //TODO: low accuracy in high dimensions
    //NT volume = volume_cooling_balls<BallWalk, RNGType>(HP, e, walk_len);
    //test_values(volume, expectedBall, exact);
    Polytope P1(dim, G, b);
    volume = volume_cooling_hpoly<CDHRWalk, RNGType, Hpolytope>(P1, e, walk_len);
    test_values(volume, expectedCDHR, exact);

    Polytope P2(dim, G, b);
    volume = volume_cooling_hpoly<RDHRWalk, RNGType, Hpolytope>(P2, e, walk_len);
    test_values(volume, expectedRDHR, exact);

    Polytope P3(dim, G, b);
    volume = volume_cooling_hpoly<BilliardWalk, RNGType, Hpolytope>(P3, e, walk_len);
    test_values(volume, expectedBilliard, exact);
}

template <class Polytope>
void test_volume_balls(Polytope &P,
                       double const& expectedBall,
                       double const& expectedCDHR,
                       double const& expectedRDHR,
                       double const& expectedBilliard,
                       double const& exact)
{
    typedef typename Polytope::PointType Point;
    typedef typename Point::FT NT;
    typedef typename Polytope::MT MT;
    typedef typename Polytope::VT VT;
    typedef HPolytope<Point> Hpolytope;

    // Setup the parameters
    int walk_len = 1, dim = P.dimension();
    NT e = 0.1, volume;
    MT G = P.get_mat();
    VT b = P.get_vec();

    // Estimate the volume
    std::cout << "Number type: " << typeid(NT).name() << std::endl;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 5> RNGType;

    Polytope P1(dim, G, b);
    volume = volume_cooling_balls<CDHRWalk, RNGType>(P1, e, walk_len).second;
    test_values(volume, expectedCDHR, exact);

    Polytope P2(dim, G, b);
    volume = volume_cooling_balls<RDHRWalk, RNGType>(P2, e, walk_len).second;
    test_values(volume, expectedRDHR, exact);

    Polytope P3(dim, G, b);
    volume = volume_cooling_balls<BilliardWalk, RNGType>(P3, e, walk_len).second;
    test_values(volume, expectedBilliard, exact);
}


template <typename NT>
void call_test_uniform_generator(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef boost::mt19937            RNGType;
    typedef Zonotope<Point> zonotope;
    zonotope P;

    P = gen_zonotope_uniform<zonotope, RNGType>(5, 10, 127);
    NT exact_vol = exact_zonotope_vol<NT>(P);
    test_volume_hpoly(P, exact_vol, exact_vol, exact_vol, exact_vol, exact_vol);
    test_volume_balls(P, exact_vol, exact_vol, exact_vol, exact_vol, exact_vol);

    P = gen_zonotope_uniform<zonotope, RNGType>(10, 15, 211);
    exact_vol = exact_zonotope_vol<NT>(P);
    test_volume_hpoly(P,
                      0,
                      6.95342e+20,
                      7.27889 * std::pow(10,20),
                      7.18605 * std::pow(10,20),
                      exact_vol);
    test_volume_balls(P,
                      0,
                      3.42945 * std::pow(10,20),
                      4.68065 * std::pow(10,20),
                      6.45698 * std::pow(10,20),
                      exact_vol);
}


template <typename NT>
void call_test_exact_volume(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef Zonotope<Point> zonotope;
    typedef typename zonotope::MT MT;
    typedef typename zonotope::VT VT;

    MT V = MT::Identity(4, 4);
    zonotope cube(4, V, VT::Ones(4));
    CHECK(std::abs(exact_zonotope_vol<NT>(cube) - 16.0) < 1e-10);

    MT H(3, 2);
    H << 1, 0,
         0, 1,
         1, 1;
    zonotope hexagon(2, H, VT::Ones(3));
    CHECK(std::abs(exact_zonotope_vol<NT>(hexagon) - 12.0) < 1e-10);

    MT S(2, 3);
    S << 1, 0, 0,
         0, 1, 0;
    zonotope flat(3, S, VT::Ones(2));
    CHECK(exact_zonotope_vol<NT>(flat) == 0.0);
}

TEST_CASE("exact_zonotope_volume") {
    call_test_exact_volume<double>();
}

TEST_CASE("uniform_zonotopes") {
    call_test_uniform_generator<double>();
    //call_test_cube_float<float>();
}

