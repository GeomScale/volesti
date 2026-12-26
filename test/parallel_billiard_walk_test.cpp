// VolEsti (volume computation and sampling library)

// Copyright (c) 2026 Devansh Singh

// Licensed under GNU LGPL.3, see LICENCE file

// Regression tests for AcceleratedBilliardWalkParallel.  Each step skipped the
// facet left in facet_prev by the previous step, although the direction was new,
// and so could leave P through that facet.
//
// The samples must stay in P and match the exact second moment of a coordinate.

#include "doctest.h"
#include <algorithm>
#include <cmath>
#include <limits>

#include <boost/random.hpp>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "generators/boost_random_number_generator.hpp"
#include "generators/known_polytope_generators.h"
#include "random_walks/random_walks.hpp"
#include "sampling/random_point_generators.hpp"

typedef double NT;
typedef Cartesian<NT>::Point Point;
typedef HPolytope<Point> Hpolytope;
typedef BoostRandomNumberGenerator<boost::mt19937, NT> RNGType;

void check_walk(Hpolytope P, Point const& center, NT const& L, NT const& exact_second_moment)
{
    typedef AcceleratedBilliardWalkParallel WalkType;

    const unsigned int d = P.dimension(), N = 20000;
    P.normalize();
    const NT radius = (P.get_vec() - P.get_mat() * center.getCoefficients()).minCoeff();
    P.set_InnerBall(std::make_pair(center, radius));

    RNGType rng(d);
    rng.set_seed(1);
    WalkType::Walk<Hpolytope, RNGType> walk(P, L);
    WalkType::thread_parameters<NT, Point> params(d, P.num_of_hyperplanes());
    walk.get_starting_point(P, center, params, 1u, rng);

    NT worst = std::numeric_limits<NT>::lowest(), second_moment = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        walk.apply(P, params, 1u, rng);
        worst = std::max(worst, (P.get_mat() * params.p.getCoefficients() - P.get_vec()).maxCoeff());
        second_moment += params.p[0] * params.p[0] / NT(N);
    }
    CHECK(worst <= 1e-10);
    CHECK(std::abs(second_moment - exact_second_moment) <= 0.1 * exact_second_moment);
}

TEST_CASE("parallel_abw_cube")
{
    for (unsigned int d : {3u, 10u})
    {
        check_walk(generate_cube<Hpolytope>(d, false), Point(d), 2 * std::sqrt(NT(d)), NT(1) / 3);
    }
}

TEST_CASE("parallel_abw_simplex")
{
    for (unsigned int d : {3u, 10u})
    {
        Point center(d);
        for (unsigned int i = 0; i < d; ++i) center.set_coord(i, -NT(1) / (d + 1));
        check_walk(generate_simplex<Hpolytope>(d, false), center, std::sqrt(NT(2)),
                   NT(2) / ((d + 1) * (d + 2)));
    }
}
