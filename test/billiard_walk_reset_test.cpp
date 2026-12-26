// VolEsti (volume computation and sampling library)

// Licensed under GNU LGPL.3, see LICENCE file

// Regression test for the uniform billiard walk after a reset.  A step that
// needs 50 * n reflections is abandoned and the walk goes back to the point
// where the step started, but the cached A * p and A * v were left at the
// abandoned position.  The next step measured its distances to the facets
// from the wrong point and walked out of P.  This happens as soon as L is
// large compared with the narrowest width of P, e.g. on a thin box with L set
// to its length.
//
// Every point must lie in P.  In the plane the walk still mixes well, so the
// mean of x_0^2 is also checked against its exact value 1/3; the tolerance is
// about twice the largest error over seeds 1-10.  In dimension 5 about four
// steps in five are reset, so the walk mixes too slowly for a check on the
// mean.

#include "doctest.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

#include <boost/random.hpp>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "generators/boost_random_number_generator.hpp"
#include "random_walks/uniform_billiard_walk.hpp"

// The box [-1, 1] x [-eps, eps]^(d-1).
template <typename Hpolytope>
Hpolytope thin_box(unsigned int d, typename Hpolytope::NT eps)
{
    typedef typename Hpolytope::MT MT;
    typedef typename Hpolytope::VT VT;
    typedef typename Hpolytope::PointType Point;
    MT A(2 * d, d);
    A << MT::Identity(d, d), -MT::Identity(d, d);
    VT b = VT::Constant(2 * d, eps);
    b(0) = 1;
    b(d) = 1;
    Hpolytope P(d, A, b);
    P.set_InnerBall(std::make_pair(Point(d), eps));
    return P;
}

template <typename NT>
void test_billiard_after_reset(unsigned int d, NT eps, unsigned int seed)
{
    typedef Cartesian<NT> Kernel;
    typedef typename Kernel::Point Point;
    typedef HPolytope<Point> Hpolytope;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT> RNG;

    Hpolytope P = thin_box<Hpolytope>(d, eps);
    RNG rng(d);
    rng.set_seed(seed);
    // L is the length of the box, so many steps need more than 50 * d
    // reflections and are reset
    BilliardWalk::Walk<Hpolytope, RNG> walk(P, Point(d), rng,
                                            BilliardWalk::parameters(2.0, true));

    const int N = 5000;
    Point p(d);
    NT worst = std::numeric_limits<NT>::lowest(), mean_x2 = 0;
    for (int i = 0; i < N; ++i) {
        walk.apply(P, p, 1u, rng);
        worst = std::max(worst, (P.get_mat() * p.getCoefficients() - P.get_vec()).maxCoeff());
        mean_x2 += p[0] * p[0] / N;
    }
    std::cout << "d = " << d << ", eps = " << eps << ", seed = " << seed
              << ": largest violation " << worst
              << ", mean of x_0^2 " << mean_x2 << " (exact 1/3)" << std::endl;
    CHECK(worst <= NT(1e-10));
    if (d == 2) {
        CHECK(std::abs(mean_x2 - NT(1) / NT(3)) < NT(0.05));
    }
}

TEST_CASE("billiard_reset") {
    for (unsigned int seed = 1; seed <= 3; ++seed) {
        test_billiard_after_reset<double>(2, 1e-2, seed);
        test_billiard_after_reset<double>(2, 1e-3, seed);
        test_billiard_after_reset<double>(5, 1e-3, seed);
    }
}
