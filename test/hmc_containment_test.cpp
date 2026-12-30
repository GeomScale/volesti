// VolEsti (volume computation and sampling library)

// Licensed under GNU LGPL.3, see LICENCE file

#include "doctest.h"
#include <vector>
#include <boost/random.hpp>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "generators/boost_random_number_generator.hpp"
#include "generators/known_polytope_generators.h"
#include "ode_solvers/ode_solvers.hpp"
#include "random_walks/random_walks.hpp"

typedef Cartesian<double> Kernel;
typedef Kernel::Point Point;
typedef HPolytope<Point> HPoly;
typedef BoostRandomNumberGenerator<boost::mt19937, double, 3> RNG;

struct TestParams { unsigned int order = 2; double L = 1, m = 1, kappa = 1; };

struct TestGrad {
    typedef std::vector<Point> pts;
    TestParams params;
    Point operator()(unsigned int const& i, pts const& xs, double const&) const {
        if (i == params.order - 1) return (-1.0) * xs[0];
        return xs[i + 1];
    }
};

struct TestFunc {
    TestParams params;
    double operator()(Point const& x) const { return 0.5 * x.dot(x); }
};

TEST_CASE("hmc_containment") {
    typedef LeapfrogODESolver<Point, double, HPoly, TestGrad> Solver;

    for (double eta : {0.333, 0.05, 0.01}) {
        for (int walk_len : {1, 5}) {
            HPoly P = generate_cube<HPoly>(3, false);
            TestGrad F;
            TestFunc f;
            RNG rng(1);
            Point x0(3);
            HamiltonianMonteCarloWalk::parameters<double, TestGrad> params(F, 3);
            params.eta = eta;
            HamiltonianMonteCarloWalk::Walk<Point, HPoly, RNG, TestGrad, TestFunc, Solver>
                walk(&P, x0, F, f, params);
            for (int i = 0; i < 100; ++i) {
                walk.apply(rng, walk_len);
                double violation =
                    (P.get_mat() * walk.x.getCoefficients() - P.get_vec()).maxCoeff();
                CHECK(violation <= 0.0);
            }
        }
    }
}

TEST_CASE("nuts_hmc_containment") {
    typedef LeapfrogODESolver<Point, double, HPoly, TestGrad> Solver;

    HPoly P = generate_cube<HPoly>(3, false);
    TestGrad F;
    TestFunc f;
    RNG rng(1);
    Point x0(3);
    NutsHamiltonianMonteCarloWalk::parameters<double, TestGrad> params(F, 3);
    NutsHamiltonianMonteCarloWalk::Walk<Point, HPoly, RNG, TestGrad, TestFunc, Solver>
        walk(&P, x0, F, f, params, false);
    walk.burnin(rng);
    for (int i = 0; i < 200; ++i) {
        walk.apply(rng);
        double violation =
            (P.get_mat() * walk.x.getCoefficients() - P.get_vec()).maxCoeff();
        CHECK(violation <= 0.0);
    }
}
