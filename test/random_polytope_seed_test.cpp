// VolEsti (volume computation and sampling library)

// Copyright (c) 2026 Vissarion Fisikopoulos
// Copyright (c) 2026 Apostolos Chalkis

// Licensed under GNU LGPL.3, see LICENCE file

// Without a seed the random generators must return a different polytope in
// every call, and with a seed they must be reproducible.

#include "doctest.h"

#include <boost/random.hpp>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "generators/h_polytopes_generator.h"
#include "generators/order_polytope_generator.h"

typedef double NT;
typedef Cartesian<NT>::Point Point;
typedef HPolytope<Point> Hpolytope;
typedef boost::mt19937 RNGType;

template <typename Generator>
void check_seed(Generator generate)
{
    CHECK(generate().get_mat() != generate().get_mat());
    CHECK(generate(0).get_mat() == generate(0).get_mat());
    CHECK(generate(127).get_mat() == generate(127).get_mat());
    CHECK(generate(127).get_mat() != generate(0).get_mat());
}

TEST_CASE("random_hpoly_seed") {
    check_seed([](auto... seed) {
        return random_hpoly<Hpolytope, RNGType>(5, 20, seed...);
    });
}

TEST_CASE("skinny_random_hpoly_seed") {
    check_seed([](auto... seed) {
        return skinny_random_hpoly<Hpolytope, NT, RNGType>(5, 20, false, NT(1000), seed...);
    });
}

TEST_CASE("random_orderpoly_seed") {
    check_seed([](auto... seed) {
        return random_orderpoly<Hpolytope, NT>(10, 40, seed...);
    });
}
