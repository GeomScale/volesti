// VolEsti (volume computation and sampling library)

// Licensed under GNU LGPL.3, see LICENCE file

// Checks that generate_cube uses its scale argument in both representations.

#include "doctest.h"
#include <cmath>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "convex_bodies/vpolytope.h"
#include "generators/known_polytope_generators.h"

typedef double NT;
typedef Cartesian<NT> Kernel;
typedef typename Kernel::Point Point;
typedef HPolytope<Point> Hpolytope;
typedef VPolytope<Point> Vpolytope;

void call_test_cube_scale(unsigned int dim, NT scale)
{
    Hpolytope HP = generate_cube<Hpolytope>(dim, false, scale);
    auto b = HP.get_vec();
    CHECK(b.size() == 2 * dim);
    for (int i = 0; i < b.size(); ++i) {
        CHECK(b(i) == doctest::Approx(scale));
    }

    Vpolytope VP = generate_cube<Vpolytope>(dim, true, scale);
    auto V = VP.get_mat();
    CHECK(V.rows() == (1 << dim));
    CHECK(V.cols() == dim);
    for (int i = 0; i < V.rows(); ++i) {
        for (int j = 0; j < V.cols(); ++j) {
            CHECK(std::abs(V(i, j)) == doctest::Approx(scale));
        }
    }
}

TEST_CASE("cube_scale") {
    call_test_cube_scale(2, 1.0);
    call_test_cube_scale(2, 3.0);
    call_test_cube_scale(4, 0.5);
}
