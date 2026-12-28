// VolEsti (volume computation and sampling library)

// Licensed under GNU LGPL.3, see LICENCE file

// Checks that Sam_Unit and Sam_arb_simplex never accept the same random
// integer twice, which would put the sampled point on the simplex boundary.

#include "doctest.h"
#include <chrono>
#include <cmath>
#include <limits>
#include <list>
#include <vector>

#include <boost/random.hpp>
#include "Eigen/Eigen"
#include "cartesian_geom/cartesian_kernel.h"
#include "sampling/simplex.hpp"

typedef double NT;
typedef Cartesian<NT> Kernel;
typedef typename Kernel::Point Point;
typedef Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic> MT;

// Engine that replays fixed numbers in [1, 2^31 - 1], so that
// uniform_int_distribution<>(1, 2^31 - 1) returns them unchanged.
// The first two draws are equal, which triggers the duplicate case.
struct ReplayEngine {
    typedef unsigned int result_type;
    static constexpr result_type min() { return 1; }
    static constexpr result_type max() { return 2147483647u; }
    std::vector<result_type> seq{5u << 20, 5u << 20, 9u << 20, 13u << 20};
    std::size_t k = 0;
    ReplayEngine(unsigned) {}
    void seed(unsigned) {}
    result_type operator()() { return seq[k++ % seq.size()]; }
};

// Minimal V-polytope type for Sam_arb_simplex: the triangle (0,0), (1,0), (0,1)
struct TriangleWithReplayRng {
    typedef ::MT MT;
    typedef ::NT NT;
    typedef ReplayEngine rngtype;
    typedef ::Point PolytopePoint;
    MT get_mat() const {
        MT V(3, 2);
        V << 0, 0,
             1, 0,
             0, 1;
        return V;
    }
};

template <typename PointList>
void check_strictly_inside_unit_simplex(PointList const& points, unsigned int dim)
{
    for (auto const& p : points) {
        NT sum = 0;
        for (unsigned int j = 0; j < dim; ++j) {
            CHECK(p[j] > 0);
            sum += p[j];
        }
        CHECK(sum < 1);
    }
}

TEST_CASE("sam_unit_repeated_draw") {
    std::list<Point> points;
    Sam_Unit<NT, ReplayEngine, Point>(3, 1, points, 1.0);
    REQUIRE(points.size() == 1);
    check_strictly_inside_unit_simplex(points, 3);
}

TEST_CASE("sam_arb_simplex_repeated_draw") {
    TriangleWithReplayRng P;
    std::list<Point> points;
    Sam_arb_simplex(P, 1, points);
    REQUIRE(points.size() == 1);
    // In this triangle the point's coordinates are its last two barycentric
    // coordinates, so the point is strictly inside iff both are positive and
    // their sum is below 1.
    check_strictly_inside_unit_simplex(points, 2);
}

TEST_CASE("sam_unit_random") {
    std::list<Point> points;
    Sam_Unit<NT, boost::mt19937, Point>(10, 1000, points, 42.0);
    REQUIRE(points.size() == 1000);
    check_strictly_inside_unit_simplex(points, 10);
}
