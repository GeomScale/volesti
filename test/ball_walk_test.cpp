// VolEsti (volume computation and sampling library)

// Licensed under GNU LGPL.3, see LICENCE file

#include "doctest.h"
#include <cmath>
#include <limits>
#include <list>
#include <stdexcept>
#include <utility>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "random_walks/random_walks.hpp"
#include "sampling/sampling.hpp"

typedef double NT;
typedef Cartesian<NT> Kernel;
typedef Kernel::Point Point;
typedef HPolytope<Point> HPoly;
typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;

struct MockPolytope {
    typedef Point PointType;
    unsigned int d;
    NT radius;
    unsigned int dimension() const { return d; }
    std::pair<Point, NT> InnerBall() const { return {Point(d), radius}; }
};

typedef BallWalk::Walk<MockPolytope, RNGType> MockWalk;

NT mock_delta(unsigned int d, NT radius) {
    MockPolytope P{d, radius};
    return MockWalk::compute_delta(P);
}

HPoly make_cube(unsigned int d) {
    typedef HPoly::MT MT;
    typedef HPoly::VT VT;
    MT A(2 * d, d);
    VT b = VT::Ones(2 * d);
    A.topRows(d) = MT::Identity(d, d);
    A.bottomRows(d) = -MT::Identity(d, d);
    return HPoly(d, A, b);
}

TEST_CASE("ball_walk_validation") {
    CHECK(mock_delta(3, 1.0) == doctest::Approx(4.0 / std::sqrt(3.0)));
    CHECK(mock_delta(2, 1.0) == doctest::Approx(4.0 / std::sqrt(2.0)));
    CHECK(mock_delta(1, 2.0) == doctest::Approx(8.0));

    CHECK_THROWS_AS(mock_delta(0, 1.0), std::invalid_argument);
    CHECK_THROWS_AS(mock_delta(3, 0.0), std::invalid_argument);
    CHECK_THROWS_AS(mock_delta(3, -1.0), std::invalid_argument);
    CHECK_THROWS_AS(mock_delta(3, std::numeric_limits<NT>::quiet_NaN()),
                    std::invalid_argument);
    CHECK_THROWS_AS(mock_delta(3, std::numeric_limits<NT>::infinity()),
                    std::invalid_argument);

    MockPolytope P{3, 1.0};
    RNGType rng(3);
    Point p(3);

    CHECK_THROWS_AS(MockWalk(P, p, rng, BallWalk::parameters(0.0, true)),
                    std::invalid_argument);
    CHECK_THROWS_AS(MockWalk(P, p, rng, BallWalk::parameters(-1.0, true)),
                    std::invalid_argument);
    CHECK_THROWS_AS(MockWalk(P, p, rng,
                    BallWalk::parameters(std::numeric_limits<double>::quiet_NaN(), true)),
                    std::invalid_argument);
    CHECK_THROWS_AS(MockWalk(P, p, rng,
                    BallWalk::parameters(std::numeric_limits<double>::infinity(), true)),
                    std::invalid_argument);

    MockWalk walk(P, p, rng, BallWalk::parameters(1.5, true));
    CHECK_NOTHROW(walk.update_delta(2.0));
    CHECK_THROWS_AS(walk.update_delta(0.0), std::invalid_argument);
    CHECK_THROWS_AS(walk.update_delta(-1.0), std::invalid_argument);
    CHECK_THROWS_AS(walk.update_delta(std::numeric_limits<NT>::quiet_NaN()),
                    std::invalid_argument);
    CHECK_THROWS_AS(walk.update_delta(std::numeric_limits<NT>::infinity()),
                    std::invalid_argument);
}

TEST_CASE("ball_walk_inner_ball_required") {
    HPoly P = make_cube(3);
    RNGType rng(3);
    Point start(3);
    std::list<Point> points;

    CHECK_THROWS_AS(uniform_sampling<BallWalk>(points, P, rng, 5, 10, start, 0),
                    std::invalid_argument);

    P.ComputeInnerBall();
    CHECK_NOTHROW(uniform_sampling<BallWalk>(points, P, rng, 5, 10, start, 0));
    CHECK(points.size() == 10);
    for (const Point& pt : points) {
        CHECK(P.is_in(pt) == -1);
    }
}

TEST_CASE("ball_walk_low_dimensions") {
    for (unsigned int d : {1u, 2u, 3u}) {
        HPoly P = make_cube(d);
        P.ComputeInnerBall();
        RNGType rng(d);
        Point start(d);
        std::list<Point> points;
        uniform_sampling<BallWalk>(points, P, rng, 5, 40, start, 5);
        CHECK(points.size() == 40);
        bool moved = false;
        for (const Point& pt : points) {
            CHECK(P.is_in(pt) == -1);
            if ((pt.getCoefficients() - start.getCoefficients()).squaredNorm() > 1e-12)
                moved = true;
        }
        CHECK(moved);
    }
}
