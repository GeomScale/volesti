// VolEsti (volume computation and sampling library)

// Licensed under GNU LGPL.3, see LICENCE file

#include "doctest.h"
#include <cmath>
#include <stdexcept>
#include <vector>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "diagnostics/scaling_ratio.hpp"

typedef double NT;
typedef Cartesian<NT> Kernel;
typedef Kernel::Point Point;
typedef HPolytope<Point> HPoly;

HPoly make_square() {
    typedef HPoly::MT MT;
    typedef HPoly::VT VT;
    MT A(4, 2);
    A << 1, 0,
        -1, 0,
         0, 1,
         0, -1;
    VT b = VT::Ones(4);
    return HPoly(2, A, b);
}

TEST_CASE("scaling_ratio_boundary_2d") {
    typedef HPoly::MT MT;
    const HPoly P = make_square();
    const std::vector<NT> vals = {-0.8, -0.4, 0.0, 0.4, 0.8};
    MT samples(2, 20);
    unsigned col = 0;
    for (NT t : vals) { samples.col(col++) << 1.0, t; }
    for (NT t : vals) { samples.col(col++) << -1.0, t; }
    for (NT t : vals) { samples.col(col++) << t, 1.0; }
    for (NT t : vals) { samples.col(col++) << t, -1.0; }

    auto [scale, coverage, max_dev, avg_dev] =
        scaling_ratio_boundary_test(P, samples);
    CHECK(scale.size() == 10);
    CHECK(coverage.rows() == 4);
    CHECK(coverage.cols() == 10);
    CHECK(max_dev.size() == 4);
    CHECK(avg_dev.size() == 4);
    CHECK(scale.allFinite());
    CHECK(coverage.allFinite());
    CHECK(max_dev.allFinite());
    CHECK(avg_dev.allFinite());
    CHECK((coverage.array() >= 0.0).all());
    CHECK((coverage.array() <= 1.0).all());

    auto again = scaling_ratio_boundary_test(P, samples);
    CHECK(std::get<0>(again) == scale);
    CHECK(std::get<1>(again) == coverage);
    CHECK(std::get<2>(again) == max_dev);
    CHECK(std::get<3>(again) == avg_dev);

    MT one_facet(2, 5);
    for (unsigned i = 0; i < 5; ++i) one_facet.col(i) << 1.0, vals[i];
    auto partial = scaling_ratio_boundary_test(P, one_facet);
    const auto& partial_coverage = std::get<1>(partial);
    CHECK(partial_coverage.allFinite());
    for (int f = 1; f < 4; ++f) {
        for (int k = 0; k < 10; ++k) {
            CHECK(partial_coverage(f, k) == 0.0);
        }
    }
}

TEST_CASE("scaling_ratio_boundary_empty_samples") {
    typedef HPoly::MT MT;
    const HPoly P = make_square();
    MT samples(2, 0);
    auto [scale, coverage, max_dev, avg_dev] =
        scaling_ratio_boundary_test(P, samples);
    CHECK(scale.isZero(0));
    CHECK(coverage.isZero(0));
    CHECK(max_dev.isZero(0));
    CHECK(avg_dev.isZero(0));
}

TEST_CASE("scaling_ratio_boundary_low_dim") {
    typedef HPoly::MT MT;
    typedef HPoly::VT VT;
    MT A(2, 1);
    A << 1, -1;
    VT b = VT::Ones(2);
    HPoly P(1, A, b);
    MT samples(1, 4);
    samples << 1, -1, 0.5, 0;
    CHECK_THROWS_AS(scaling_ratio_boundary_test(P, samples), std::invalid_argument);
}
