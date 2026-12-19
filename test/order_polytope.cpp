// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2020 Vissarion Fisikopoulos
// Copyright (c) 2018-2020 Apostolos Chalkis
// Copyright (c) 2021- Vaibhav Thakkar

// Contributed by Vaibhav Thakkar, as part of Google Summer of Code 2021 program.

// Licensed under GNU LGPL.3, see LICENCE file

#include "doctest.h"
#include <fstream>
#include <iostream>


#include <boost/random.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>

#include "cartesian_geom/cartesian_kernel.h"
#include "cartesian_geom/point.h"
#include "convex_bodies/orderpolytope.h"
#include "convex_bodies/hpolytope.h"

#include "generators/order_polytope_generator.h"

#include "misc/poset.h"
#include "misc/misc.h"



template <typename NT>
void call_test_reflection() {
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point Point;
    typedef typename OrderPolytope<Point>::VT VT;
    typedef typename Poset::RT RT;
    typedef typename Poset::RV RV;

    // Create Poset, 4 elements, a0 <= a1, a0 <= a2, a1 <= a3
    RV poset_data{{0, 1}, {0, 2}, {1, 3}};
    Poset poset(4, poset_data);
    
    // Initialize order polytope from the poset
    OrderPolytope<Point> OP(poset);
    unsigned int d = OP.dimension(), m = OP.num_of_hyperplanes();

    // no need to explicitly normalize the Polytope's matrix, it is handled inside the function itself
    std::cout << "compute reflection of an incident ray with the facet number 2d (the first relation facet)" << std::endl;
    Point ray = Point::all_ones(OP.dimension());
    ray.set_coord(0, 1.5);
    
    Point expected_reflected_ray = Point::all_ones(OP.dimension());
    expected_reflected_ray.set_coord(1, 1.5);

    OP.compute_reflection(ray, Point(), 2*OP.dimension());
    CHECK( (expected_reflected_ray == ray) );
}


template <typename NT>
void call_test_line_intersect() {
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point Point;
    typedef typename OrderPolytope<Point>::VT VT;
    typedef typename Poset::RT RT;
    typedef typename Poset::RV RV;

    // Create Poset, 3 elements, no relations (as easy to verify manually)
    RV poset_data{};
    Poset poset(3, poset_data);
    
    // Initialize order polytope from the poset
    OrderPolytope<Point> OP(poset);
    unsigned int d = OP.dimension(), m = OP.num_of_hyperplanes();

    // intersection of the order polytope with ray from (0.5, 0.5, 0.5) and parallel to x-axis
    Point start_point(OP.dimension(), std::vector<double>(OP.dimension(), 0.5));
    Point expected_intersection(OP.dimension(), std::vector<double>(OP.dimension(), 0.5));
    expected_intersection.set_coord(0, 1.0);

    Point direction = expected_intersection - start_point;
    std::pair<double, double> curr_res = OP.line_intersect(start_point, direction, true);
    Point intersect_point = start_point + curr_res.first * direction;

    CHECK( (intersect_point == expected_intersection) );
}

template <typename NT>
void call_test_vec_mult() {
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point Point;
    typedef typename OrderPolytope<Point>::VT VT;
    typedef typename Poset::RT RT;
    typedef typename Poset::RV RV;

    // Create Poset, 4 elements, a0 <= a3, a1 <= a3, a2 <= a3
    RV poset_data{{0, 3}, {1, 3}, {2, 3}};
    Poset poset(4, poset_data);
    
    // Initialize order polytope from the poset
    OrderPolytope<Point> OP(poset);
    unsigned int d = OP.dimension(), m = OP.num_of_hyperplanes();
    
    // multiply by all 1-vector (Ax)
    VT x = Eigen::MatrixXd::Constant(d, 1, 1.0);                            // d x 1 vector
    VT expected_res_vector = -Eigen::MatrixXd::Constant(m, 1, 1.0);         // m x 1 vector
    expected_res_vector.block(d, 0, d, 1) = Eigen::MatrixXd::Constant(d, 1, 1.0);
    expected_res_vector.block(2*d, 0, m - 2*d, 1) = Eigen::MatrixXd::Zero(m - 2*d, 1);

    VT Ax = OP.vec_mult(x);
    CHECK((expected_res_vector - Ax).norm() == 0);

    // multiply by all 1-vector (A^t x)
    x = Eigen::MatrixXd::Constant(m, 1, 1.0);                        // m x 1 vector
    expected_res_vector = Eigen::MatrixXd::Constant(d, 1, 1.0);      // d x 1 vector (entries = (1, 1, 1, -3))
    expected_res_vector(3, 0) = -3.0;

    VT At_x = OP.vec_mult(x, true);
    CHECK((expected_res_vector - At_x).norm() == 0);
}


// The coordinate oracles must return the same chord as line_intersect along the axis,
// before and after the facets are normalized
template <typename NT>
void call_test_line_intersect_coord() {
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point Point;
    typedef typename OrderPolytope<Point>::VT VT;
    typedef typename Poset::RV RV;

    // Create Poset, 4 elements, a0 <= a1, a0 <= a2, a1 <= a3
    RV poset_data{{0, 1}, {0, 2}, {1, 3}};
    Poset poset(4, poset_data);

    for (bool normalize : {false, true}) {
        OrderPolytope<Point> OP(poset);
        if (normalize) OP.normalize();
        unsigned int d = OP.dimension();

        for (unsigned int prev = 0; prev < d; ++prev) {
            for (unsigned int coord = 0; coord < d; ++coord) {
                Point r_prev(4, {0.2, 0.4, 0.6, 0.8});
                VT lamdas = VT::Zero(OP.num_of_hyperplanes());
                OP.line_intersect_coord(r_prev, prev, lamdas);

                // a move along the coordinate prev, as in a step of the CDHR walk
                Point r = r_prev;
                r.set_coord(prev, r[prev] + 0.05);
                std::pair<NT, NT> chord = OP.line_intersect_coord(r, r_prev, coord, prev, lamdas);

                Point e(d);
                e.set_coord(coord, 1.0);
                std::pair<NT, NT> expected = OP.line_intersect(r, e);

                CHECK(chord.first == doctest::Approx(expected.first));
                CHECK(chord.second == doctest::Approx(expected.second));
            }
        }
    }
}


template <typename NT>
void call_test_basics() {
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point Point;
    typedef typename OrderPolytope<Point>::VT VT;
    typedef typename Poset::RT RT;
    typedef typename Poset::RV RV;

    // Create Poset, 4 elements, a0 <= a1, a0 <= a2, a1 <= a3
    RV poset_data{{0, 1}, {0, 2}, {1, 3}};
    Poset poset(4, poset_data);
    CHECK(poset.num_elem() == 4);
    CHECK(poset.num_relations() == 3);

    
    // Initialize order polytope from the poset
    OrderPolytope<Point> OP(poset);
    unsigned int d = OP.dimension(), m = OP.num_of_hyperplanes();
    CHECK(d == 4);
    CHECK(m == 2*4 + 3);


    VT expected_dist_vector = Eigen::MatrixXd::Zero(m, 1);
    expected_dist_vector.block(d, 0, d, 1) = Eigen::MatrixXd::Constant(d, 1, 1.0);
    VT ret_dists_vector = Eigen::Map< VT >(OP.get_dists(0.0).data(), m);
    CHECK( (expected_dist_vector - ret_dists_vector).norm() == 0 );
    
    CHECK(OP.is_in(Point(4, {0.0, 0.5, 1.0, 1.0})) == -1);
    CHECK(OP.is_in(Point(4, {1.0, 0.5, 1.0, 1.0})) == 0);   // a0 <= a1 violated
    CHECK(OP.is_in(Point(4, {0.5, 0.5, 0.0, 1.0})) == 0);   // a0 <= a2 violated
    CHECK(OP.is_in(Point(4, {-0.1, 0.5, 1.0, 1.0})) == 0);  // a0 >= 0 violated
    CHECK(OP.is_in(Point(4, {1.0, 0.5, 1.0, 1.1})) == 0);   // a3 <= 1 violated

    // Create a random Order Polytope of dimension 10 with 30 facets as an Hpolytope class
    HPolytope<Point> HP = random_orderpoly<HPolytope<Point>, NT>(10, 30);

    d = HP.dimension();
    m = HP.num_of_hyperplanes();

    CHECK(d == 10);
    CHECK(m == 30);
    
}


TEST_CASE("basics") {
    call_test_basics<double>();
}

TEST_CASE("line_intersect") {
    call_test_line_intersect<double>();
}

TEST_CASE("line_intersect_coord") {
    call_test_line_intersect_coord<double>();
}

TEST_CASE("reflection") {
    call_test_reflection<double>();
}

TEST_CASE("vec_mult") {
    call_test_vec_mult<double>();
}