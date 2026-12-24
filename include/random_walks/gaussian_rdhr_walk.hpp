// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2020 Vissarion Fisikopoulos
// Copyright (c) 2018-2020 Apostolos Chalkis

// Contributed and/or modified by Apostolos Chalkis, as part of Google Summer of Code 2018 program.

// Licensed under GNU LGPL.3, see LICENCE file

#ifndef RANDOM_WALKS_GAUSSIAN_RDHR_WALK_HPP
#define RANDOM_WALKS_GAUSSIAN_RDHR_WALK_HPP

#include "misc/interrupt.hpp"
#include "sampling/sphere.hpp"

#include "random_walks/gaussian_helpers.hpp"
#include "generators/boost_random_number_generator.hpp"


// Pick a point from the distribution exp(-a_i||x||^2) on the chord
// [lower, upper].  With b the chord's unit direction and z the point of its
// line closest to the mode (the origin), x = z + t b and
// ||x||^2 = ||z||^2 + t^2, so t follows exp(-a_i t^2) on the chord: the
// factor exp(-a_i ||z||^2) is constant along it and is left out.
template
<
    typename Point,
    typename NT,
    typename RandomNumberGenerator
>
void chord_random_point_generator_exp(Point &lower,
                                      Point & upper,
                                      const NT &a_i,
                                      Point &p,
                                      RandomNumberGenerator& rng)
{
    Point bef = upper - lower;
    const NT length = std::sqrt(bef.squared_length());
    if (!(length > NT(0)))
    {
        p = lower;
        return;
    }
    Point b = (NT(1) / length) * bef;
    const NT t_lower = lower.dot(b);
    Point z = lower - (t_lower * b);
    const NT t = truncated_gaussian_sample(t_lower, t_lower + length, a_i,
                                           rng);
    p = (t * b) + z;
}

// Random directions hit-and-run walk with spherical Gaussian target distribution

struct GaussianRDHRWalk
{

    struct parameters {};
    parameters param;

template
<
    typename Polytope,
    typename RandomNumberGenerator
>
struct Walk
{
    typedef typename Polytope::PointType Point;
    typedef typename Point::FT NT;

    Walk(Polytope&, Point const&, NT const& a, RandomNumberGenerator&) : _a_i(a)
    {}

    Walk(Polytope&, Point const&, NT const& a, RandomNumberGenerator&,
         parameters&) : _a_i(a)
    {}

    template
    <
        typename BallPolytope
    >
    inline void apply(BallPolytope const& P,
                      Point &p,
                      unsigned int const& walk_length,
                      RandomNumberGenerator &rng)
    {
        apply(P, p, _a_i, walk_length, rng);
    }

    template
    <
        typename BallPolytope
    >
    inline void apply(BallPolytope const& P,
                      Point &p,   // a point to start
                      NT const& a_i,
                      unsigned int const& walk_length,
                      RandomNumberGenerator &rng)
    {
        for (auto j = 0u; j < walk_length; ++j)
        {
            VOLESTI_CHECK_INTERRUPT();
            Point v = GetDirection<Point>::apply(p.dimension(), rng);
            std::pair <NT, NT> dbpair = P.line_intersect(p, v);

            NT min_plus = dbpair.first;
            NT max_minus = dbpair.second;
            Point upper = (min_plus * v) + p;
            Point lower = (max_minus * v) + p;

            chord_random_point_generator_exp(lower, upper, a_i, p, rng);
        }
    }

private:
    NT _a_i;
};

};


#endif // RANDOM_WALKS_GAUSSIAN_RDHR_WALK_HPP
