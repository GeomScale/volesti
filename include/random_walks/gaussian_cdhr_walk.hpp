// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2020 Vissarion Fisikopoulos
// Copyright (c) 2018-2020 Apostolos Chalkis

// Licensed under GNU LGPL.3, see LICENCE file

#ifndef RANDOM_WALKS_GAUSSIAN_CDHR_WALK_HPP
#define RANDOM_WALKS_GAUSSIAN_CDHR_WALK_HPP

#include "misc/interrupt.hpp"

#include "sampling/sphere.hpp"
#include "generators/boost_random_number_generator.hpp"
#include "random_walks/gaussian_helpers.hpp"

// Pick a point from the distribution exp(-a_i||x||^2) on the coordinate chord
// [l, u]: along a coordinate the other coordinates are fixed, so this is the
// one-dimensional density exp(-a_i x^2) on [l, u]
template
<
    typename NT,
    typename RandomNumberGenerator
>
NT chord_random_point_generator_exp_coord(const NT &l,
                                          const NT &u,
                                          const NT &a_i,
                                          RandomNumberGenerator& rng)
{
    return truncated_gaussian_sample(l, u, a_i, rng);
}


// Coordinate directions hit-and-run walk with spherical Gaussian target distribution

struct GaussianCDHRWalk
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

    Walk(Polytope& P,
         Point const& p,
         NT const& a_i,
         RandomNumberGenerator &rng)
    {
        initialize(P, p, a_i, rng);
    }

    Walk(Polytope& P,
         Point const& p,
         NT const& a_i,
         RandomNumberGenerator& rng,
         parameters&)
    {
        initialize(P, p, a_i, rng);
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
            auto rand_coord_prev = _rand_coord;
            _rand_coord = rng.sample_uidist();
            std::pair <NT, NT> bpair =
                    P.line_intersect_coord(_p, _p_prev, _rand_coord,
                                           rand_coord_prev, _lamdas);
            NT dis = chord_random_point_generator_exp_coord
                        (_p[_rand_coord] + bpair.second,
                         _p[_rand_coord] + bpair.first,
                         a_i,
                         rng);
            _p_prev = _p;
            _p.set_coord(_rand_coord, dis);
        }
        p = _p;
    }

private :

    template <typename BallPolytope>
    inline void initialize(BallPolytope const& P,
                           Point const& p,
                           NT const& a_i,
                           RandomNumberGenerator &rng)
    {
        _lamdas.setZero(P.num_of_hyperplanes());
        _rand_coord = rng.sample_uidist();
        _p = p;
        std::pair <NT, NT> bpair = P.line_intersect_coord(_p, _rand_coord, _lamdas);
        NT dis = chord_random_point_generator_exp_coord
                    (_p[_rand_coord] + bpair.second,
                     _p[_rand_coord] + bpair.first,
                     a_i, rng);
        _p_prev = p;
        _p.set_coord(_rand_coord, dis);
    }

    unsigned int _rand_coord;
    Point _p;
    Point _p_prev;
    typename Point::Coeff _lamdas;
};

};

#endif // RANDOM_WALKS_GAUSSIAN_CDHR_WALK_HPP
