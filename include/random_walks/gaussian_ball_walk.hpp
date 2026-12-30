// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2020 Vissarion Fisikopoulos
// Copyright (c) 2018-2020 Apostolos Chalkis

// Licensed under GNU LGPL.3, see LICENCE file

#ifndef RANDOM_WALKS_GAUSSIAN_BALL_WALK_HPP
#define RANDOM_WALKS_GAUSSIAN_BALL_WALK_HPP

#include <cmath>
#include <stdexcept>

#include "misc/interrupt.hpp"

#include "sampling/sphere.hpp"
#include "random_walks/gaussian_helpers.hpp"

// Ball walk with spherical Gaussian target distribution.
// The walk assumes a polytope of positive dimension with a computed, strictly
// positive inner ball radius, a positive finite scale parameter, and a strictly
// positive finite step size.

struct GaussianBallWalk
{

    GaussianBallWalk(double L)
            :   param(L, true)
    {}

    GaussianBallWalk()
            :   param(0, false)
    {}

    struct parameters
    {
        parameters(double L, bool set)
                :   m_L(L), set_delta(set)
        {}
        double m_L;
        bool set_delta;
    };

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

    template <typename GenericPolytope>
    static inline NT compute_delta(GenericPolytope& P, NT const& a)
    {
        if (P.dimension() == 0)
            throw std::invalid_argument("GaussianBallWalk requires a polytope of positive dimension");
        NT radius = (P.InnerBall()).second;
        if (!(radius > NT(0)) || !std::isfinite(radius))
            throw std::invalid_argument("GaussianBallWalk requires a strictly positive inner ball radius");
        if (!(a > NT(0)) || !std::isfinite(a))
            throw std::invalid_argument("GaussianBallWalk requires a positive finite scale parameter");
        //return ((P.InnerBall()).second * NT(4)) / NT(P.dimension());
        return (NT(4) * radius) / std::sqrt(std::max(NT(1), a) * NT(P.dimension()));
    }

    Walk (Polytope& P, Point const& p, NT const& a,
          RandomNumberGenerator &rng)
    {
        if (!(a > NT(0)) || !std::isfinite(a))
            throw std::invalid_argument("GaussianBallWalk requires a positive finite scale parameter");
        _delta = compute_delta(P, a);
    }

    Walk (Polytope& P,
          Point const& p,
          NT const& a,
          RandomNumberGenerator &rng,
          parameters const& params)
    {
        if (!(a > NT(0)) || !std::isfinite(a))
            throw std::invalid_argument("GaussianBallWalk requires a positive finite scale parameter");
        if (params.set_delta)
        {
            if (!(params.m_L > 0) || !std::isfinite(params.m_L))
                throw std::invalid_argument("GaussianBallWalk step size must be positive and finite");
            _delta = NT(params.m_L);
        }
        else
        {
            _delta = compute_delta(P, a);
        }
    }

    template<typename BallPolytope>
    inline void apply(BallPolytope const& P,
                      Point &p,   // a point to start
                      NT const& a_i,
                      unsigned int const& walk_length,
                      RandomNumberGenerator& rng)
    {
        for (auto j = 0u; j < walk_length; ++j)
        {
            VOLESTI_CHECK_INTERRUPT();
            Point y = GetPointInDsphere<Point>::apply(P.dimension(),
                                                      _delta,
                                                      rng);
            y += p;
            if (P.is_in(y) == -1)
            {
                // the density ratio exp(-a ||y||^2) / exp(-a ||p||^2) as one
                // exponential: far from the mode both densities underflow
                NT rnd = rng.sample_urdist();
                if (rnd <= std::exp(-a_i * (y.squared_length()
                                            - p.squared_length()))) {
                    p = y;
                }
            }
        }
    }

    inline void update_delta(NT delta)
    {
        if (!(delta > NT(0)) || !std::isfinite(delta))
            throw std::invalid_argument("GaussianBallWalk step size must be positive and finite");
        _delta = delta;
    }

private :
    NT _delta;
};

};

#endif // RANDOM_WALKS_GAUSSIAN_BALL_WALK_HPP
