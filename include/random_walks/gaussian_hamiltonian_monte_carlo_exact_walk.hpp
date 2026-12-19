// VolEsti (volume computation and sampling library)
// Copyright (c) 2021 Vissarion Fisikopoulos
// Copyright (c) 2021 Apostolos Chalkis


// Licensed under GNU LGPL.3, see LICENCE file

#ifndef RANDOM_WALKS_GAUSSIAN_EXACT_HMC_WALK_HPP
#define RANDOM_WALKS_GAUSSIAN_EXACT_HMC_WALK_HPP

#include <cmath>
#include <limits>

#include "random_walks/compute_diameter.hpp"

#include "misc/interrupt.hpp"

#include "sampling/sphere.hpp"



// Exact HMC for sampling from the spherical Gaussian distribution

struct GaussianHamiltonianMonteCarloExactWalk
{
    GaussianHamiltonianMonteCarloExactWalk(double L, unsigned int _rho)
            :   param(L, true, _rho, true)
    {}

    GaussianHamiltonianMonteCarloExactWalk(double L)
            :   param(L, true, 0, false)
    {}

    GaussianHamiltonianMonteCarloExactWalk()
            :   param(0, false, 0, false)
    {}


    struct parameters
    {
        parameters(double L, bool set, unsigned int _rho, bool _set_rho)
                :   m_L(L), set_L(set), rho(_rho), set_rho(_set_rho)
        {}
        double m_L;
        bool set_L;
        unsigned int rho;
        bool set_rho;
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
    typedef typename Polytope::VT VT;
    typedef typename Polytope::MT MT;

    template <typename GenericPolytope>
    Walk(GenericPolytope &P, Point const& p, NT const& a_i, RandomNumberGenerator &rng)
    {
        _Len = compute_diameter<GenericPolytope>
                ::template compute<NT>(P);
        _omega = std::sqrt(NT(2) * a_i);
        _rho = 100 * P.dimension(); // upper bound for the number of reflections (experimental)
        initialize(P, p, a_i, rng);
    }

    template <typename GenericPolytope>
    Walk(GenericPolytope &P, Point const& p, NT const& a_i, RandomNumberGenerator &rng,
         parameters const& params)
    {
        _Len = params.set_L ? params.m_L
                          : compute_diameter<GenericPolytope>
                            ::template compute<NT>(P);
        _omega = std::sqrt(NT(2) * a_i);
        // upper bound for the number of reflections (experimental)
        _rho = params.set_rho ? params.rho : 100 * P.dimension();
        initialize(P, p, a_i, rng);
    }

    template
    <
        typename GenericPolytope
    >
    inline void apply(GenericPolytope const& P,
                      Point& p,
                      NT const& a_i,
                      unsigned int const& walk_length,
                      RandomNumberGenerator &rng)
    {
        unsigned int n = P.dimension();
        NT T;

        GenericPolytope P_normalized = P;
        P_normalized.normalize();

        for (auto j=0u; j<walk_length; ++j)
        {
            VOLESTI_CHECK_INTERRUPT();
            T = rng.sample_urdist() * _Len;
            _v = GetDirection<Point>::apply(n, rng, false);
            Point p0 = _p;
            int it = 0;
            while (it < _rho)
            {
                auto pbpair = P.trigonometric_positive_intersect(_p, _v, _omega, _facet_prev);
                if (T <= pbpair.first) {
                    update_position(_p, _v, T, _omega);
                    break;
                }
                _lambda_prev = pbpair.first;
                T -= _lambda_prev;
                update_position(_p, _v, _lambda_prev, _omega);
                nudge_in(P_normalized, _p);
                P.compute_reflection(_v, _p, pbpair.second);
                it++;
            }
            if (it == _rho){
                // too many reflections: reject the move, which keeps the
                // chain reversible (the reversed trajectory has as many)
                _p = p0;
            } else {
                // the last arc may end just outside P by rounding
                nudge_in(P_normalized, _p);
            }
        }
        p = _p;
    }


    template
    <
        typename GenericPolytope
    >
    inline void get_starting_point(GenericPolytope const& P,
                                   Point const& center,
                                   Point &q,
                                   unsigned int const& walk_length,
                                   RandomNumberGenerator &rng)
    {
        unsigned int n = P.dimension();
        NT radius = P.InnerBall().second;

        q = GetPointInDsphere<Point>::apply(n, radius, rng);
        q += center;
        initialize(P, q, rng);

        apply(P, q, walk_length, rng);
    }


    template
    <
        typename GenericPolytope
    >
    inline void parameters_burnin(GenericPolytope const& P,
                                  Point const& center,
                                  unsigned int const& num_points,
                                  unsigned int const& walk_length,
                                  RandomNumberGenerator &rng)
    {
        unsigned int n = P.dimension();
        Point p(n);
        std::vector<Point> pointset;
        pointset.push_back(center);
        pointset.push_back(_p);
        NT rad = NT(0), max_dist, Lmax = NT(0), radius = P.InnerBall().second;

        for (int i = 0; i < num_points; i++)
        {
            p = GetPointInDsphere<Point>::apply(n, radius, rng);
            p += center;
            initialize(P, p, rng);

            apply(P, p, walk_length, rng);
            max_dist = get_max_distance(pointset, p, rad);
            if (max_dist > Lmax)
            {
                Lmax = max_dist;
            }
            if (2.0*rad > Lmax)
            {
                Lmax = 2.0 * rad;
            }
            pointset.push_back(p);
        }

        if (Lmax > _Len)
        {
            update_delta(Lmax);
        }
        pointset.clear();
    }

    inline void update_delta(NT L)
    {
        _Len = L;
    }

private :

    template
    <
        typename GenericPolytope
    >
    inline void initialize(GenericPolytope const& P,
                           Point const& p,
                           NT const& a_i,
                           RandomNumberGenerator &rng)
    {
        unsigned int n = P.dimension();
        _facet_prev = -1;
        _p = p;
        _v = GetDirection<Point>::apply(n, rng, false);

        NT T = rng.sample_urdist() * _Len;
        int it = 0;

        GenericPolytope P_normalized = P;
        P_normalized.normalize();

        while (it <= _rho)
        {
            auto pbpair
                    = P.trigonometric_positive_intersect(_p, _v, _omega, _facet_prev);
            if (T <= pbpair.first) {
                update_position(_p, _v, T, _omega);
                nudge_in(P_normalized, _p);
                break;
            } else if (it == _rho) {
                _lambda_prev = rng.sample_urdist() * pbpair.first;
                update_position(_p, _v, _lambda_prev, _omega);
                nudge_in(P_normalized, _p);
                break;
            }
            _lambda_prev = pbpair.first;
            update_position(_p, _v, _lambda_prev, _omega);
            nudge_in(P_normalized, _p);
            T -= _lambda_prev;
            P.compute_reflection(_v, _p, pbpair.second);
            it++;
        }
    }

    template
    <
        typename GenericPolytope
    >
    inline void nudge_in(GenericPolytope& P, Point& p, NT tol=NT(0))
    {
        // Move p back inside every facet it lies beyond (by rounding), along
        // the facet's (unit) normal, to a few units of rounding inside it.
        // The margin is relative to the size of the terms: an absolute one
        // (it was 1e-7) is not small next to the length scale of the density
        // near P when the mode is far away (about 1e-6 for variance 1e-6 and
        // the mode at distance 1).
        MT A = P.get_mat();
        VT b = P.get_vec();
        int m = A.rows();

        VT Ap = A * p.getCoefficients();

        for (int i = 0; i < m; i++) {
            NT const dist = b(i) - Ap(i);   // signed distance, < 0 outside
            if (dist < NT(-tol)) {
                NT const margin = NT(8) * std::numeric_limits<NT>::epsilon()
                                  * (std::abs(b(i)) + std::abs(Ap(i)));
                //A.row is already normalized, no need to do it again
                Point shift(VT(A.row(i)));
                shift *= -(margin - dist);
                p += shift;
            }
        }
    }

    inline void update_position(Point &p, Point &v, NT const& T, NT const& omega)
    {
        NT next_p, next_v;

        NT sinVal = std::sin(omega * T);
        NT cosVal = std::cos(omega * T);

        NT factor1 = sinVal / omega;
        NT factor2 = -omega * sinVal;

        for (size_t i = 0; i < p.dimension(); i++) 
        {
            next_p = cosVal * p[i] + v[i] * factor1;
            next_v = factor2 * p[i] + cosVal * v[i];

            p.set_coord(i, next_p);
            v.set_coord(i, next_v);
        }
    }

    inline double get_max_distance(std::vector<Point> &pointset, Point const& q, double &rad)
    {
        double dis = -1.0, temp_dis;
        int jj = 0;
        for (auto vecit = pointset.begin(); vecit!=pointset.end(); vecit++, jj++)
        {
            temp_dis = (q.getCoefficients() - (*vecit).getCoefficients()).norm();
            if (temp_dis > dis) {
                dis = temp_dis;
            }
            if (jj == 0 && temp_dis > rad) {
                rad = temp_dis;
            }
        }
        return dis;
    }

    int _facet_prev;
    unsigned int _rho;
    NT _Len;
    Point _p;
    Point _v;
    NT _omega;
    NT _lambda_prev;
};

};


#endif // RANDOM_WALKS_GAUSSIAN_HMC_WALK_HPP
