// VolEsti (volume computation and sampling library)

// Copyright (c) 2026 Vissarion Fisikopoulos

// Licensed under GNU LGPL.3, see LICENCE file

// Regression tests for Gaussian sampling far from the mode.  The coordinate and
// random directions hit-and-run walks drew from the whole one-dimensional
// Gaussian until the draw fell in the chord, so a chord a few standard
// deviations from the mode was practically never hit, and their bounding-box
// rejection used absolute densities exp(-a ||x||^2), which underflow to 0 far
// from the mode; both loops never ended.  The Gaussian ball walk divided two
// such densities, 0 / 0, and never moved.  Exact HMC reflected twice on the
// facet nearest the mode when rounding put the root it had just used after
// t = 0, and so left P; its correction for rounding pushed points outwards.
//
// The one-dimensional sampler is checked against exact moments in every one of
// its branches.  The walks are checked on boxes far from the mode, where the
// Gaussian factorises and the exact means are one-dimensional integrals; each
// tolerance is about twice the largest error over seeds 1-30.
//
// Much further from the mode, hit-and-run gave a point rounded onto or beyond
// a facet a chord with no upper end, and left P.

#include "doctest.h"
#include <cmath>
#include <iostream>
#include <limits>
#include <list>
#include <type_traits>
#include <vector>

#include <boost/random.hpp>

#include "misc/misc.h"
#include "random_walks/random_walks.hpp"
#include "sampling/sampling.hpp"
#include "generators/known_polytope_generators.h"

template <typename NT>
using SeededRNG = BoostRandomNumberGenerator<boost::mt19937, NT>;

// The point of [l, u] closest to 0, where exp(-a t^2) is largest.
template <typename NT>
NT closest_to_zero(NT const& l, NT const& u)
{
    return (l > NT(0)) ? l : ((u < NT(0)) ? u : NT(0));
}

// Mean and variance of the density proportional to exp(-a t^2) on [l, u], by
// the midpoint rule.  The density is taken relative to its largest value, at
// m, so that it does not underflow, and the moments are accumulated in t - m,
// so that a small variance far from 0 is not lost to cancellation.  Only the
// part of [l, u] within w of m is integrated, where w is the smaller of the
// distances at which a (t^2 - m^2) reaches 40 (density below e^-40 of its
// largest value): far from 0 the mass lies within about 1 / (2 a |m|) of m,
// which can be much shorter than the interval.
template <typename NT>
std::pair<NT, NT> exact_moments(NT const& l, NT const& u, NT const& a)
{
    const NT m = closest_to_zero(l, u);
    NT w = std::numeric_limits<NT>::max();
    if (a > NT(0))
    {
        w = std::sqrt(NT(40) / a);
        if (m != NT(0)) w = std::min(w, NT(20) / (a * std::abs(m)));
    }
    const NT lo = std::max(l, m - w), hi = std::min(u, m + w);
    const unsigned int n = 200000;
    const NT h = (hi - lo) / NT(n);
    NT s0 = 0, s1 = 0, s2 = 0;
    for (unsigned int i = 0; i < n; ++i)
    {
        const NT y = (lo - m) + (NT(i) + NT(0.5)) * h;   // t - m
        const NT f = std::exp(-a * y * (y + NT(2) * m));
        s0 += f;
        s1 += f * y;
        s2 += f * y * y;
    }
    const NT mean = s1 / s0;
    return std::make_pair(m + mean, s2 / s0 - mean * mean);
}

template <typename NT>
void check_truncated_gaussian(NT const& l, NT const& u, NT const& a)
{
    SeededRNG<NT> rng(1);
    rng.set_seed(1);
    const unsigned int N = 20000;
    const NT m = closest_to_zero(l, u);
    NT s1 = 0, s2 = 0;
    unsigned int outside = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const NT t = truncated_gaussian_sample(l, u, a, rng);
        if (t < l || t > u) ++outside;
        s1 += t - m;
        s2 += (t - m) * (t - m);
    }
    const NT var = s2 / N - (s1 / N) * (s1 / N), mean = m + s1 / N;
    const std::pair<NT, NT> exact = exact_moments(l, u, a);
    const NT sd = std::sqrt(exact.second);
    std::cout << "[" << l << ", " << u << "], a = " << a << ": mean " << mean
              << " (exact " << exact.first << "), variance " << var
              << " (exact " << exact.second << ")" << std::endl;
    CHECK(outside == 0);
    // independent draws: five standard errors; the relative standard error of
    // the variance is sqrt((kurtosis - 1) / N), at most sqrt(8 / N) here
    // (the exponential's kurtosis is 9)
    CHECK(std::abs(mean - exact.first) < 5 * sd / std::sqrt(NT(N)));
    CHECK(std::abs(var / exact.second - 1) < 5 * std::sqrt(NT(8) / N));
}

template <typename NT>
void call_test_truncated_gaussian()
{
    // contains 0: long, short
    check_truncated_gaussian<NT>(-3, 2, 0.5);
    check_truncated_gaussian<NT>(-0.3, 0.5, 0.5);
    // one side of 0, near the mode: long, short
    check_truncated_gaussian<NT>(0.1, 5, 0.5);
    check_truncated_gaussian<NT>(0.2, 0.6, 0.5);
    // far from the mode: 6.3 standard deviations; where exp(-a t^2)
    // underflows; very far, on the left
    check_truncated_gaussian<NT>(2, 4, 5);
    check_truncated_gaussian<NT>(49, 51, 0.4);
    check_truncated_gaussian<NT>(-1001, -1000, 5);
    // an almost flat density
    check_truncated_gaussian<NT>(-1, 3, 1e-10);
    check_truncated_gaussian<NT>(5, 6, 0);

    SeededRNG<NT> rng(1);
    CHECK(truncated_gaussian_sample(NT(2), NT(2), NT(1), rng) == NT(2));
}

// Sample the Gaussian exp(-a ||x||^2) restricted to the box
// [x1_low, x1_low + 2] x [-1, 1] with WalkTypePolicy, starting at its center,
// and check the mean of x1 against the exact one; return its error.  The ball
// walk takes the radius walk_parameter, exact HMC the trajectory length
// walk_parameter (its default, the diameter, if 0).
template <typename NT, typename WalkTypePolicy>
NT check_far_box(NT const& x1_low, NT const& a,
                 unsigned int const& walk_length, NT const& tolerance,
                 std::string const& name, unsigned int const& seed = 1,
                 NT const& walk_parameter = 0)
{
    typedef Cartesian<NT> Kernel;
    typedef typename Kernel::Point Point;
    typedef HPolytope<Point> Hpolytope;
    typedef typename Hpolytope::MT MT;
    typedef typename Hpolytope::VT VT;

    MT A(4, 2);
    A << 1, 0, -1, 0, 0, 1, 0, -1;
    VT b(4);
    b << x1_low + 2, -x1_low, 1, 1;
    Hpolytope P(2, A, b);

    SeededRNG<NT> rng(2);
    rng.set_seed(seed);
    std::vector<NT> start = {x1_low + 1, 0};
    Point p(2, start);
    std::list<Point> points;
    // the center is far above the mass, at x1_low: discard a warm-up
    const unsigned int N = 4000, nburns = 100;
    if constexpr (std::is_same<WalkTypePolicy, GaussianBallWalk>::value)
    {
        GaussianBallWalk walk_type(walk_parameter);
        gaussian_sampling(points, P, rng, walk_type, walk_length, N, a, p,
                          nburns);
    }
    else if constexpr (std::is_same<WalkTypePolicy,
                       GaussianHamiltonianMonteCarloExactWalk>::value)
    {
        if (walk_parameter > NT(0))
        {
            GaussianHamiltonianMonteCarloExactWalk walk_type(walk_parameter);
            gaussian_sampling(points, P, rng, walk_type, walk_length, N, a, p,
                              nburns);
        }
        else
        {
            // the default length, the diameter, is read from the inner
            // ball, which must be computed first (B5)
            P.ComputeInnerBall();
            gaussian_sampling<WalkTypePolicy>(points, P, rng, walk_length, N,
                                              a, p, nburns);
        }
    }
    else
    {
        gaussian_sampling<WalkTypePolicy>(points, P, rng, walk_length, N, a,
                                          p, nburns);
    }

    // x1 - x1_low is summed: a sum of thousands of x1 ~ 1e7 would lose the
    // mean's distance from the face (~1e-7) to rounding
    NT sum = 0;
    unsigned int outside = 0;
    for (auto const& q : points)
    {
        sum += q[0] - x1_low;
        if (P.is_in(q) == 0) ++outside;
    }
    const NT mean = x1_low + sum / points.size();
    const NT exact = exact_moments(x1_low, x1_low + 2, a).first;
    std::cout << name << ", box from x1 = " << x1_low << ", a = " << a
              << ": mean x1 " << mean << " (exact " << exact << ")"
              << std::endl;
    CHECK(points.size() == N);
    CHECK(outside == 0);
    CHECK(std::abs(mean - exact) < tolerance);
    return mean - exact;
}

template <typename NT>
void call_test_far_hit_and_run()
{
    // 9.5 standard deviations from the mode: the draws from the Gaussian
    // practically never hit a chord
    check_far_box<NT, GaussianCDHRWalk>(3, 5, 1, 0.0055, "CDHR");
    check_far_box<NT, GaussianRDHRWalk>(3, 5, 1, 0.0045, "RDHR");
    // exp(-a ||x||^2) underflows to 0 on the box
    check_far_box<NT, GaussianCDHRWalk>(49, 0.4, 1, 0.002, "CDHR");
    check_far_box<NT, GaussianRDHRWalk>(49, 0.4, 1, 0.002, "RDHR");
    // 1e6 and 1e7 standard deviations from the mode: the mass lies within
    // ~1e-6 (1e-7) of the face x1 = x1_low.  A point rounded onto or just
    // beyond that face got no upper end for its chord, which was then drawn
    // from the whole Gaussian, at the mode.  On develop these left P in 5, 8,
    // 30 and 26 of seeds 1-30 (seeds 7 and 1 among them), and RDHR at 1e7
    // gave NaN points in every seed
    check_far_box<NT, GaussianCDHRWalk>(1e6, 0.5, 1, 1e-7, "CDHR", 7);
    check_far_box<NT, GaussianRDHRWalk>(1e6, 0.5, 1, 1e-7, "RDHR", 7);
    check_far_box<NT, GaussianCDHRWalk>(1e7, 0.5, 1, 8e-9, "CDHR", 1);
    check_far_box<NT, GaussianRDHRWalk>(1e7, 0.5, 1, 8e-9, "RDHR", 1);
}

template <typename NT>
void call_test_far_ball_walk()
{
    check_far_box<NT, GaussianBallWalk>(49, 0.4, 5, 0.0035, "ball walk", 1,
                                        0.05);
}

// Exact HMC far from the mode, where a trajectory bounces on the facet
// nearest the mode every ~1e-6 time units.  The root of the facet just
// reflected on was skipped only within an absolute 1e-10 of t = 0, so a
// rounded root reflected the point a second time, outwards, and it left P for
// good; and nudge_in pushed points that rounding had put just outside P
// further out.
template <typename NT>
void call_test_far_exact_hmc()
{
    typedef GaussianHamiltonianMonteCarloExactWalk HMC;
    // 9.5 standard deviations from the mode, default trajectory length
    check_far_box<NT, HMC>(3, 5, 1, 0.005, "exact HMC");
    // a Gaussian with sd 1e-3, then 1e-4, at distance 1 from the box: the
    // mass lies within ~1e-6 (1e-8) of the face x1 = 1, where the mean of x1
    // is 1 + 1e-6 (1 + 1e-8).  The old code left P in 14 (30) of seeds 1-30,
    // seeds 1 and 2 (1) among them; the short trajectories let the chain move
    check_far_box<NT, HMC>(1, 5e5, 5, 1.1e-7, "exact HMC", 1, 1e-3);
    check_far_box<NT, HMC>(1, 5e5, 5, 1.1e-7, "exact HMC", 2, 1e-3);
    check_far_box<NT, HMC>(1, 5e7, 5, 2e-9, "exact HMC", 1, 1e-4);
}

TEST_CASE("truncated_gaussian") {
    call_test_truncated_gaussian<double>();
}

TEST_CASE("far_hit_and_run") {
    call_test_far_hit_and_run<double>();
}

TEST_CASE("far_ball_walk") {
    call_test_far_ball_walk<double>();
}

TEST_CASE("far_exact_hmc") {
    call_test_far_exact_hmc<double>();
}
