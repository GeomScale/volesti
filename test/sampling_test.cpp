// VolEsti (volume computation and sampling library)

// Copyright (c) 2021 Vissarion Fisikopoulos
// Copyright (c) 2021 Apostolos Chalkis
// Copyright (c) 2021 Maios Papachristou

// Licensed under GNU LGPL.3, see LICENCE file


// Edited by HZ on 11.06.2020 - mute doctest.h
#include "doctest.h"
#include <fstream>
#include <iostream>



#include <boost/random.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>

#include "misc/misc.h"
#include "random_walks/random_walks.hpp"

#include "volume/volume_sequence_of_balls.hpp"
#include "generators/known_polytope_generators.h"
#include "sampling/sampling.hpp"
#include "sampling/mmcs.hpp"

#include "diagnostics/univariate_psrf.hpp"

#include "preprocess/inscribed_ellipsoid_rounding.hpp"


template
<
    typename MT,
    typename WalkType,
    typename Polytope
>
MT get_samples(Polytope &P)
{
    typedef typename Polytope::PointType Point;
    typedef typename Polytope::NT NT;

    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;

    unsigned int walkL = 10, numpoints = 10000, nburns = 0, d = P.dimension();
    RNGType rng(d);
    Point StartingPoint(d);
    std::list<Point> randPoints;

    uniform_sampling<WalkType>(randPoints, P, rng, walkL, numpoints,
                               StartingPoint, nburns);

    MT samples(d, numpoints);
    unsigned int jj = 0;

    for (typename std::list<Point>::iterator rpit = randPoints.begin(); rpit!=randPoints.end(); rpit++, jj++)
    {
        samples.col(jj) = (*rpit).getCoefficients();
    }

    return samples;
}

template
<
    typename MT,
    typename WalkType,
    typename Polytope
>
MT get_samples_boundary(Polytope &P)
{
    typedef typename Polytope::PointType Point;
    typedef typename Polytope::NT NT;

    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;

    unsigned int walkL = 10, numpoints = 10000, nburns = 0, d = P.dimension();
    RNGType rng(d);
    Point StartingPoint(d);
    std::list<Point> randPoints;

    uniform_sampling_boundary<WalkType>(randPoints, P, rng, walkL, numpoints,
                                        StartingPoint, nburns);

    MT samples(d, numpoints);
    unsigned int jj = 0;

    for (typename std::list<Point>::iterator rpit = randPoints.begin(); rpit!=randPoints.end(); rpit++, jj++)
    {
        samples.col(jj) = (*rpit).getCoefficients();
    }

    return samples;
}

template
<
    typename MT,
    typename WalkType,
    typename Polytope
>
MT get_samples_gaussian(Polytope &P)
{
    typedef typename Polytope::PointType Point;
    typedef typename Polytope::NT NT;
    NT a = 1;

    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;

    unsigned int walkL = 10, numpoints = 10000, nburns = 0, d = P.dimension();
    RNGType rng(d);
    Point StartingPoint(d);
    std::list<Point> randPoints;

    gaussian_sampling<WalkType>(randPoints, P, rng, walkL, numpoints, a,
                               StartingPoint, nburns);

    MT samples(d, numpoints);
    unsigned int jj = 0;

    for (typename std::list<Point>::iterator rpit = randPoints.begin(); rpit!=randPoints.end(); rpit++, jj++)
    {
        samples.col(jj) = (*rpit).getCoefficients();
    }

    return samples;
}

template <typename NT, typename WalkType = DikinWalk>
void call_test_dikin(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing Dikin Walk for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

template <typename NT, typename WalkType = JohnWalk>
void call_test_john(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing John Walk for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

template <typename NT, typename WalkType = VaidyaWalk>
void call_test_vaidya(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing Vaidya Walk for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

template <typename NT, typename WalkType = BRDHRWalk>
void call_test_brdhr(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing Boundary RDHR for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples_boundary<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

template <typename NT, typename WalkType = BCDHRWalk>
void call_test_bcdhr(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing Boundary CDHR for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples_boundary<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

template <typename NT, typename WalkType = GaussianRDHRWalk>
void call_test_grdhr(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing Gaussian RDHR for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples_gaussian<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

template <typename NT, typename WalkType = GaussianBallWalk>
void call_test_gbaw(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing Gaussian Ball Walk for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples_gaussian<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

template <typename NT, typename WalkType = GaussianHamiltonianMonteCarloExactWalk>
void call_test_ghmc(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing Gaussian exact HMC for H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    MT samples = get_samples_gaussian<MT, WalkType>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 2.2);
}

template <typename NT>
void call_test_ghmc_mmcs_interface()
{
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;
    typedef GaussianHamiltonianMonteCarloExactWalk WalkTypePolicy;
    typedef typename WalkTypePolicy::template Walk<Hpolytope, RNGType> Walk;

    unsigned int d = 3;
    std::cout << "--- Testing Gaussian exact HMC MMCS interface for H-cube3" << std::endl;
    Hpolytope P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    RNGType rng(d);
    Point p = P.InnerBall().first;
    WalkTypePolicy WalkType;
    Walk walk(P, p, rng, WalkType.param);

    walk.parameters_burnin(P, p, 5, 3, rng);
    Point q(d);
    walk.get_starting_point(P, p, q, 3, rng);
    walk.apply(P, q, 1, rng);
    CHECK(q.getCoefficients().allFinite());
    CHECK(P.is_in(q, NT(1e-6)) < 0);

    unsigned int Neff_sampled = 0, total_samples = 0;
    MT TotalRandPoints;
    perform_mmcs_step(P, rng, 1u, 1u, 20u, 20u, Neff_sampled, total_samples,
                      20u, TotalRandPoints, p, 1u, false, WalkType);
    CHECK(total_samples >= 20u);
    CHECK(TotalRandPoints.allFinite());
}

template <typename NT, typename WalkType = GaussianAcceleratedBilliardWalk>
void call_test_gabw(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;

    unsigned int walkL = 10, numpoints = 10000, nburns = 0;
    RNGType rng(d);
    Point StartingPoint(d);
    std::list<Point> randPoints;

    std::chrono::time_point<std::chrono::high_resolution_clock> start, stop;
    start = std::chrono::high_resolution_clock::now();

    std::cout << "--- Testing Gaussian Accelerated Billiard Walk for Skinny-H-cube10" << std::endl;
    P = generate_skinny_cube<Hpolytope>(d);


    Point p = P.ComputeInnerBall().first;
    typedef typename GaussianAcceleratedBilliardWalk::template Walk
            <
                    Hpolytope,
                    RNGType
            > walk;
    typedef MultivariateGaussianRandomPointGenerator <walk> RandomPointGenerator;
    PushBackWalkPolicy push_back_policy;

    EllipsoidParams<NT> params;
    params.john_params.maxiter = 500;
    params.john_params.tol = std::pow(10, -6.0);
    params.john_params.reg = std::pow(10, -4.0);

    std::tuple<MT, VT, NT> ellipsoid = compute_inscribed_ellipsoid<MT, EllipsoidType::MAX_ELLIPSOID>
    (P.get_mat(), P.get_vec(), p.getCoefficients(), params);
    const MT E = get<0>(ellipsoid);

    RandomPointGenerator::apply(P, p, E, numpoints, 1, randPoints,
                                push_back_policy, rng);

    stop = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double> total_time = stop - start;
    std::cout << "Done in " << total_time.count() << '\n';

    MT samples(d, numpoints);
    unsigned int jj = 0;
    for (typename std::list<Point>::iterator rpit = randPoints.begin(); rpit != randPoints.end(); rpit++, jj++)
        samples.col(jj) = (*rpit).getCoefficients();

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
    RNGType Srng(d);

    typedef Eigen::SparseMatrix<NT> SparseMT;
    typedef HPolytope<Point, Eigen::SparseMatrix<NT, Eigen::RowMajor>> SparseHpoly;
    std::list<Point> Points;

    SparseHpoly SP;
    SP = generate_skinny_cube<SparseHpoly>(d);


    std::cout << "--- Testing Gaussian Accelerated Billiard Walk for Sparse Skinny-H-cube10" << std::endl;


    p = SP.ComputeInnerBall().first;
    typedef typename GaussianAcceleratedBilliardWalk::template Walk
            <
                    SparseHpoly,
                    RNGType,
                    SparseMT
            > sparsewalk;
    typedef MultivariateGaussianRandomPointGenerator <sparsewalk> SparseRandomPointGenerator;

    start = std::chrono::high_resolution_clock::now();

    ellipsoid = compute_inscribed_ellipsoid<MT, EllipsoidType::MAX_ELLIPSOID>
    ((SparseMT)SP.get_mat(), SP.get_vec(), p.getCoefficients(), params);

    const SparseMT SE = get<0>(ellipsoid).sparseView();

    SparseRandomPointGenerator::apply(SP, p, SE, numpoints, 1, Points,
                                push_back_policy, Srng);

    stop = std::chrono::high_resolution_clock::now();

    total_time = stop - start;
    std::cout << "Done in " << total_time.count() << '\n';

    jj = 0;
    MT Ssamples(d, numpoints);
    for (typename std::list<Point>::iterator rpit = Points.begin(); rpit != Points.end(); rpit++, jj++)
        Ssamples.col(jj) = (*rpit).getCoefficients();

    score = univariate_psrf<NT, VT>(Ssamples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
    NT delta = (samples - Ssamples).maxCoeff();
    std::cout << "\ndelta = " << delta << std::endl;
    CHECK(delta < 0.00001);

}

template <typename NT>
void call_test_sparse(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point, Eigen::SparseMatrix<NT, Eigen::RowMajor>> Hpolytope;
    typedef typename Hpolytope::MT MT;
    typedef typename Hpolytope::DenseMT DenseMT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    Hpolytope P;
    unsigned int d = 10;

    std::cout << "--- Testing ABW for sparse H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    DenseMT samples = get_samples<DenseMT, AcceleratedBilliardWalk>(P);

    VT score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);


    std::cout << "--- Testing CDHR for sparse H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    samples = get_samples<DenseMT, CDHRWalk>(P);

    score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);


    std::cout << "--- Testing RDHR for sparse H-cube10" << std::endl;
    P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    samples = get_samples<DenseMT, RDHRWalk>(P);

    score = univariate_psrf<NT, VT>(samples);
    std::cout << "psrf = " << score.maxCoeff() << std::endl;

    CHECK(score.maxCoeff() < 1.1);
}

// Exponential exact HMC: exp(-lambda x_1) on the cube [-1, 1]^d has the exact
// marginal mean E[x_1] = 1/lambda - coth(lambda), and E[x_i] = 0 for i > 1.
// Checked for walk_length 1 and 5, so that both a stale A*p cache and steps
// that do not chain are caught.
template <typename NT>
void call_test_exponential_hmc(){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT, 3> RNGType;

    unsigned int d = 3, numpoints = 20000, nburns = 100;
    Hpolytope P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    std::cout << "--- Testing exponential exact HMC for H-cube3" << std::endl;
    for (NT lambda : {NT(1), NT(2)}) {
        for (unsigned int walkL : {1u, 5u}) {
            RNGType rng(d);
            Point c(d);
            c.set_coord(0, lambda);
            Point StartingPoint(d);
            std::list<Point> randPoints;
            exponential_sampling<ExponentialHamiltonianMonteCarloExactWalk>(
                randPoints, P, rng, walkL, numpoints, c, NT(1),
                StartingPoint, nburns);

            Eigen::Matrix<NT, Eigen::Dynamic, 1> mean =
                Eigen::Matrix<NT, Eigen::Dynamic, 1>::Zero(d);
            unsigned int outside = 0;
            for (auto const& q : randPoints) {
                mean += q.getCoefficients();
                if (!P.is_in(q)) ++outside;
            }
            mean /= NT(randPoints.size());
            NT exact = NT(1) / lambda - NT(1) / std::tanh(lambda);
            std::cout << "lambda = " << lambda << ", walk length = " << walkL
                      << ": mean x1 = " << mean(0) << " (exact " << exact
                      << "), mean x2 = " << mean(1) << std::endl;

            CHECK(randPoints.size() == numpoints);
            CHECK(outside == 0);
            CHECK(std::abs(mean(0) - exact) < 0.03);
            for (unsigned int i = 1; i < d; ++i)
                CHECK(std::abs(mean(i)) < 0.03);
        }
    }
}

// The Dikin, Vaidya and John walks draw their random numbers from the walk's
// generator: two runs with the same seed give the same points, and runs with
// different seeds give different points.
template <typename NT, typename WalkType>
void call_test_ellipsoid_walk_seed(std::string const& name){
    typedef Cartesian<NT>    Kernel;
    typedef typename Kernel::Point    Point;
    typedef HPolytope<Point> Hpolytope;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT> RNGType;

    unsigned int d = 5, walkL = 2, numpoints = 100, nburns = 10;
    Hpolytope P = generate_cube<Hpolytope>(d, false);
    P.ComputeInnerBall();

    auto run = [&](unsigned int seed) {
        RNGType rng(d);
        rng.set_seed(seed);
        Point StartingPoint(d);
        std::list<Point> randPoints;
        uniform_sampling<WalkType>(randPoints, P, rng, walkL, numpoints,
                                   StartingPoint, nburns);
        return randPoints;
    };
    auto same = [](std::list<Point> const& x, std::list<Point> const& y) {
        return x.size() == y.size()
               && std::equal(x.begin(), x.end(), y.begin(),
                             [](Point const& p, Point const& q) {
                                 return p.getCoefficients() == q.getCoefficients();
                             });
    };

    std::cout << "--- Testing seeding of the " << name << " walk" << std::endl;
    std::list<Point> a = run(5), b = run(5), c = run(6);
    CHECK(a.size() == numpoints);
    CHECK(same(a, b));
    CHECK(!same(a, c));
}

TEST_CASE("dikin") {
    call_test_dikin<double>();
}

TEST_CASE("john") {
    call_test_john<double>();
}

TEST_CASE("vaidya") {
    call_test_vaidya<double>();
}

TEST_CASE("brdhr") {
    call_test_brdhr<double>();
}

TEST_CASE("bcdhr") {
    call_test_bcdhr<double>();
}

TEST_CASE("grdhr") {
    call_test_grdhr<double>();
}

TEST_CASE("gbaw") {
    call_test_gbaw<double>();
}

TEST_CASE("ghmc") {
    call_test_ghmc<double>();
}

TEST_CASE("ghmc_mmcs_interface") {
    call_test_ghmc_mmcs_interface<double>();
}

TEST_CASE("gabw") {
    call_test_gabw<double>();
}

TEST_CASE("exponential_hmc") {
    call_test_exponential_hmc<double>();
}

TEST_CASE("ellipsoid_walks_seed") {
    call_test_ellipsoid_walk_seed<double, DikinWalk>("Dikin");
    call_test_ellipsoid_walk_seed<double, VaidyaWalk>("Vaidya");
    call_test_ellipsoid_walk_seed<double, JohnWalk>("John");
}

TEST_CASE("sparse") {
    call_test_sparse<double>();
}
