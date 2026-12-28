// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2020 Vissarion Fisikopoulos
// Copyright (c) 2018-2020 Apostolos Chalkis
// Copyright (c) 2020-2020 Marios Papachristou

// Contributed and/or modified by Marios Papachristou, as part of Google Summer
// of Code 2020 program.

// Licensed under GNU LGPL.3, see LICENCE file

#include <chrono>
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <typeinfo>
#include <unistd.h>
#include <vector>

#include "doctest.h"

#include "Eigen/Eigen"

#include <boost/random.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>

#include "generators/known_polytope_generators.h"
#include "ode_solvers/ode_solvers.hpp"
#include "preprocess/crhmc/crhmc_input.h"
#include "preprocess/crhmc/crhmc_problem.h"
#include "random_walks/random_walks.hpp"
#include "volume/volume_cooling_balls.hpp"
#include "volume/volume_cooling_gaussians.hpp"
#include "volume/volume_sequence_of_balls.hpp"

template <typename NT, typename Solver>
void check_norm(Solver &solver, int num_steps, NT target, NT tol = 1e-4) {

  auto start = std::chrono::high_resolution_clock::now();

#ifndef VOLESTI_DEBUG
  solver.steps(num_steps, true);
#else
  for (int i = 0; i < num_steps; i++) {
    solver.step(i, true);
    solver.print_state();
  }
#endif

  auto stop = std::chrono::high_resolution_clock::now();

  long ETA = (long)std::chrono::duration_cast<std::chrono::microseconds>(stop - start).count();

  NT norm = NT(0);

  for (unsigned int i = 0; i < solver.xs.size(); i++) {
    norm += solver.xs[i].dot(solver.xs[i]);
  }

  norm = sqrt(norm);
  NT error = abs(norm - target);

  std::cout << "Dimensionality: " << solver.dim << std::endl;
  std::cout << "Norm of states after " << num_steps << " steps: ";
  std::cout << norm << std::endl;
  std::cout << "Target Norm: " << target << std::endl;

  if (target != NT(0))
    error /= target;

  std::cout << "Error (relative if applicable): " << error << std::endl;
  std::cout << "ETA (us): " << ETA << std::endl << std::endl;

  CHECK(error < tol);
}

template <typename NT, typename Solver>
void check_index_norm_ub(Solver &solver, int num_steps, int index, NT target,
                         NT tol = 1e-2) {
  std::cout << "Dimensionality: " << solver.dim << std::endl;
  std::cout << "Target UB Norm for index " << index << ": " << target
            << std::endl;

  NT norm;
  auto start = std::chrono::high_resolution_clock::now();

  for (int i = 0; i < num_steps; i++) {
    solver.step(i, true);
#ifdef VOLESTI_DEBUG
    solver.print_state();
#endif

    norm = sqrt(solver.xs[index].dot(solver.xs[index]));
    CHECK(norm < target);
  }
  auto stop = std::chrono::high_resolution_clock::now();

  long ETA = (long)std::chrono::duration_cast<std::chrono::microseconds>(stop - start).count();
  std::cout << "ETA (us): " << ETA << std::endl << std::endl;
}

template <typename NT> void test_euler() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  typedef IsotropicQuadraticFunctor::parameters<NT> func_params;
  func_params params;
  params.alpha = 1;
  params.order = 1;
  func F(params);

  Point q0 = Point::all_ones(100);

  pts q;
  q.push_back(q0);
  EulerODESolver<Point, NT, Hpolytope, func> euler_solver =
      EulerODESolver<Point, NT, Hpolytope, func>(0, 0.01, q, F, bounds{NULL});

  check_norm(euler_solver, 2000, NT(0));
}
template <typename NT, typename Solver>
void check_norm_progress(Solver &solver, int num_steps, std::vector<NT> target,
                         NT tol = 1e-4) {

  for (int t = 0; t < target.size(); t++) {
#ifndef VOLESTI_DEBUG
    solver.steps(num_steps, true);
#else
    for (int i = 0; i < num_steps; i++) {
      solver.step(i, true);
      solver.print_state(std::cerr);
    }
#endif
    NT norm = NT(0);
    for (unsigned int i = 0; i < solver.xs.size(); i++) {
      norm += (solver.xs[i].cwiseProduct(solver.xs[i])).sum();
    }

    norm = sqrt(norm);
    NT error = abs(norm - target[t]);

    if (target[t] != NT(0))
      error /= target[t];
    CHECK(error < tol);
    if (error > tol) {
      break;
    }
  }
}

template <typename NT> void test_implicit_midpoint() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  using MT = Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic>;
  using VT = Eigen::Matrix<NT, Eigen::Dynamic, 1>;
  typedef std::vector<MT> pts;
  typedef GaussianFunctor::GradientFunctor<Point> grad;
  typedef GaussianFunctor::FunctionFunctor<Point> func;
  typedef GaussianFunctor::parameters<NT, Point> func_params;
  typedef opts<NT> Opts;
  typedef crhmc_input<MT, Point, func, grad> Input;
  typedef crhmc_problem<Point, Input> CrhmcProblem;
  typedef HPolytope<Point> Hpolytope;
  unsigned d = 1;
  Opts opts;
  Point mean = Point(d);
  func_params params = func_params(mean, 0.5, 1);
  grad F(params);
  func f(params);
  Input input = Input(d, f, F);
  input.lb = -VT::Ones(d);
  input.ub = VT::Ones(d);
  opts.EnableReordering=false;
  opts.DynamicWeight = false;
  CrhmcProblem P = CrhmcProblem(input,opts);
  d = P.dimension();
  MT x0 = MT::Zero(d,1);
  MT v0 = MT::Ones(d,1);
  pts q{x0, v0};
  opts.solver_accuracy_threshold = 1e-2;
  ImplicitMidpointODESolver<Point, NT, CrhmcProblem, grad>
      implicit_midpoint_solver =
          ImplicitMidpointODESolver<Point, NT, CrhmcProblem, grad>(0, 0.01, q,
                                                                   F, P, opts);
  std::ifstream is("../test/test_norm_hypercube.txt");
  std::istream_iterator<NT> start(is), end;
  std::vector<NT> target_norms(start, end);
  check_norm_progress(implicit_midpoint_solver, 1, target_norms);

  // A converged step counts its fixed-point iterations from 1
  CHECK(implicit_midpoint_solver.done);
  CHECK(implicit_midpoint_solver.num_steps >= 1);
  CHECK(implicit_midpoint_solver.num_steps < opts.maxODEStep);
}

// A step whose fixed-point iteration does not converge must return NaN, so that
// the CRHMC walk rejects the proposal (as in PolytopeSamplerMatlab)
template <typename NT> void test_implicit_midpoint_no_convergence() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  using MT = Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic>;
  using VT = Eigen::Matrix<NT, Eigen::Dynamic, 1>;
  typedef std::vector<MT> pts;
  typedef GaussianFunctor::GradientFunctor<Point> grad;
  typedef GaussianFunctor::FunctionFunctor<Point> func;
  typedef GaussianFunctor::parameters<NT, Point> func_params;
  typedef opts<NT> Opts;
  typedef crhmc_input<MT, Point, func, grad> Input;
  typedef crhmc_problem<Point, Input> CrhmcProblem;
  unsigned d = 1;
  Opts opts;
  Point mean = Point(d);
  func_params params = func_params(mean, 0.5, 1);
  grad F(params);
  func f(params);
  Input input = Input(d, f, F);
  input.lb = -VT::Ones(d);
  input.ub = VT::Ones(d);
  opts.EnableReordering = false;
  opts.DynamicWeight = false;
  CrhmcProblem P = CrhmcProblem(input, opts);
  d = P.dimension();
  MT x0 = MT::Zero(d, 1);
  MT v0 = 100 * MT::Ones(d, 1);
  pts q{x0, v0};
  ImplicitMidpointODESolver<Point, NT, CrhmcProblem, grad>
      implicit_midpoint_solver =
          ImplicitMidpointODESolver<Point, NT, CrhmcProblem, grad>(0, 10, q,
                                                                   F, P, opts);
  // The iteration diverges
  implicit_midpoint_solver.step(0, true);
  CHECK(!implicit_midpoint_solver.done);
  CHECK(implicit_midpoint_solver.num_steps >= 1);
  CHECK(implicit_midpoint_solver.num_steps <= opts.maxODEStep);
  CHECK(std::isnan(implicit_midpoint_solver.get_state(0)(0, 0)));
  CHECK(std::isnan(implicit_midpoint_solver.get_state(1)(0, 0)));

  // Without the divergence test the iteration runs out of steps
  opts.convergence_bound = std::numeric_limits<NT>::infinity();
  ImplicitMidpointODESolver<Point, NT, CrhmcProblem, grad>
      no_convergence_solver =
          ImplicitMidpointODESolver<Point, NT, CrhmcProblem, grad>(
              0, 2, pts{x0, MT::Ones(d, 1)}, F, P, opts);
  no_convergence_solver.step(0, true);
  CHECK(!no_convergence_solver.done);
  CHECK(no_convergence_solver.num_steps == opts.maxODEStep);
  CHECK(std::isnan(no_convergence_solver.get_state(0)(0, 0)));
  CHECK(std::isnan(no_convergence_solver.get_state(1)(0, 0)));
}

template <typename NT> void test_richardson() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  typedef IsotropicQuadraticFunctor::parameters<NT> func_params;
  func_params params;
  params.order = 1;
  params.alpha = 1;
  func F(params);

  Point q0 = Point::all_ones(100);
  pts q;
  q.push_back(q0);
  RichardsonExtrapolationODESolver<Point, NT, Hpolytope, func> bs_solver =
      RichardsonExtrapolationODESolver<Point, NT, Hpolytope, func>(
          0, 0.1, q, F, bounds{NULL});

  check_norm(bs_solver, 1000, NT(0));
}

template <typename NT> void test_rk4() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;

  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  typedef IsotropicQuadraticFunctor::parameters<NT> func_params;
  func_params params;
  params.alpha = 1;
  params.order = 1;
  func F(params);

  Point q0 = Point::all_ones(100);
  pts q;
  q.push_back(q0);
  RKODESolver<Point, NT, Hpolytope, func> rk_solver =
      RKODESolver<Point, NT, Hpolytope, func>(0, 0.1, q, F, bounds{NULL});
  rk_solver.steps(1000, true);

  check_norm(rk_solver, 1000, NT(0));
}

template <typename NT> void test_leapfrog_constrained() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  unsigned int dim = 1;

  IsotropicQuadraticFunctor::parameters<NT> params;
  params.order = 2;
  params.alpha = NT(1);

  func F(params);

  // Solve in P x R for
  Hpolytope P = generate_cube<Hpolytope>(dim, false);
  bounds Ks{&P, NULL};

  Point x0 = Point(dim);
  Point v0 = Point::all_ones(dim);
  pts q{x0, v0};
  LeapfrogODESolver<Point, NT, Hpolytope, func> leapfrog_solver =
      LeapfrogODESolver<Point, NT, Hpolytope, func>(0, 0.01, q, F, Ks);

  check_index_norm_ub(leapfrog_solver, 1000, 0, 1.1 * sqrt(dim));
}

template <typename NT> void test_leapfrog() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  IsotropicQuadraticFunctor::parameters<NT> params;
  params.order = 2;
  unsigned int dim = 3;

  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  func F(params);

  Point x0(dim);
  Point v0 = Point::all_ones(dim);

  LeapfrogODESolver<Point, NT, Hpolytope, func> leapfrog_solver =
      LeapfrogODESolver<Point, NT, Hpolytope, func>(0, 0.01, pts{x0, v0}, F,
                                                    bounds{NULL, NULL});

  check_index_norm_ub(leapfrog_solver, 1000, 0, 1.1 * sqrt(dim));
}

template <typename NT> void test_euler_constrained() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  IsotropicQuadraticFunctor::parameters<NT> params;
  params.order = 2;

  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  func F(params);

  unsigned int dim = 1;

  Hpolytope P = generate_cube<Hpolytope>(dim, false);
  Point x0(dim);
  Point v0 = Point::all_ones(dim);

  EulerODESolver<Point, NT, Hpolytope, func> euler_solver =
      EulerODESolver<Point, NT, Hpolytope, func>(0, 0.01, pts{x0, v0}, F,
                                                 bounds{&P, NULL});

  for (int i = 0; i < 1000; i++) {
    euler_solver.step(i, true);
    // CHECK(euler_solver.xs[0].dot(euler_solver.xs[0]) < 1.1 * dim);
  }
}

template <typename NT> void test_richardson_constrained() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  IsotropicQuadraticFunctor::parameters<NT> params;
  unsigned int dim = 4;
  params.order = 2;
  func F(params);

  Hpolytope P = generate_cube<Hpolytope>(dim, false);

  Point x0(dim);
  Point v0 = Point::all_ones(dim);

  RichardsonExtrapolationODESolver<Point, NT, Hpolytope, func> r_solver =
      RichardsonExtrapolationODESolver<Point, NT, Hpolytope, func>(
          0, 0.01, pts{x0, v0}, F, bounds{&P, NULL});

  check_index_norm_ub(r_solver, 1000, 0, 1.1 * sqrt(dim));
}

template <typename NT> void test_rk4_constrained() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  IsotropicQuadraticFunctor::parameters<NT> params;
  params.alpha = NT(-1);
  params.order = 1;
  func F(params);

  Point x0 = 0.5 * Point::all_ones(1);

  Hpolytope P = generate_cube<Hpolytope>(1, false);

  bounds Ks{&P};
  RKODESolver<Point, NT, Hpolytope, func> rk_solver =
      RKODESolver<Point, NT, Hpolytope, func>(0, 0.01, pts{x0}, F, Ks);

  check_norm(rk_solver, 1000, NT(1), 1e-2);
}

template <typename NT> void call_test_first_order() {

  std::cout << "--- Testing solution to dx / dt = -x" << std::endl;
  test_euler<NT>();
  test_rk4<NT>();
  test_richardson<NT>();

  std::cout << "--- Testing solution to dx / dt = x in [-1, 1]" << std::endl;
  test_rk4_constrained<NT>();

  std::cout << "--- Testing hamiltonian solution to f(x)=-x^2/2 in [-1, 1]"
            << std::endl;
  test_implicit_midpoint<NT>();
  test_implicit_midpoint_no_convergence<NT>();
}

template <typename NT> void call_test_second_order() {
  std::cout << "--- Testing solution to d^2x / dt^2 = -x" << std::endl;
  test_leapfrog<NT>();
  // test_euler_constrained<NT>();
  test_leapfrog_constrained<NT>();
}

TEST_CASE("first_order") { call_test_first_order<double>(); }

TEST_CASE("second_order") { call_test_second_order<double>(); }

// dx / dt = 3 t^2, to check the time passed to the oracle
template <typename Point> struct TimeOnlyFunctor {
  typedef typename Point::FT NT;
  Point operator()(unsigned int const &, std::vector<Point> const &xs,
                   NT const &t) const {
    return (3 * t * t) * Point::all_ones(xs[0].dimension());
  }
};

template <typename NT> void call_test_integral_collocation() {
  typedef typename Cartesian<NT>::Point Point;
  typedef std::vector<Point> pts;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  typedef IsotropicQuadraticFunctor::parameters<NT> func_params;
  typedef IntegralCollocationODESolver<Point, NT, Hpolytope, func> Solver;

  unsigned int dim = 3;
  Point zero(dim), ones = Point::all_ones(dim);
  NT eta = 0.1;

  for (unsigned int order = 4; order <= 10; order++) {
    CAPTURE(order);

    // d^2x / dt^2 = -x with x(0) = 0 and x'(0) = 1, so x(t) = sin(t)
    func_params params_second(NT(1), 2);
    Solver oscillator(0, eta, pts{zero, ones}, func(params_second),
                      bounds{NULL, NULL}, order);
    NT max_error = 0;
    for (int k = 1; k <= 100; k++) {
      oscillator.step();
      for (unsigned int j = 0; j < dim; j++) {
        max_error = std::max(max_error,
            std::abs(oscillator.xs[0][j] - std::sin(k * eta)));
        max_error = std::max(max_error,
            std::abs(oscillator.xs[1][j] - std::cos(k * eta)));
      }
    }
    CHECK(max_error < 1e-6);

    // dx / dt = -x with x(0) = 1, so x(t) = exp(-t)
    func_params params_first(NT(1), 1);
    Solver decay(0, eta, pts{ones}, func(params_first), bounds{NULL}, order);
    decay.steps(10);
    CHECK(std::abs(decay.xs[0][0] - std::exp(NT(-1))) < 1e-6);

    // dx / dt = 3 t^2 with x(1) = 1, so x(t) = t^3
    IntegralCollocationODESolver<Point, NT, Hpolytope, TimeOnlyFunctor<Point>>
        cubic(1, eta, pts{ones}, TimeOnlyFunctor<Point>(), bounds{NULL}, order);
    cubic.steps(10);
    CHECK(std::abs(cubic.xs[0][0] - NT(8)) < 1e-10);
  }

  // The fixed point iteration diverges for this step size
  func_params params_stiff(NT(1000), 1);
  Solver diverging(0, NT(1), pts{ones}, func(params_stiff), bounds{NULL}, 4);
  diverging.step();
  CHECK(std::isnan(diverging.xs[0][0]));
}

TEST_CASE("integral_collocation") { call_test_integral_collocation<double>(); }

#ifndef DISABLE_NLP_ORACLES

template <typename NT> void test_collocation() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;

  typedef PolynomialBasis<NT> bfunc;
  typedef std::vector<NT> coeffs;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  typedef IsotropicQuadraticFunctor::parameters<NT> func_params;
  func_params params;
  params.order = 1;
  params.alpha = 1;
  func F(params);

  unsigned int dim = 5;
  Point x0 = Point::all_ones(dim);

  bfunc phi(FUNCTION);
  bfunc grad_phi(DERIVATIVE);

  // Trapezoidal collocation
  coeffs cs{0.0, 0.0, 1.0};
  CollocationODESolver<Point, NT, Hpolytope, bfunc, func> c_solver =
      CollocationODESolver<Point, NT, Hpolytope, bfunc, func>(
          0, 1.0, pts{x0}, F, bounds{NULL}, cs, phi, grad_phi);

  check_norm(c_solver, 1000, NT(0));
}

template <typename NT> void test_integral_collocation_constrained() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;

  typedef std::vector<NT> coeffs;

  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  typedef IsotropicQuadraticFunctor::parameters<NT> func_params;
  func_params params;
  params.order = 1;
  params.alpha = -1;
  func F(params);
  unsigned int dim = 3;

  Hpolytope K = generate_cube<Hpolytope>(dim, false);

  Point x0 = Point::all_ones(dim);
  IntegralCollocationODESolver<Point, NT, Hpolytope, func> c_solver =
      IntegralCollocationODESolver<Point, NT, Hpolytope, func>(
          0, 0.01, pts{x0}, F, bounds{&K}, 8);

  // check_norm(c_solver, 1000, NT(0));
}

template <typename NT> void test_collocation_constrained() {
  typedef Cartesian<NT> Kernel;
  typedef typename Kernel::Point Point;
  typedef std::vector<Point> pts;
  typedef PolynomialBasis<NT> bfunc;
  typedef std::vector<NT> coeffs;
  typedef HPolytope<Point> Hpolytope;
  typedef std::vector<Hpolytope *> bounds;
  typedef IsotropicQuadraticFunctor::GradientFunctor<Point> func;
  IsotropicQuadraticFunctor::parameters<NT> params;
  unsigned int dim = 4;
  params.order = 2;
  func F(params);

  Hpolytope P = generate_cube<Hpolytope>(dim, false);

  bfunc phi(FUNCTION);
  bfunc grad_phi(DERIVATIVE);

  Point x0(dim);
  Point v0 = Point::all_ones(dim);

  // Trapezoidal collocation
  coeffs cs{0.0, 0.0, 1.0};

  CollocationODESolver<Point, NT, Hpolytope, bfunc, func> c_solver =
      CollocationODESolver<Point, NT, Hpolytope, bfunc, func>(
          0, 0.05, pts{x0, v0}, F, bounds{&P, NULL}, cs, phi, grad_phi);

  // NT err=0.1;
  // NT target = 1.0;
  // NT error = std::abs((c_solver.xs[0].dot(c_solver.xs[0]) - target) /
  // target); CHECK(error < err);
}

template <typename NT> void call_test_collocation() {

  std::cout << "--- Testing solution to dx / dt = -x w/ collocation"
            << std::endl;
  test_collocation<NT>();

  std::cout << "--- Testing solution to dx / dt = x in [-1, 1] w/ collocation"
            << std::endl;
  test_collocation_constrained<NT>();
  // test_integral_collocation_constrained<NT>();
}

TEST_CASE("collocation") { call_test_collocation<double>(); }

#endif
