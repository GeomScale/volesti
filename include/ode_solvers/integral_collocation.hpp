// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2020 Vissarion Fisikopoulos
// Copyright (c) 2018-2020 Apostolos Chalkis
// Copyright (c) 2020-2020 Marios Papachristou

// Contributed and/or modified by Marios Papachristou, as part of Google Summer of Code 2020 program.

// Licensed under GNU LGPL.3, see LICENCE file

// Refers to the integral collocation method with Lagrange Polynomials
// from Lee, Yin Tat, Zhao Song, and Santosh S. Vempala.
//"Algorithmic theory of ODEs and sampling from well-conditioned
// logconcave densities." arXiv preprint arXiv:1812.06243 (2018).


#ifndef ODE_SOLVERS_INTEGRAL_COLLOCATION_HPP
#define ODE_SOLVERS_INTEGRAL_COLLOCATION_HPP

#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

template <
    typename Point,
    typename NT,
    typename Polytope,
    typename func
>
struct IntegralCollocationODESolver {


  // Vectors of points
  typedef std::vector<Point> pts;
  typedef std::vector<pts> ptsv;

  // typedef from existing templates
  typedef typename Polytope::MT MT;
  typedef typename Polytope::VT VT;
  typedef std::vector<MT> MTs;

  typedef std::vector<Polytope*> bounds;
  typedef std::vector<NT> coeffs;

  unsigned int dim;

  NT eta;
  NT t, t_prev, dt;

  // Stopping rule of the fixed point iteration
  const NT tol = 1e-10;
  const unsigned int max_iterations = 100;

  // Function oracles x'(t) = F(x, t)
  func F;
  bounds Ks;

  // Contains the sub-states
  pts xs, xs_prev, X_temp;
  Point y;

  // Temporal coefficients
  coeffs cs;

  // nodes: collocation nodes c_j in [0, 1], as fractions of the step
  // A_phi(i, j): integral of the i-th Lagrange basis polynomial over [0, c_j]
  // b_phi(i): integral of the i-th Lagrange basis polynomial over [0, 1]
  VT Ar, Av, X_op, nodes, b_phi;

  MT A_phi, X0, X, X_prev, F_op;

  unsigned int _order;

  int prev_facet = -1;
  Point prev_point;

  IntegralCollocationODESolver(NT initial_time, NT step, pts initial_state,
    func oracle, bounds boundaries, unsigned int order_=4) :
    t(initial_time), xs(initial_state), X_temp(initial_state), F(oracle), eta(step), Ks(boundaries),
    _order(order_) {
      dim = xs[0].dimension();
      initialize_matrices();
    };

  unsigned int order() const {
    return _order;
  }

  // Integral of the Chebyshev polynomial T_k over [-1, z]
  static NT integrate_chebyshev(unsigned int k, NT z) {
    if (k == 0) return z + NT(1);
    if (k == 1) return (z * z - NT(1)) / NT(2);

    NT theta = std::acos(z);
    NT kk = NT(k);
    NT sign = (k % 2 == 0) ? NT(1) : NT(-1);
    return std::cos((kk + 1) * theta) / (2 * (kk + 1))
         - std::cos((kk - 1) * theta) / (2 * (kk - 1))
         - sign / (kk * kk - 1);
  }

  // Integral of the i-th Lagrange basis polynomial over [0, (1 + z) / 2].
  // On the Chebyshev nodes z_i = cos(theta_i) the basis polynomials are
  // l_i(z) = (1 + 2 * sum_{k=1}^{n-1} cos(k * theta_i) * T_k(z)) / n
  NT integrate_basis(unsigned int i, NT z) const {
    NT theta_i = (i + 0.5) * M_PI / order();
    NT sum = integrate_chebyshev(0, z);
    for (unsigned int k = 1; k < order(); k++) {
      sum += 2 * std::cos(k * theta_i) * integrate_chebyshev(k, z);
    }
    // The factor 1/2 maps [-1, 1] to [0, 1]
    return sum / (2 * order());
  }

  void initialize_matrices() {

    A_phi.resize(order(), order());
    b_phi.resize(order());
    nodes.resize(order());

    for (unsigned int j = 0; j < order(); j++) {
      NT z = std::cos((j + 0.5) * M_PI / order());
      nodes(j) = (1 + z) / 2;
      for (unsigned int i = 0; i < order(); i++) {
        A_phi(i, j) = integrate_basis(i, z);
      }
      b_phi(j) = integrate_basis(j, NT(1));
    }

    #ifdef VOLESTI_DEBUG
      std::cout << "A_phi" << std::endl;
      std::cout << A_phi << std::endl;
    #endif

    X.resize(xs.size() * dim, order());
    X0.resize(xs.size() * dim, order());
    X_prev.resize(xs.size() * dim, order());
    X_op.resize(xs.size() * dim);

    F_op.resize(xs.size() * dim, order());
  }

  void initialize_fixed_point() {
    for (unsigned int ord = 0; ord < order(); ord++) {
      for (unsigned int i = 0; i < xs.size(); i++) {
        for (unsigned int j = i * dim; j < (i + 1) * dim; j++) {
          X0(j, ord) = xs_prev[i][j % dim];
        }
      }
    }
  }

  void step() {
    xs_prev = xs;
    initialize_fixed_point();

    X = X0;
    bool converged = false;

    // Solve X = X0 + eta * F(X) * A_phi
    for (unsigned int iter = 0; iter < max_iterations && !converged; iter++) {
      X_prev = X;

      for (unsigned int ord = 0; ord < order(); ord++) {
        for (unsigned int i = 0; i < xs.size(); i++) {
          for (unsigned int j = i * dim; j < (i + 1) * dim; j++) {
            X_temp[i].set_coord(j % dim, X(j, ord));
          }
        }

        for (unsigned int i = 0; i < xs.size(); i++) {
          y = F(i, X_temp, t + nodes(ord) * eta);

          for (unsigned int j = i * dim; j < (i + 1) * dim; j++) {
            F_op(j, ord) = y[j % dim];
          }
        }
      }

      X = X0 + eta * F_op * A_phi;

      NT err = (X - X_prev).norm();
      if (!std::isfinite(err)) break;
      converged = err <= tol * (1 + X.norm());
    }

    t += eta;

    if (converged) {
      X_op = X0.col(0) + eta * F_op * b_phi;
    } else {
      // The step is too large for the fixed point iteration. Return NaN
      // instead of a wrong state, as ImplicitMidpointODESolver does
      X_op.setConstant(std::numeric_limits<NT>::quiet_NaN());
    }

    for (unsigned int i = 0; i < xs.size(); i++) {
      if (Ks[i] == NULL) {
        for (unsigned int j = i * dim; j < (i + 1) * dim; j++) {
          xs[i].set_coord(j % dim, X_op(j));
        }
      }
      else {
        throw true;
        // TODO Implement oracle. It requires doing chebyshev transforms
        // with the same #of points at each dimension
        // 1. Temporarily store coefficients as points
        // 2. Initialize everything to Points at origin (for zero-padding)
        // pts temp_pts(max_transform_coeffs_length, Point(dim));

        // 3. Store transformation to polynomial of twice the degree
        // pts transformed_pts(2 * max_transform_coeffs_length, Point(dim));
        // std::vector<NT> temp_coeffs;

        // 4. Invoke chebyshev transform coefficients
        // where transforms[j] is the chebyshev transform of F_op.row(j)
        // for (unsigned int j = i * dim; j < (i + 1) * dim; j++) {
        //   temp_coeffs = transforms[j].coefficients();
        //   for (unsigned int k = 0; k < temp_coeffs.size(); k++) {
        //     temp_pts[k].set_coord(j % dim, temp_coeffs[k]);
        //   }
        // }

        // 5. Apply degree-doubling transformation
        // The transformation takes the n Chebyshev transform coefficients c[i]
         // and creates a complex polynomial of order 2n with coefficients a[i]
        // such that a[n] = 2 * c[0], a[i] = c[i - n] for i > n and a[i] = c[n - i] for i < n
        // This polynomial h(z) is defined on the complex plane.
        // Its roots are related to the chebyshev transform as: z is a root of
        // the degree-doubled polynomial h(z) then Re(z) is a
        // root for the chebyshev transfrom. This transformation is domain_name
        // in order to be able to use MPSolve to compute the boundary oracle
        // degree_doubling_chebyshev(temp_pts, transformed_pts);

        // 6. Integrate coefficients
        // We want the integral of the function instead of the function itself.
        // Integrating the polynomial is fairly easy.
        // transformed_pts.insert(transformed_pts.begin(), Point(dim));

        // for (unsigned int k = 1; k < transformed_pts.size(); k++) {
          // transformed_pts[k] = (1.0 / k) * transformed_pts[k];
        // }

        // 7. Find roots using MPSolve
        // Project the computed coefficients to each of the polytopes normals and
        // calculate the complex roots of the resulting equations.
        // Then keep the smallest positive rational part.
      }

    }



  }


  void print_state() {
    for (int j = 0; j < xs.size(); j++) {
      for (unsigned int i = 0; i < xs[j].dimension(); i++) {
        std::cout << xs[j][i] << " ";
      }
    }
    std::cout << std::endl;
  }

  void steps(int num_steps) {
    for (int i = 0; i < num_steps; i++) step();
  }

  Point get_state(int index) {
    return xs[index];
  }

  void set_state(int index, Point p) {
    xs[index] = p;
  }
};


#endif
