// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

// Solve min x_0+2x_1 subject to x_0>=1 and x_1>=1. The minimizer is (1,1).
// This test verifies that SolverControl::NoConvergence is thrown when the
// configured outer iteration limit is reached before convergence.

#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <deal.II/optimization/linear_optimizer.h>

#include <cmath>

#include "../tests.h"

int
main()
{
  initlog();

  using VectorType = Vector<double>;
  using MatrixType = SparseMatrix<double>;

  SparsityPattern pattern(2, 2, 1);
  pattern.add(0, 0);
  pattern.add(1, 1);
  pattern.compress();
  MatrixType bounds(pattern);
  bounds.set(0, 0, 1.);
  bounds.set(1, 1, 1.);

  VectorType solution(2), objective(2), rhs(2);
  solution     = 2.;
  objective(0) = 1.;
  objective(1) = 2.;
  rhs          = 1.;

  LinearOptimizer<VectorType>::AdditionalData data;
  data.maximum_iterations = 1;
  data.tolerance          = 1e-30;
  LinearOptimizer<VectorType> solver(data);

  bool caught = false;
  try
    {
      solver.solve(solution, objective, bounds, rhs);
    }
  catch (const SolverControl::NoConvergence &error)
    {
      caught = error.last_step == data.maximum_iterations &&
               error.last_residual > data.tolerance;
    }

  AssertThrow(caught, ExcInternalError());
  deallog << "SolverControl::NoConvergence caught." << std::endl;
  deallog << "OK" << std::endl;
}
