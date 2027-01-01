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
// This test verifies that an exception thrown by the user-provided
// preconditioner factory propagates out of solve().

#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <deal.II/optimization/linear_optimizer.h>

#include <stdexcept>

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

  unsigned int                                             calls = 0;
  const LinearOptimizer<VectorType>::PreconditionerFactory factory =
    [&](const VectorType &) -> LinearOperator<VectorType> {
    ++calls;
    if (calls == 2)
      throw std::runtime_error("test factory failure");

    LinearOperator<VectorType> op;
    op.vmult = [](VectorType &dst, const VectorType &src) { dst = src; };
    return op;
  };

  LinearOptimizer<VectorType> solver;
  bool                        caught = false;
  try
    {
      solver.solve(solution, objective, bounds, rhs, factory);
    }
  catch (const std::runtime_error &error)
    {
      caught = std::string(error.what()) == "test factory failure";
    }

  AssertThrow(caught && calls == 2, ExcInternalError());
  deallog << "Factory exception propagated." << std::endl;
  deallog << "OK" << std::endl;
}
