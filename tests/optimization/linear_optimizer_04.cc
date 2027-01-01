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
// This test verifies that the preconditioner factory is called with positive
// reduced-Hessian scaling data on the inequality-only CG path.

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

  unsigned int calls                = 0;
  bool         saw_positive_scaling = true;
  const LinearOptimizer<VectorType>::PreconditionerFactory factory =
    [&](const VectorType &scaling) {
      ++calls;
      for (unsigned int i = 0; i < scaling.size(); ++i)
        saw_positive_scaling = saw_positive_scaling && scaling(i) > 0.;

      LinearOperator<VectorType> op;
      op.vmult = [](VectorType &dst, const VectorType &src) { dst = src; };
      return op;
    };

  LinearOptimizer<VectorType> solver;
  const auto                  iterations =
    solver.solve(solution, objective, bounds, rhs, factory);

  AssertThrow(calls > 0 && saw_positive_scaling &&
                std::abs(solution(0) - 1.) < 1e-5 &&
                std::abs(solution(1) - 1.) < 1e-5,
              ExcInternalError());
  deallog << "Factory calls: " << calls << std::endl;
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "OK" << std::endl;
}
