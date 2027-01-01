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

// Solve min x_0+2x_1 subject to x_0+x_1=3 and x_1>=0. The minimizer is
// (3,0). This test exercises the serial vector and sparse-matrix interfaces,
// including the equality-constrained MINRES path.

#include <deal.II/lac/precondition.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <deal.II/optimization/linear_optimizer.h>

#include "../tests.h"

int
main()
{
  initlog();

  using VectorType = Vector<double>;
  using MatrixType = SparseMatrix<double>;

  SparsityPattern pattern(1, 2, 2);
  pattern.add(0, 0);
  pattern.add(0, 1);
  pattern.compress();
  MatrixType equality(pattern);
  equality.set(0, 0, 1.);
  equality.set(0, 1, 1.);

  SparsityPattern one_column(1, 2, 1);
  one_column.add(0, 1);
  one_column.compress();
  MatrixType inequality(one_column);
  inequality.set(0, 1, 1.);

  VectorType solution(2), objective(2), equality_rhs(1), inequality_rhs(1);
  solution          = 1.;
  objective(0)      = 1.;
  objective(1)      = 2.;
  equality_rhs(0)   = 3.;
  inequality_rhs(0) = 0.;

  LinearOptimizer<VectorType>                              solver;
  const LinearOptimizer<VectorType>::PreconditionerFactory factory =
    [](const VectorType &) {
      LinearOperator<VectorType> op;
      op.vmult = [](VectorType &dst, const VectorType &src) { dst = src; };
      return op;
    };
  const auto iterations =
    solver.solve(solution,
                 objective,
                 inequality,
                 inequality_rhs,
                 factory,
                 ObserverPointer<const MatrixType>(&equality),
                 ObserverPointer<const VectorType>(&equality_rhs));

  AssertThrow(std::abs(solution(0) - 3.) < 1e-5 && std::abs(solution(1)) < 1e-5,
              ExcInternalError());
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "OK" << std::endl;
}
