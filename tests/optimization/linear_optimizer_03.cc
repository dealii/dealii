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

// Solve min x_0+2x_1, subject to x_0>=1 and x_1>=2. The minimizer is (1,2).
// This test exercises the inequality-only CG path with PETSc vector and
// matrix types.

#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>

#include <deal.II/optimization/linear_optimizer.h>

#include <cmath>

#include "../tests.h"

using VectorType = PETScWrappers::MPI::Vector;
using MatrixType = PETScWrappers::MPI::SparseMatrix;

int
main(int argc, char **argv)
{
  initlog();
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

  VectorType solution(MPI_COMM_SELF, 2, 2);
  VectorType objective(MPI_COMM_SELF, 2, 2);
  VectorType rhs(MPI_COMM_SELF, 2, 2);
  MatrixType bounds;
  Mat        petsc_matrix;
  PetscCallAbort(
    MPI_COMM_SELF,
    MatCreateSeqAIJ(MPI_COMM_SELF, 2, 2, 1, nullptr, &petsc_matrix));
  static_cast<PETScWrappers::MatrixBase &>(bounds).reinit(petsc_matrix);
  PetscCallAbort(MPI_COMM_SELF, MatDestroy(&petsc_matrix));

  solution(0)  = 2.;
  solution(1)  = 3.;
  objective(0) = 1.;
  objective(1) = 2.;
  bounds.set(0, 0, 1.);
  bounds.set(1, 1, 1.);
  rhs(0) = 1.;
  rhs(1) = 2.;
  solution.compress(VectorOperation::insert);
  objective.compress(VectorOperation::insert);
  bounds.compress(VectorOperation::insert);
  rhs.compress(VectorOperation::insert);

  LinearOptimizer<VectorType> solver;
  const auto iterations = solver.solve(solution, objective, bounds, rhs);

  AssertThrow(std::abs(solution(0) - 1.) < 1e-5 &&
                std::abs(solution(1) - 2.) < 1e-5,
              ExcInternalError());
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "OK" << std::endl;
}
