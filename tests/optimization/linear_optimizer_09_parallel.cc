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

// On four MPI processes, solve min sum_{i=0}^7 x_i subject to
// (0.9 I+0.1 1 1^T)x>=1. The unique minimizer has x_i=10/17. This test
// exercises the distributed PETSc inequality-only CG path with a globally
// coupled matrix.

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

  const MPI_Comm comm       = MPI_COMM_WORLD;
  const PetscInt rank       = Utilities::MPI::this_mpi_process(comm);
  const PetscInt first      = 2 * rank;
  const PetscInt local_rows = 2;
  const PetscInt first_row  = 2 * rank;

  VectorType solution(comm, 8, 2);
  VectorType objective(comm, 8, 2);
  VectorType rhs(comm, 8, local_rows);
  MatrixType inequality_matrix;
  Mat        petsc_matrix;
  PetscCallAbort(
    comm,
    MatCreateAIJ(
      comm, local_rows, 2, 8, 8, 2, nullptr, 6, nullptr, &petsc_matrix));
  static_cast<PETScWrappers::MatrixBase &>(inequality_matrix)
    .reinit(petsc_matrix);
  PetscCallAbort(comm, MatDestroy(&petsc_matrix));

  solution  = 0.;
  objective = 1.;

  for (PetscInt local_row = 0; local_row < local_rows; ++local_row)
    {
      const PetscInt row = first_row + local_row;
      for (PetscInt column = 0; column < 8; ++column)
        inequality_matrix.set(row, column, column == row ? 1. : 0.1);
      rhs(row) = 1.;
    }

  solution.compress(VectorOperation::insert);
  objective.compress(VectorOperation::insert);
  inequality_matrix.compress(VectorOperation::insert);
  rhs.compress(VectorOperation::insert);

  LinearOptimizer<VectorType> solver;
  const auto                  iterations =
    solver.solve(solution, objective, inequality_matrix, rhs);

  for (PetscInt index = first; index < first + 2; ++index)
    AssertThrow(std::abs(solution(index) - 10. / 17.) < 1e-5,
                ExcInternalError());
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "OK" << std::endl;
}
