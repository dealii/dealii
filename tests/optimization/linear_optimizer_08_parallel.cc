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

// On four MPI processes, solve min sum_{i=0}^7 (i+1)x_i subject to
// sum_{i=0}^7 x_i=12 and x_i>=0. The equality couples all variables, and the
// unique minimizer is x_0=12 with x_i=0 for i>0. This test exercises the
// distributed PETSc equality-constrained MINRES path with a globally coupled
// matrix.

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

  const MPI_Comm comm  = MPI_COMM_WORLD;
  const PetscInt rank  = Utilities::MPI::this_mpi_process(comm);
  const PetscInt first = 2 * rank;

  VectorType solution(comm, 8, 2);
  VectorType objective(comm, 8, 2);
  VectorType equality_rhs(comm, 1, rank == 0 ? 1 : 0);
  VectorType inequality_rhs(comm, 8, 2);
  MatrixType equality_matrix;
  MatrixType inequality_matrix;
  Mat        petsc_matrix;

  PetscCallAbort(
    comm,
    MatCreateAIJ(
      comm, rank == 0 ? 1 : 0, 2, 1, 8, 2, nullptr, 6, nullptr, &petsc_matrix));
  static_cast<PETScWrappers::MatrixBase &>(equality_matrix)
    .reinit(petsc_matrix);
  PetscCallAbort(comm, MatDestroy(&petsc_matrix));

  PetscCallAbort(
    comm,
    MatCreateAIJ(comm, 2, 2, 8, 8, 1, nullptr, 0, nullptr, &petsc_matrix));
  static_cast<PETScWrappers::MatrixBase &>(inequality_matrix)
    .reinit(petsc_matrix);
  PetscCallAbort(comm, MatDestroy(&petsc_matrix));

  solution       = 1.;
  inequality_rhs = 0.;
  for (PetscInt index = first; index < first + 2; ++index)
    {
      objective(index) = index + 1.;
      inequality_matrix.set(index, index, 1.);
    }
  if (rank == 0)
    {
      for (PetscInt column = 0; column < 8; ++column)
        equality_matrix.set(0, column, 1.);
      equality_rhs(0) = 12.;
    }

  solution.compress(VectorOperation::insert);
  objective.compress(VectorOperation::insert);
  equality_matrix.compress(VectorOperation::insert);
  equality_rhs.compress(VectorOperation::insert);
  inequality_matrix.compress(VectorOperation::insert);
  inequality_rhs.compress(VectorOperation::insert);

  LinearOptimizer<VectorType> solver;
  const auto                  iterations =
    solver.solve(solution,
                 objective,
                 inequality_matrix,
                 inequality_rhs,
                 ObserverPointer<const MatrixType>(&equality_matrix),
                 ObserverPointer<const VectorType>(&equality_rhs));

  AssertThrow(std::abs(solution(first) - (first == 0 ? 12. : 0.)) < 1e-5 &&
                std::abs(solution(first + 1)) < 1e-5,
              ExcInternalError());
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "OK" << std::endl;
}
