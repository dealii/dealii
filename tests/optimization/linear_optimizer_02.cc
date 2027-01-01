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

// Solve min x_0+2x_1, subject to x_0+x_1=3 and x_0<=2. The minimizer is
// (2,1).
// This test exercises the equality-constrained MINRES path with PETSc vector
// and matrix types.

#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>

#include <deal.II/optimization/linear_optimizer.h>

#include <cmath>

#include "../tests.h"

using VectorType = PETScWrappers::MPI::Vector;
using MatrixType = PETScWrappers::MPI::SparseMatrix;

namespace
{
  void
  reinit_matrix(MatrixType &matrix, const PetscInt rows, const PetscInt columns)
  {
    Mat petsc_matrix;
    PetscCallAbort(
      MPI_COMM_SELF,
      MatCreateSeqAIJ(
        MPI_COMM_SELF, rows, columns, columns, nullptr, &petsc_matrix));
    static_cast<PETScWrappers::MatrixBase &>(matrix).reinit(petsc_matrix);
    PetscCallAbort(MPI_COMM_SELF, MatDestroy(&petsc_matrix));
  }
} // namespace

int
main(int argc, char **argv)
{
  initlog();
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

  VectorType solution(MPI_COMM_SELF, 2, 2);
  VectorType objective(MPI_COMM_SELF, 2, 2);
  VectorType equality_rhs(MPI_COMM_SELF, 1, 1);
  VectorType inequality_rhs(MPI_COMM_SELF, 1, 1);
  MatrixType equality, inequality;
  reinit_matrix(equality, 1, 2);
  reinit_matrix(inequality, 1, 2);

  solution     = 1.;
  objective(0) = 1.;
  objective(1) = 2.;
  equality.set(0, 0, 1.);
  equality.set(0, 1, 1.);
  equality_rhs(0) = 3.;
  inequality.set(0, 0, -1.);
  inequality_rhs(0) = -2.;
  solution.compress(VectorOperation::insert);
  objective.compress(VectorOperation::insert);
  equality.compress(VectorOperation::insert);
  equality_rhs.compress(VectorOperation::insert);
  inequality.compress(VectorOperation::insert);
  inequality_rhs.compress(VectorOperation::insert);

  LinearOptimizer<VectorType> solver;
  const auto                  iterations =
    solver.solve(solution,
                 objective,
                 inequality,
                 inequality_rhs,
                 ObserverPointer<const MatrixType>(&equality),
                 ObserverPointer<const VectorType>(&equality_rhs));

  AssertThrow(std::abs(solution(0) - 2.) < 1e-5 &&
                std::abs(solution(1) - 1.) < 1e-5,
              ExcInternalError());
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "OK" << std::endl;
}
