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

// On each MPI process, solve two independent lower-bound constraints
// x_i>=1 with a positive linear objective. This test exercises distributed
// PETSc vectors and matrices in the generic LinearOptimizer interface.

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

  const MPI_Comm comm     = MPI_COMM_WORLD;
  const PetscInt n_local  = 2;
  const PetscInt n_global = n_local * Utilities::MPI::n_mpi_processes(comm);
  const PetscInt first    = n_local * Utilities::MPI::this_mpi_process(comm);

  VectorType solution(comm, n_global, n_local);
  VectorType objective(comm, n_global, n_local);
  VectorType rhs(comm, n_global, n_local);
  MatrixType bounds;
  Mat        petsc_matrix;
  PetscCallAbort(comm,
                 MatCreateAIJ(comm,
                              n_local,
                              n_local,
                              n_global,
                              n_global,
                              1,
                              nullptr,
                              0,
                              nullptr,
                              &petsc_matrix));
  static_cast<PETScWrappers::MatrixBase &>(bounds).reinit(petsc_matrix);
  PetscCallAbort(comm, MatDestroy(&petsc_matrix));

  solution  = 2.;
  rhs       = 1.;
  objective = 1.;
  for (PetscInt i = 0; i < n_local; ++i)
    {
      bounds.set(first + i, first + i, 1.);
      objective(first + i) = first + i + 1.;
    }

  solution.compress(VectorOperation::insert);
  objective.compress(VectorOperation::insert);
  rhs.compress(VectorOperation::insert);
  bounds.compress(VectorOperation::insert);

  LinearOptimizer<VectorType>::AdditionalData data;
  data.maximum_iterations = 1;
  LinearOptimizer<VectorType> solver(data);
  bool                        caught = false;
  try
    {
      solver.solve(solution, objective, bounds, rhs);
    }
  catch (const SolverControl::NoConvergence &error)
    {
      caught = error.last_step == data.maximum_iterations;
    }

  for (PetscInt i = 0; i < n_local; ++i)
    AssertThrow(std::isfinite(solution(first + i)), ExcInternalError());
  AssertThrow(caught, ExcInternalError());
  deallog << "Distributed solve reached the iteration limit." << std::endl;
  deallog << "OK" << std::endl;
}
