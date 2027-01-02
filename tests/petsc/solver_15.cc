// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2027 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

// Test the PETSc LSQR solver with an underdetermined matrix
//
//   A = [1 0 1; 0 1 1],  f = [1; 1].
//
// The system has infinitely many solutions. Starting from zero, LSQR returns
// the minimum-norm solution u = [1/3; 1/3; 2/3].

#include <deal.II/lac/petsc_precondition.h>
#include <deal.II/lac/petsc_solver.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>

#include <cmath>

#include "../tests.h"


int
main(int argc, char **argv)
{
  initlog();

  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  {
    PETScWrappers::SparseMatrix A(2, 3, 2);
    A.set(0, 0, 1.);
    A.set(0, 2, 1.);
    A.set(1, 1, 1.);
    A.set(1, 2, 1.);
    A.compress(VectorOperation::insert);

    IndexSet row_indices(2);
    row_indices.add_range(0, 2);
    PETScWrappers::MPI::Vector f(row_indices, MPI_COMM_WORLD);
    f[0] = 1.;
    f[1] = 1.;
    f.compress(VectorOperation::insert);

    IndexSet column_indices(3);
    column_indices.add_range(0, 3);
    PETScWrappers::MPI::Vector u(column_indices, MPI_COMM_WORLD);
    u = 0.;
    u.compress(VectorOperation::insert);

    SolverControl                   control(10, 1.e-10);
    PETScWrappers::SolverLSQR       solver(control);
    PETScWrappers::PreconditionNone preconditioner(A);

    check_solver_within_range(solver.solve(A, u, f, preconditioner),
                              control.last_step(),
                              1,
                              10);

    deallog << "Solution " << u[0] << ' ' << u[1] << ' ' << u[2] << std::endl;

    AssertThrow(std::abs(u[0] - 1. / 3.) < 1.e-8, ExcInternalError());
    AssertThrow(std::abs(u[1] - 1. / 3.) < 1.e-8, ExcInternalError());
    AssertThrow(std::abs(u[2] - 2. / 3.) < 1.e-8, ExcInternalError());
  }
}
