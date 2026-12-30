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

// Test SolverLSQR with the non-square matrix
//
//   A = [1 0; 0 1; 1 1],  f = [2; -1; 1],  u = [2; -1].

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/solver_lsqr.h>
#include <deal.II/lac/vector.h>

#include "../tests.h"


int
main()
{
  initlog();

  FullMatrix<double> A(3, 2);
  A(0, 0) = 1.;
  A(1, 1) = 1.;
  A(2, 0) = 1.;
  A(2, 1) = 1.;

  Vector<double> b(3);
  b[0] = 2.;
  b[1] = -1.;
  b[2] = 1.;

  Vector<double> x(2);
  x = 0.;

  SolverControl        control(10, 1.e-12);
  SolverLSQR<>         solver(control);
  PreconditionIdentity preconditioner;
  solver.solve(A, x, b, preconditioner);

  AssertThrow(std::abs(x[0] - 2.) < 1.e-10, ExcInternalError());
  AssertThrow(std::abs(x[1] + 1.) < 1.e-10, ExcInternalError());

  deallog << "Solution " << x[0] << ' ' << x[1] << std::endl;
}
