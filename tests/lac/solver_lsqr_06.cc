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

// Test SolverLSQR with an underdetermined matrix
//
//   A = [1 0 1; 0 1 1],  f = [1; 1].
//
// The system has infinitely many solutions. Starting from zero, LSQR returns
// the minimum-norm solution u = [1/3; 1/3; 2/3].

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/solver_lsqr.h>
#include <deal.II/lac/vector.h>

#include <cmath>

#include "../tests.h"


int
main()
{
  initlog();

  FullMatrix<double> A(2, 3);
  A(0, 0) = 1.;
  A(0, 2) = 1.;
  A(1, 1) = 1.;
  A(1, 2) = 1.;

  Vector<double> b(2);
  b = 1.;

  Vector<double> x(3);
  x = 0.;

  SolverControl        control(10, 1.e-12);
  SolverLSQR<>         solver(control);
  PreconditionIdentity preconditioner;
  solver.solve(A, x, b, preconditioner);

  AssertThrow(std::abs(x[0] - 1. / 3.) < 1.e-10, ExcInternalError());
  AssertThrow(std::abs(x[1] - 1. / 3.) < 1.e-10, ExcInternalError());
  AssertThrow(std::abs(x[2] - 2. / 3.) < 1.e-10, ExcInternalError());

  deallog << "Solution " << x[0] << ' ' << x[1] << ' ' << x[2] << std::endl;
}
