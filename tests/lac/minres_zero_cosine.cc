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


// Since b is orthogonal to A*b, the first Givens rotation has zero cosine.
// MINRES used to divide by this cosine in the second iteration.

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/solver_minres.h>
#include <deal.II/lac/vector.h>

#include "../tests.h"


int
main()
{
  initlog();

  FullMatrix<double> A(2, 2);
  A(0, 0) = 1.;
  A(0, 1) = A(1, 0) = -1.;

  const Vector<double> b{0., -1.};
  Vector<double>       x(2);

  SolverControl  control(2, 1.e-12);
  SolverMinRes<> solver(control);
  solver.solve(A, x, b, PreconditionIdentity());

  deallog << x[0] << ' ' << x[1] << std::endl;
}
