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

// test the generic LSQR solver on the same problem as the PETSc wrapper test

#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_lsqr.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include "../tests.h"

#include "../testmatrix.h"


int
main()
{
  initlog();

  const unsigned int size = 32;
  const unsigned int dim  = (size - 1) * (size - 1);

  deallog << "Size " << size << " Unknowns " << dim << std::endl;

  FDMatrix        testproblem(size, size);
  SparsityPattern structure(dim, dim, 5);
  testproblem.five_point_structure(structure);
  structure.compress();
  SparseMatrix<double> A(structure);
  testproblem.five_point(A);

  Vector<double> f(dim);
  Vector<double> u(dim);
  f = 1.;
  u = 0.;

  SolverControl                            control(200, 1.e-8);
  SolverLSQR<>                             solver(control);
  PreconditionJacobi<SparseMatrix<double>> preconditioner;
  preconditioner.initialize(A);

  check_solver_within_range(solver.solve(A, u, f, preconditioner),
                            control.last_step(),
                            171,
                            175);
}
