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

// Adapted from the non-symmetric FDMatrix setup in
// tests/lac/solver.cc, which is used with the GMRES tests. The upwind
// matrix is retained, while the solve is performed with SolverLSQR
// and compared with a direct solve. Specifically, for an invertible
// A, the least-squares solution of Ax=b should equal the one found by
// GMRES.
//
// The Richardson preconditioner is used because LSQR requires a
// symmetric preconditioner, unlike the SOR preconditioner used in the
// original setup.

#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_lsqr.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include "../tests.h"

#include "../testmatrix.h"


int
main()
{
  initlog();

  const unsigned int size = 4;
  const unsigned int dim  = (size - 1) * (size - 1);

  FDMatrix        testproblem(size, size);
  SparsityPattern structure(dim, dim, 5);
  testproblem.five_point_structure(structure);
  structure.compress();
  SparseMatrix<double> A(structure);
  testproblem.upwind(A, true);

  Vector<double> rhs(dim);
  rhs = 1.;

  Vector<double>      direct_solution(dim);
  SparseDirectUMFPACK direct_solver;
  direct_solver.initialize(A);
  direct_solver.vmult(direct_solution, rhs);

  Vector<double> lsqr_solution(dim);
  lsqr_solution = 0.;

  SolverControl          control(100, 1.e-12);
  SolverLSQR<>           solver(control);
  PreconditionRichardson preconditioner;
  preconditioner.initialize(0.6);
  solver.solve(A, lsqr_solution, rhs, preconditioner);

  lsqr_solution -= direct_solution;
  AssertThrow(lsqr_solution.l2_norm() < 1.e-10, ExcInternalError());

  deallog << "OK" << std::endl;
}
