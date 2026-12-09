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

// Solve with SparseDirectMUMPS on a distributed
// PSCToolkitWrappers::SparseMatrix: a symmetric positive definite and a
// nonsymmetric matrix, the latter also with Tvmult().

#include <deal.II/base/quadrature_lib.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/psblas_sparse_matrix.h>
#include <deal.II/lac/psblas_vector.h>
#include <deal.II/lac/sparse_direct.h>

#include "../tests.h"


// Assemble the matrix of (grad u, grad v) + (u, v) + (beta . grad u, v), or
// its transpose.
void
assemble(const DoFHandler<2>              &dof_handler,
         const Tensor<1, 2>               &beta,
         const bool                        transpose,
         PSCToolkitWrappers::SparseMatrix &matrix)
{
  const FiniteElement<2> &fe = dof_handler.get_fe();
  const QGauss<2>         quadrature(fe.degree + 1);
  FEValues<2> fe_values(fe,
                        quadrature,
                        update_values | update_gradients | update_JxW_values);
  const unsigned int                   n = fe.n_dofs_per_cell();
  FullMatrix<double>                   cell_matrix(n, n);
  std::vector<types::global_dof_index> indices(n);

  AffineConstraints<double> constraints;
  constraints.close();

  for (const auto &cell : dof_handler.active_cell_iterators())
    if (cell->is_locally_owned())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.;
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          for (unsigned int i = 0; i < n; ++i)
            for (unsigned int j = 0; j < n; ++j)
              (transpose ? cell_matrix(j, i) : cell_matrix(i, j)) +=
                (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q) +
                 fe_values.shape_value(i, q) * fe_values.shape_value(j, q) +
                 (beta * fe_values.shape_grad(j, q)) *
                   fe_values.shape_value(i, q)) *
                fe_values.JxW(q);
        cell->get_dof_indices(indices);
        constraints.distribute_local_to_global(cell_matrix, indices, matrix);
      }
  matrix.compress();
}



// Relative error of the solution of B x = B x_exact, where B is the matrix
// factorized by the solver, or its transpose. The argument product is B.
double
solve_error(const PSCToolkitWrappers::SparseMatrix &product,
            const SparseDirectMUMPS                &solver,
            const IndexSet                         &owned,
            const bool                              transpose)
{
  PSCToolkitWrappers::Vector exact(owned, MPI_COMM_WORLD);
  PSCToolkitWrappers::Vector rhs(owned, MPI_COMM_WORLD);
  PSCToolkitWrappers::Vector solution(owned, MPI_COMM_WORLD);
  for (const types::global_dof_index i : owned)
    exact(i) = 1. + (i % 7);
  exact.compress(VectorOperation::insert);

  product.vmult(rhs, exact);
  if (transpose)
    solver.Tvmult(solution, rhs);
  else
    solver.vmult(solution, rhs);

  solution -= exact;
  return solution.l2_norm() / exact.l2_norm();
}



void
test(const bool symmetric)
{
  parallel::distributed::Triangulation<2> triangulation(MPI_COMM_WORLD);
  GridGenerator::hyper_cube(triangulation);
  triangulation.refine_global(4);

  const FE_Q<2> fe(2);
  DoFHandler<2> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);
  const IndexSet owned = dof_handler.locally_owned_dofs();

  Tensor<1, 2> beta;
  if (!symmetric)
    {
      beta[0] = 1.;
      beta[1] = 0.5;
    }
  PSCToolkitWrappers::SparseMatrix matrix;
  matrix.reinit(owned, MPI_COMM_WORLD);
  assemble(dof_handler, beta, false, matrix);

  SparseDirectMUMPS::AdditionalData data;
  data.symmetric = symmetric;
  data.posdef    = symmetric;
  SparseDirectMUMPS solver(data, MPI_COMM_WORLD);
  solver.initialize(matrix);

  const double error = solve_error(matrix, solver, owned, false);
  deallog << (symmetric ? "Symmetric positive definite" : "Nonsymmetric")
          << " vmult: " << (error < 1e-10 ? "OK" : "FAILED") << std::endl;
  if (!symmetric)
    {
      // The right hand side of the transposed system is computed with A^T,
      // assembled explicitly.
      PSCToolkitWrappers::SparseMatrix transpose;
      transpose.reinit(owned, MPI_COMM_WORLD);
      assemble(dof_handler, beta, true, transpose);
      const double transpose_error =
        solve_error(transpose, solver, owned, true);
      deallog << "Nonsymmetric Tvmult: "
              << (transpose_error < 1e-10 ? "OK" : "FAILED") << std::endl;
    }
}



int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  mpi_initlog();

  test(true);
  test(false);
}
