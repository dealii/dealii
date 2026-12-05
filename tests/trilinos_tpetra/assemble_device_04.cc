// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2024 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------



// Test MatrixFreeTools::compute_matrix() for Portable::MatrixFree on several
// MPI processes (parallel::distributed::Triangulation, adaptive refinement so
// that hanging nodes cross process boundaries). Compare against FEValues
// assembly into a host Tpetra matrix with the same sparsity pattern.

#include <deal.II/base/function_lib.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/utilities.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/trilinos_tpetra_sparse_matrix.h>

#include <deal.II/matrix_free/portable_fe_evaluation.h>
#include <deal.II/matrix_free/portable_matrix_free.h>
#include <deal.II/matrix_free/tools.h>

#include <deal.II/numerics/vector_tools.h>

#include <iostream>
#include <map>

#include "../tests.h"


template <int dim, int degree>
struct CellOperation
{
  DEAL_II_HOST_DEVICE void
  operator()(Portable::FEEvaluation<dim, degree, degree + 1, 1> *phi,
             const int                                           q) const
  {
    phi->submit_value(phi->get_value(q), q);
    phi->submit_gradient(phi->get_gradient(q), q);
  }
};


template <int dim, int degree>
void
test(const bool use_coloring)
{
  const MPI_Comm comm = MPI_COMM_WORLD;

  parallel::distributed::Triangulation<dim> triangulation(comm);
  GridGenerator::hyper_cube(triangulation);
  triangulation.refine_global(2);
  for (const auto &cell : triangulation.active_cell_iterators())
    if (cell->is_locally_owned() && cell->center()[0] < 0.4)
      cell->set_refine_flag();
  triangulation.execute_coarsening_and_refinement();

  FE_Q<dim>       fe(degree);
  DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  const IndexSet owned = dof_handler.locally_owned_dofs();
  const IndexSet relevant =
    DoFTools::extract_locally_relevant_dofs(dof_handler);

  AffineConstraints<double> constraints(owned, relevant);
  DoFTools::make_hanging_node_constraints(dof_handler, constraints);
  VectorTools::interpolate_boundary_values(dof_handler,
                                           0,
                                           Functions::ZeroFunction<dim>(),
                                           constraints);
  constraints.close();

  DynamicSparsityPattern dsp(relevant);
  DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints, false);

  LinearAlgebra::TpetraWrappers::SparseMatrix<double, MemorySpace::Default>
    matrix;
  matrix.reinit(owned, owned, dsp, comm);
  LinearAlgebra::TpetraWrappers::SparseMatrix<double, MemorySpace::Host>
    reference;
  reference.reinit(owned, owned, dsp, comm);

  Portable::MatrixFree<dim, double>                          matrix_free;
  typename Portable::MatrixFree<dim, double>::AdditionalData additional_data;
  additional_data.mapping_update_flags = update_gradients | update_JxW_values;
  additional_data.use_coloring         = use_coloring;
  matrix_free.reinit(dof_handler,
                     constraints,
                     QGauss<1>(degree + 1),
                     additional_data);

  MatrixFreeTools::compute_matrix<dim, degree, degree + 1, 1>(
    matrix_free,
    matrix,
    CellOperation<dim, degree>(),
    EvaluationFlags::values | EvaluationFlags::gradients,
    EvaluationFlags::values | EvaluationFlags::gradients);

  FEValues<dim> fe_values(fe,
                          QGauss<dim>(degree + 1),
                          update_values | update_gradients | update_JxW_values);
  FullMatrix<double> cell_matrix(fe.n_dofs_per_cell(), fe.n_dofs_per_cell());
  std::vector<types::global_dof_index> indices(fe.n_dofs_per_cell());
  for (const auto &cell : dof_handler.active_cell_iterators())
    if (cell->is_locally_owned())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.;
        for (const unsigned int q : fe_values.quadrature_point_indices())
          for (const unsigned int i : fe_values.dof_indices())
            for (const unsigned int j : fe_values.dof_indices())
              cell_matrix(i, j) +=
                (fe_values.shape_value(i, q) * fe_values.shape_value(j, q) +
                 fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                fe_values.JxW(q);
        cell->get_dof_indices(indices);
        constraints.distribute_local_to_global(cell_matrix, indices, reference);
      }
  reference.compress(VectorOperation::add);
  for (const auto &line : constraints.get_lines())
    if (owned.is_element(line.index))
      reference.set(line.index, line.index, 1.);
  reference.compress(VectorOperation::insert);

  // Compare all locally owned rows by (global row, global column).
  auto collect = [](const auto &m) {
    std::map<std::pair<types::global_dof_index, types::global_dof_index>,
             double>
                result;
    const auto &tm      = m.trilinos_matrix();
    const auto  local   = tm.getLocalMatrixHost();
    const auto  row_map = tm.getRowMap();
    const auto  col_map = tm.getColMap();
    for (unsigned int r = 0; r < local.numRows(); ++r)
      for (auto k = local.graph.row_map(r); k < local.graph.row_map(r + 1); ++k)
        result[{row_map->getGlobalElement(r),
                col_map->getGlobalElement(local.graph.entries(k))}] =
          local.values(k);
    return result;
  };
  const auto a = collect(matrix);
  const auto b = collect(reference);

  double error = 0.;
  for (const auto &[key, value] : b)
    {
      const auto it = a.find(key);
      error =
        std::max(error, std::abs(value - (it == a.end() ? 0. : it->second)));
    }
  for (const auto &[key, value] : a)
    if (b.find(key) == b.end())
      error = std::max(error, std::abs(value));
  error = Utilities::MPI::max(error, comm);
  AssertThrow(error < 1.e-11,
              ExcMessage("Device assembly differs from FEValues"));

  deallog << "dim=" << dim << " degree=" << degree
          << " coloring=" << use_coloring << ": OK" << std::endl;
}


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  mpi_initlog();

  for (const bool use_coloring : {false, true})
    {
      test<2, 1>(use_coloring);
      test<2, 2>(use_coloring);
      test<3, 2>(use_coloring);
    }
}
