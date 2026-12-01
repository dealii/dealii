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



// Test MatrixFreeTools::compute_matrix by comparing device and FEValues
// assembly for isotropic linear elasticity on an adaptively refined square
// with homogeneous displacement boundary conditions.

#include <deal.II/base/function_lib.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/trilinos_tpetra_sparse_matrix.h>

#include <deal.II/matrix_free/tools.h>

#include <deal.II/numerics/vector_tools.h>

#include "../tests.h"


constexpr int    dim    = 2;
constexpr int    degree = 1;
constexpr double lambda = 3.;
constexpr double mu     = 2.;


struct ElasticityOperation
{
  DEAL_II_HOST_DEVICE void
  operator()(Portable::FEEvaluation<dim, degree, degree + 1, dim> *phi,
             const int                                             q) const
  {
    const auto strain = phi->get_symmetric_gradient(q);
    const auto stress =
      2. * mu * strain + lambda * trace(strain) * unit_symmetric_tensor<dim>();
    phi->submit_symmetric_gradient(stress, q);
  }
};


void
test(const bool use_coloring)
{
  Triangulation<dim> triangulation;
  GridGenerator::hyper_cube(triangulation);
  triangulation.refine_global(2);
  triangulation.begin_active()->set_refine_flag();
  triangulation.execute_coarsening_and_refinement();

  const FESystem<dim> fe(FE_Q<dim>{degree}, dim);
  DoFHandler<dim>     dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  auto constraints = DoFTools::make_default_constraints(dof_handler);
  VectorTools::interpolate_boundary_values(dof_handler,
                                           0,
                                           Functions::ZeroFunction<dim>(dim),
                                           constraints);
  constraints.close();

  DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
  DoFTools::make_sparsity_pattern(dof_handler,
                                  dynamic_sparsity,
                                  constraints,
                                  false);
  SparsityPattern sparsity;
  sparsity.copy_from(dynamic_sparsity);

  LinearAlgebra::TpetraWrappers::SparseMatrix<double, MemorySpace::Default>
    matrix;
  matrix.reinit(sparsity);

  Portable::MatrixFree<dim, double>                 matrix_free;
  Portable::MatrixFree<dim, double>::AdditionalData additional_data;
  additional_data.mapping_update_flags = update_gradients | update_JxW_values;
  additional_data.use_coloring         = use_coloring;
  matrix_free.reinit(dof_handler,
                     constraints,
                     QGauss<1>(degree + 1),
                     additional_data);

  MatrixFreeTools::compute_matrix<dim, degree, degree + 1, dim>(
    matrix_free,
    matrix,
    ElasticityOperation(),
    EvaluationFlags::gradients,
    EvaluationFlags::gradients);

  SparseMatrix<double> reference(sparsity);
  FEValues<dim>        fe_values(fe,
                                 QGauss<dim>(degree + 1),
                                 update_gradients | update_JxW_values);
  const FEValuesExtractors::Vector displacement(0);
  FullMatrix<double> cell_matrix(fe.n_dofs_per_cell(), fe.n_dofs_per_cell());
  std::vector<types::global_dof_index> indices(fe.n_dofs_per_cell());

  for (const auto &cell : dof_handler.active_cell_iterators())
    {
      fe_values.reinit(cell);
      cell_matrix = 0.;
      for (const unsigned int q : fe_values.quadrature_point_indices())
        for (const unsigned int i : fe_values.dof_indices())
          {
            const auto strain_i =
              fe_values[displacement].symmetric_gradient(i, q);
            const auto div_i = fe_values[displacement].divergence(i, q);
            for (const unsigned int j : fe_values.dof_indices())
              cell_matrix(i, j) +=
                (2. * mu *
                   (strain_i *
                    fe_values[displacement].symmetric_gradient(j, q)) +
                 lambda * div_i * fe_values[displacement].divergence(j, q)) *
                fe_values.JxW(q);
          }
      cell->get_dof_indices(indices);
      constraints.distribute_local_to_global(cell_matrix, indices, reference);
    }

  for (const auto &line : constraints.get_lines())
    reference.set(line.index, line.index, 1.);

  for (auto entry = reference.begin(); entry != reference.end(); ++entry)
    AssertThrow(std::abs(matrix.el(entry->row(), entry->column()) -
                         entry->value()) < 1.e-11,
                ExcMessage("Device elasticity assembly differs from FEValues"));

  deallog << "coloring=" << use_coloring << ": OK" << std::endl;
}


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi(argc, argv, testing_max_num_threads());
  initlog();

  test(false);
  test(true);
}
