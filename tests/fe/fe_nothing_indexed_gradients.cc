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

#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_nothing.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/vector.h>

#include "../tests.h"

template <int dim>
void
test()
{
  Triangulation<dim> triangulation;
  GridGenerator::hyper_cube(triangulation);

  FE_Nothing<dim> fe;
  DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  QGauss<dim>   quadrature(2);
  FEValues<dim> fe_values(fe,
                          quadrature,
                          update_values | update_gradients | update_hessians |
                            update_3rd_derivatives);
  fe_values.reinit(dof_handler.begin_active());

  Vector<double>                       solution(dof_handler.n_dofs());
  std::vector<types::global_dof_index> indices;

  AssertThrow(fe.n_dofs_per_cell() == 0, ExcInternalError());

  std::vector<Vector<double>> values(quadrature.size(), Vector<double>(1));
  std::vector<Vector<double>> laplacians(quadrature.size(), Vector<double>(1));

  for (unsigned int q = 0; q < quadrature.size(); ++q)
    {
      values[q][0]     = 5.0;
      laplacians[q][0] = 5.0;
    }

  fe_values.get_function_values(solution, make_array_view(indices), values);
  fe_values.get_function_laplacians(solution,
                                    make_array_view(indices),
                                    laplacians);

  for (unsigned int q = 0; q < quadrature.size(); ++q)
    {
      AssertThrow(values[q][0] == 0.0, ExcInternalError());
      AssertThrow(laplacians[q][0] == 0.0, ExcInternalError());
    }

  for (const bool quadrature_points_fastest : {false, true})
    {
      const unsigned int rows =
        quadrature_points_fastest ? 1 : quadrature.size();

      const unsigned int columns =
        quadrature_points_fastest ? quadrature.size() : 1;

      std::vector<std::vector<double>> indexed_values(
        rows, std::vector<double>(columns, 5.0));

      std::vector<std::vector<double>> indexed_laplacians(
        rows, std::vector<double>(columns, 5.0));

      std::vector<std::vector<Tensor<2, dim>>> hessians(
        rows, std::vector<Tensor<2, dim>>(columns));

      std::vector<std::vector<Tensor<3, dim>>> third_derivatives(
        rows, std::vector<Tensor<3, dim>>(columns));

      for (auto &row : hessians)
        for (auto &hessian : row)
          hessian[0][0] = 5.0;

      for (auto &row : third_derivatives)
        for (auto &derivative : row)
          derivative[0][0][0] = 5.0;

      fe_values.get_function_values(solution,
                                    make_array_view(indices),
                                    make_array_view(indexed_values),
                                    quadrature_points_fastest);

      fe_values.get_function_laplacians(solution,
                                        make_array_view(indices),
                                        indexed_laplacians,
                                        quadrature_points_fastest);

      fe_values.get_function_hessians(solution,
                                      make_array_view(indices),
                                      make_array_view(hessians),
                                      quadrature_points_fastest);

      fe_values.get_function_third_derivatives(solution,
                                               make_array_view(indices),
                                               make_array_view(
                                                 third_derivatives),
                                               quadrature_points_fastest);

      for (const auto &row : indexed_values)
        for (const auto value : row)
          AssertThrow(value == 0.0, ExcInternalError());

      for (const auto &row : indexed_laplacians)
        for (const auto value : row)
          AssertThrow(value == 0.0, ExcInternalError());

      for (const auto &row : hessians)
        for (const auto &hessian : row)
          AssertThrow(hessian.norm_square() == 0.0, ExcInternalError());

      for (const auto &row : third_derivatives)
        for (const auto &derivative : row)
          AssertThrow(derivative.norm_square() == 0.0, ExcInternalError());

      std::vector<std::vector<Tensor<1, dim>>> gradients(
        rows, std::vector<Tensor<1, dim>>(columns));

      for (auto &row : gradients)
        for (auto &gradient : row)
          for (unsigned int d = 0; d < dim; ++d)
            gradient[d] = 5.0;

      fe_values.get_function_gradients(solution,
                                       make_array_view(indices),
                                       make_array_view(gradients),
                                       quadrature_points_fastest);

      for (const auto &row : gradients)
        for (const auto &gradient : row)
          AssertThrow(gradient.norm_square() == 0.0, ExcInternalError());
    }

  deallog << dim << "D: OK" << std::endl;
}

int
main()
{
  initlog();

  test<2>();
  test<3>();
}
