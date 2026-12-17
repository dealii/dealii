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

// Test FE_Nedelec<dim>::get_embedding_dofs() and
// FE_Nedelec<dim>::get_interpolation_matrix() in 2d and 3d, including
// FETools::get_interpolation_matrix(), FESystem wrapping, and hp
// SolutionTransfer with p-refinement and p-coarsening.

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_tools.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/hp/fe_collection.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/solution_transfer.h>
#include <deal.II/numerics/vector_tools.h>

#include "../tests.h"


template <int dim>
class ExactNedelecField : public Function<dim>
{
public:
  ExactNedelecField()
    : Function<dim>(dim)
  {}

  double
  value(const Point<dim> &p, const unsigned int component) const override
  {
    if (component == 0)
      return 1.2 - 0.5 * p[1] + (dim == 3 ? 0.3 * p[2] : 0.0);
    else if (component == 1)
      return -0.7 + 0.4 * p[0] - (dim == 3 ? 0.6 * p[2] : 0.0);
    else
      return 0.9 - 0.2 * p[0] + 0.8 * p[1];
  }
};


template <int dim>
class HigherOrderNedelecField : public Function<dim>
{
public:
  HigherOrderNedelecField()
    : Function<dim>(dim)
  {}

  double
  value(const Point<dim> &p, const unsigned int component) const override
  {
    if constexpr (dim == 2)
      {
        if (component == 0)
          return 0.5 + 1.2 * p[0] - 0.7 * p[1] * p[1];
        else
          return -0.3 + 0.8 * p[0] * p[0] + 0.9 * p[1];
      }
    else
      {
        if (component == 0)
          return 0.5 + 1.2 * p[0] - 0.7 * p[1] * p[1] * p[2] * p[2];
        else if (component == 1)
          return -0.3 + 0.8 * p[0] * p[0] * p[2] * p[2] + 0.9 * p[1];
        else
          return 0.4 + 0.6 * p[0] * p[0] * p[1] * p[1] - 1.1 * p[2];
      }
  }
};


template <int dim>
void
test_interpolation_matrices(const unsigned int max_order)
{
  Triangulation<dim> unit_tria;
  GridGenerator::hyper_cube(unit_tria);
  const MappingQ1<dim> mapping;

  std::vector<FE_Nedelec<dim>> fes;
  for (unsigned int k = 0; k <= max_order; ++k)
    fes.emplace_back(k);

  for (unsigned int k1 = 0; k1 <= max_order; ++k1)
    for (unsigned int k2 = 0; k2 <= max_order; ++k2)
      {
        const FE_Nedelec<dim> &fe1 = fes[k1];
        const FE_Nedelec<dim> &fe2 = fes[k2];

        FullMatrix<double> M(fe2.n_dofs_per_cell(), fe1.n_dofs_per_cell());
        fe2.get_interpolation_matrix(fe1, M);

        // Verify FETools::get_interpolation_matrix forwards identically.
        FullMatrix<double> M_tools(fe2.n_dofs_per_cell(),
                                   fe1.n_dofs_per_cell());
        FETools::get_interpolation_matrix(fe1, fe2, M_tools);
        M_tools.add(-1.0, M);
        AssertThrow(M_tools.frobenius_norm() == 0.0, ExcInternalError());

        if (k1 <= k2)
          {
            // Every shape function of fe1 must be reproduced exactly by M in
            // fe2 at all quadrature points of the reference cell.
            const QGauss<dim> quad(k2 + 2);
            FEValues<dim>     fv1(mapping, fe1, quad, update_values);
            FEValues<dim>     fv2(mapping, fe2, quad, update_values);
            fv1.reinit(unit_tria.begin_active());
            fv2.reinit(unit_tria.begin_active());

            double max_err = 0.0;
            for (unsigned int j = 0; j < fe1.n_dofs_per_cell(); ++j)
              {
                std::vector<std::pair<unsigned int, double>> col;
                for (unsigned int i = 0; i < fe2.n_dofs_per_cell(); ++i)
                  if (M(i, j) != 0.0)
                    col.emplace_back(i, M(i, j));

                for (unsigned int q = 0; q < quad.size(); ++q)
                  for (unsigned int c = 0; c < dim; ++c)
                    {
                      const double ref = fv1.shape_value_component(j, q, c);
                      double       val = 0.0;
                      for (const auto &[i, w] : col)
                        val += w * fv2.shape_value_component(i, q, c);
                      max_err = std::max(max_err, std::abs(val - ref));
                    }
              }
            AssertThrow(max_err < 1e-13,
                        ExcMessage("Shape function embedding mismatch"));

            // Coarsening after embedding must be the exact identity.
            FullMatrix<double> R(fe1.n_dofs_per_cell(), fe2.n_dofs_per_cell());
            fe1.get_interpolation_matrix(fe2, R);
            FullMatrix<double> prod(fe1.n_dofs_per_cell(),
                                    fe1.n_dofs_per_cell());
            R.mmult(prod, M);
            for (unsigned int i = 0; i < prod.m(); ++i)
              prod(i, i) -= 1.0;
            AssertThrow(prod.frobenius_norm() == 0.0,
                        ExcMessage("R * M must equal identity"));
          }
      }

  // Verify FESystem<dim>(FE_Nedelec<dim>, 2) works via base-element dispatch.
  {
    const FESystem<dim> fe1(FE_Nedelec<dim>(0), 2);
    const FESystem<dim> fe2(FE_Nedelec<dim>(2), 2);
    FullMatrix<double>  M(fe2.n_dofs_per_cell(), fe1.n_dofs_per_cell());
    fe2.get_interpolation_matrix(fe1, M);
    FullMatrix<double> R(fe1.n_dofs_per_cell(), fe2.n_dofs_per_cell());
    fe1.get_interpolation_matrix(fe2, R);
    FullMatrix<double> prod(fe1.n_dofs_per_cell(), fe1.n_dofs_per_cell());
    R.mmult(prod, M);
    for (unsigned int i = 0; i < prod.m(); ++i)
      prod(i, i) -= 1.0;
    AssertThrow(prod.frobenius_norm() == 0.0,
                ExcMessage("FESystem(FE_Nedelec) R * M must equal identity"));
  }

  // Verify incompatible source throws ExcInterpolationNotImplemented.
  {
    const FE_Nedelec<dim> fe_nd(1);
    const FE_Q<dim>       fe_q(1);
    FullMatrix<double>    M(fe_nd.n_dofs_per_cell(), fe_q.n_dofs_per_cell());
    bool                  caught = false;
    try
      {
        fe_nd.get_interpolation_matrix(fe_q, M);
      }
    catch (const typename FiniteElement<dim>::ExcInterpolationNotImplemented &)
      {
        caught = true;
      }
    AssertThrow(caught, ExcMessage("Expected ExcInterpolationNotImplemented"));
  }

  deallog << "dim=" << dim << " matrices OK (max_order=" << max_order << ")"
          << std::endl;
}


template <int dim>
void
test_hp_solution_transfer()
{
  Triangulation<dim> tria;
  GridGenerator::subdivided_hyper_cube(tria, 2);

  hp::FECollection<dim> fe_collection;
  for (unsigned int k = 0; k <= 2; ++k)
    fe_collection.push_back(FE_Nedelec<dim>(k));

  DoFHandler<dim> dh(tria);
  unsigned int    idx = 0;
  for (const auto &cell : dh.active_cell_iterators())
    cell->set_active_fe_index((idx++) % 2); // mix k=0 and k=1
  dh.distribute_dofs(fe_collection);

  AffineConstraints<double> constraints;
  DoFTools::make_hanging_node_constraints(dh, constraints);
  constraints.close();

  const ExactNedelecField<dim> field;
  Vector<double>               sol(dh.n_dofs());
  VectorTools::interpolate(MappingQ1<dim>(), dh, field, sol);
  constraints.distribute(sol);

  // Mix p-refinement (0->2, 1->2) and p-coarsening (1->0) on cells.
  SolutionTransfer<dim, Vector<double>> sol_trans(dh);
  idx = 0;
  for (const auto &cell : dh.active_cell_iterators())
    {
      if (idx % 3 == 0)
        cell->set_future_fe_index(2);
      else if (idx % 3 == 1)
        cell->set_future_fe_index(0);
      else
        cell->set_future_fe_index(1);
      ++idx;
    }
  tria.prepare_coarsening_and_refinement();
  sol_trans.prepare_for_coarsening_and_refinement(sol);
  tria.execute_coarsening_and_refinement();
  dh.distribute_dofs(fe_collection);

  AffineConstraints<double> new_constraints;
  DoFTools::make_hanging_node_constraints(dh, new_constraints);
  new_constraints.close();

  Vector<double> new_sol(dh.n_dofs());
  sol_trans.interpolate(new_sol);
  new_constraints.distribute(new_sol);

  Vector<double> cell_err(tria.n_active_cells());
  VectorTools::integrate_difference(MappingQ1<dim>(),
                                    dh,
                                    new_sol,
                                    field,
                                    cell_err,
                                    QGauss<dim>(4),
                                    VectorTools::L2_norm);
  const double l2_err =
    VectorTools::compute_global_error(tria, cell_err, VectorTools::L2_norm);
  AssertThrow(l2_err < 1e-12,
              ExcMessage(
                "hp SolutionTransfer failed to reproduce exact field"));

  deallog << "dim=" << dim << " hp SolutionTransfer OK" << std::endl;
}


template <int dim>
void
test_hp_solution_transfer_high_order()
{
  Triangulation<dim> tria;
  if constexpr (dim == 3)
    {
      // Two right-handed cubes sharing face x=1 with non-default orientation
      // (+90 deg rotation around x-axis).
      std::vector<Point<3>>    vertices = {{0, 0, 0},
                                           {1, 0, 0},
                                           {0, 1, 0},
                                           {1, 1, 0},
                                           {0, 0, 1},
                                           {1, 0, 1},
                                           {0, 1, 1},
                                           {1, 1, 1},
                                           {2, 0, 0},
                                           {2, 1, 0},
                                           {2, 0, 1},
                                           {2, 1, 1}};
      std::vector<CellData<3>> cells(2);
      cells[0].vertices = {0, 1, 2, 3, 4, 5, 6, 7};
      cells[1].vertices = {3, 9, 7, 11, 1, 8, 5, 10};
      tria.create_triangulation(vertices, cells, SubCellData());
    }
  else
    GridGenerator::subdivided_hyper_cube(tria, 2);

  hp::FECollection<dim> fe_collection;
  for (unsigned int k = 1; k <= 3; ++k)
    fe_collection.push_back(FE_Nedelec<dim>(k));

  DoFHandler<dim> dh(tria);
  unsigned int    idx = 0;
  for (const auto &cell : dh.active_cell_iterators())
    cell->set_active_fe_index((idx++) % 2 +
                              1); // mix k=2 (idx 1) and k=3 (idx 2)
  dh.distribute_dofs(fe_collection);

  AffineConstraints<double> constraints;
  DoFTools::make_hanging_node_constraints(dh, constraints);
  constraints.close();

  const HigherOrderNedelecField<dim> field;
  Vector<double>                     sol(dh.n_dofs());
  VectorTools::interpolate(MappingQ1<dim>(), dh, field, sol);
  constraints.distribute(sol);

  // Mix p-refinement (2->3) and p-coarsening (3->1) with non-zero
  // higher-order edge, face, and cell modes.
  SolutionTransfer<dim, Vector<double>> sol_trans(dh);
  idx = 0;
  for (const auto &cell : dh.active_cell_iterators())
    {
      cell->set_future_fe_index((idx % 2 == 0) ? 2 : 0); // 2->3 and 3->1
      ++idx;
    }
  tria.prepare_coarsening_and_refinement();
  sol_trans.prepare_for_coarsening_and_refinement(sol);
  tria.execute_coarsening_and_refinement();
  dh.distribute_dofs(fe_collection);

  AffineConstraints<double> new_constraints;
  DoFTools::make_hanging_node_constraints(dh, new_constraints);
  new_constraints.close();

  Vector<double> new_sol(dh.n_dofs());
  sol_trans.interpolate(new_sol);
  new_constraints.distribute(new_sol);

  Vector<double> cell_err(tria.n_active_cells());
  VectorTools::integrate_difference(MappingQ1<dim>(),
                                    dh,
                                    new_sol,
                                    field,
                                    cell_err,
                                    QGauss<dim>(5),
                                    VectorTools::L2_norm);
  const double l2_err =
    VectorTools::compute_global_error(tria, cell_err, VectorTools::L2_norm);
  AssertThrow(l2_err < 1e-12,
              ExcMessage("High-order hp SolutionTransfer mismatch: " +
                         std::to_string(l2_err)));

  deallog << "dim=" << dim << " high-order hp SolutionTransfer OK" << std::endl;
}


int
main()
{
  initlog();
  test_interpolation_matrices<2>(3);
  test_interpolation_matrices<3>(4);
  test_hp_solution_transfer<2>();
  test_hp_solution_transfer<3>();
  test_hp_solution_transfer_high_order<2>();
  test_hp_solution_transfer_high_order<3>();
}
