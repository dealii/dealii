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



// Test KellyErrorEstimator on a mesh that features FE_Nothing elements.

#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_nothing.h>
#include <deal.II/fe/fe_q.h>

#include <deal.II/grid/tria.h>

#include <deal.II/hp/fe_collection.h>

#include <deal.II/lac/vector.h>

#include <deal.II/numerics/error_estimator.h>

#include "../tests.h"

#include "../test_grids.h"



template <int dim>
void
test()
{
  // Setup grid and dofs. We create two cells, from which the first is
  // FE_Q(1) and the second is FE_Nothing.
  Triangulation<dim> tria;
  TestGrids::hyper_line(tria, 2);

  hp::FECollection<dim> fes;
  fes.push_back(FE_Q<dim>(1));
  fes.push_back(FE_Nothing<dim>());

  DoFHandler<dim> dofh(tria);
  unsigned int    count = 0;
  for (const auto &cell : dofh.active_cell_iterators())
    {
      cell->set_active_fe_index(count);
      cell->set_material_id(count);
      count++;
    }
  AssertThrow(count == 2, ExcInternalError());
  dofh.distribute_dofs(fes);

  // Setup solution. Contents are irrelevant.
  Vector<double> solution(dofh.n_dofs());

  // Test Kelly on the FE_Q part of the domain.
  Vector<float> estimated_error_per_cell(tria.n_active_cells());
  KellyErrorEstimator<dim>::estimate(
    dofh,
    QGauss<dim - 1>(2),
    /* neumann_bc = */ std::map<types::boundary_id, const Function<dim> *>(),
    solution,
    estimated_error_per_cell,
    ComponentMask(),
    /* coefficients = */ nullptr,
    /* n_threads = */ numbers::invalid_unsigned_int,
    /* subdomain_id = */ numbers::invalid_subdomain_id,
    /* material_id = */ 0);

  deallog << "OK" << std::endl;
}


int
main()
{
  initlog();
  test<2>();

  return 0;
}
