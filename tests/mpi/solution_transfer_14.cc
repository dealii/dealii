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

// Verify that SolutionTransfer with and without averaging works on a
// parallel::shared::Triangulation without artificial cells for a vector that
// stores all entries on every process (Vector<double>). Every process has to
// end up with the full transferred vector. With averaging, this used to only
// contain the contributions of the locally owned cells.
//
// A linear function is transferred exactly.


#include <deal.II/base/function.h>

#include <deal.II/distributed/shared_tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/vector.h>

#include <deal.II/numerics/solution_transfer.h>

#include "../tests.h"


template <int dim>
void
test(const bool average_values)
{
  parallel::shared::Triangulation<dim> tria(MPI_COMM_WORLD,
                                            Triangulation<dim>::none,
                                            false);
  GridGenerator::hyper_cube(tria);
  tria.refine_global(dim == 2 ? 3 : 2);

  const FE_Q<dim> fe(2);
  DoFHandler<dim> dof_handler(tria);
  dof_handler.distribute_dofs(fe);

  const ScalarFunctionFromFunctionObject<dim> function([](const Point<dim> &p) {
    double value = 1.;
    for (unsigned int d = 0; d < dim; ++d)
      value += (d + 1.) * p[d];
    return value;
  });

  // Set the values of all degrees of freedom on every process.
  const auto set_values = [&](Vector<double> &vector) {
    const auto support_points =
      DoFTools::map_dofs_to_support_points(MappingQ<dim>(1), dof_handler);
    AssertDimension(support_points.size(), dof_handler.n_dofs());
    for (const auto &[i, p] : support_points)
      vector[i] = function.value(p);
  };

  Vector<double> solution(dof_handler.n_dofs());
  set_values(solution);

  // Coarsen the cells in the right half (complete families of siblings) and
  // refine the cells in the lower left corner.
  for (const auto &cell : tria.active_cell_iterators())
    if (cell->center()[0] > 0.5)
      cell->set_coarsen_flag();
    else if (cell->center()[0] < 0.25 && cell->center()[1] < 0.25)
      cell->set_refine_flag();
  tria.prepare_coarsening_and_refinement();

  SolutionTransfer<dim, Vector<double>> solution_transfer(dof_handler,
                                                          average_values);
  solution_transfer.prepare_for_coarsening_and_refinement(solution);
  tria.execute_coarsening_and_refinement();
  dof_handler.distribute_dofs(fe);

  Vector<double> transferred(dof_handler.n_dofs());
  solution_transfer.interpolate(transferred);

  Vector<double> expected(dof_handler.n_dofs());
  set_values(expected);

  transferred -= expected;
  AssertThrow(transferred.linfty_norm() < 1e-12, ExcInternalError());

  deallog << "OK" << std::endl;
}


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  MPILogInitAll                    log;

  deallog.push("2d");
  test<2>(false);
  test<2>(true);
  deallog.pop();
  deallog.push("3d");
  test<3>(false);
  test<3>(true);
  deallog.pop();
}
