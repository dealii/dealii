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

// Verify that parallel::shared::Triangulation::load() partitions the
// triangulation read from the files written by save(): every active cell is
// owned by exactly one process, and the number of artificial cells is the
// same as before saving.


#include <deal.II/base/mpi.h>

#include <deal.II/distributed/shared_tria.h>

#include <deal.II/grid/grid_generator.h>

#include "../tests.h"


template <int dim>
void
print(const parallel::shared::Triangulation<dim> &tria)
{
  unsigned int n_locally_owned = 0;
  unsigned int n_artificial    = 0;
  for (const auto &cell : tria.active_cell_iterators())
    {
      if (cell->is_locally_owned())
        ++n_locally_owned;
      if (cell->is_artificial())
        ++n_artificial;
    }

  AssertThrow(n_locally_owned == tria.n_locally_owned_active_cells(),
              ExcInternalError());
  AssertThrow(Utilities::MPI::sum(n_locally_owned, MPI_COMM_WORLD) ==
                tria.n_global_active_cells(),
              ExcInternalError());

  deallog << "active cells: " << tria.n_active_cells()
          << ", global: " << tria.n_global_active_cells()
          << ", locally owned: " << n_locally_owned
          << ", artificial: " << n_artificial << std::endl;
}



template <int dim>
void
test(const bool allow_artificial_cells)
{
  const std::string filename = "save_load_" + std::to_string(dim) + "d" +
                               (allow_artificial_cells ? "_artificial" : "");

  {
    parallel::shared::Triangulation<dim> tria(
      MPI_COMM_WORLD,
      Triangulation<dim>::limit_level_difference_at_vertices,
      allow_artificial_cells,
      parallel::shared::Triangulation<dim>::partition_zorder);
    GridGenerator::hyper_cube(tria);
    tria.refine_global(3);
    for (const auto &cell : tria.active_cell_iterators())
      if (cell->is_locally_owned() && cell->center().norm() < 0.5)
        cell->set_refine_flag();
    tria.execute_coarsening_and_refinement();

    print(tria);
    tria.save(filename);
  }

  {
    parallel::shared::Triangulation<dim> tria(
      MPI_COMM_WORLD,
      Triangulation<dim>::limit_level_difference_at_vertices,
      allow_artificial_cells,
      parallel::shared::Triangulation<dim>::partition_zorder);
    GridGenerator::hyper_cube(tria);
    tria.load(filename);

    print(tria);
  }
}


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  MPILogInitAll                    log;

  for (const bool allow_artificial_cells : {true, false})
    {
      deallog.push("2d");
      test<2>(allow_artificial_cells);
      deallog.pop();
      deallog.push("3d");
      test<3>(allow_artificial_cells);
      deallog.pop();
    }
}
