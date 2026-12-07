// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2021 - 2024 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------



// Verify that SolutionTransfer yields the same result on parallel
// shared Triangulation objects with and without artificial cells.
//
// Test 'coarsening_and_refinement'.


#include <deal.II/base/function.h>
#include <deal.II/base/function_lib.h>
#include <deal.II/base/mpi.h>

#include <deal.II/distributed/shared_tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>

#include <deal.II/grid/filtered_iterator.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/solution_transfer.h>
#include <deal.II/numerics/vector_tools.h>

#include <boost/serialization/map.hpp>
#include <boost/serialization/string.hpp>
#include <boost/serialization/vector.hpp>

#include <map>
#include <string>
#include <vector>

#include "../tests.h"


template <int dim>
std::map<std::string, std::vector<double>>
refine_and_transfer(const Function<dim> &function, Triangulation<dim> &tria)
{
  FE_Q<dim>       fe(1);
  DoFHandler<dim> dh(tria);
  dh.distribute_dofs(fe);

  tria.begin_active()->set_refine_flag();
  tria.prepare_coarsening_and_refinement();

  using VectorType = LinearAlgebra::distributed::Vector<double>;
  VectorType sol_old(dh.locally_owned_dofs(),
                     DoFTools::extract_locally_relevant_dofs(dh),
                     MPI_COMM_WORLD);
  VectorTools::interpolate(MappingQ<dim>(1), dh, function, sol_old);
  sol_old.update_ghost_values();

  SolutionTransfer<dim, VectorType> soltrans(dh);
  soltrans.prepare_for_coarsening_and_refinement(sol_old);

  tria.execute_coarsening_and_refinement();
  dh.distribute_dofs(fe);

  VectorType sol_new(dh.locally_owned_dofs(),
                     DoFTools::extract_locally_relevant_dofs(dh),
                     MPI_COMM_WORLD);
  soltrans.interpolate(sol_new);
  sol_new.update_ghost_values();

  // Collect the values on all active cells, keyed by their CellId, so
  // that the result depends neither on the enumeration of the degrees of
  // freedom nor on the partition of the mesh: every process gathers the
  // values on its locally owned cells and the results are merged.
  std::map<std::string, std::vector<double>> values;

  Vector<double> cell_values(fe.n_dofs_per_cell());
  for (const auto &cell :
       dh.active_cell_iterators() | IteratorFilters::LocallyOwnedCell())
    {
      cell->get_dof_values(sol_new, cell_values);
      values[cell->id().to_string()] =
        std::vector<double>(cell_values.begin(), cell_values.end());
    }

  std::map<std::string, std::vector<double>> all_values;
  for (const auto &v : Utilities::MPI::all_gather(MPI_COMM_WORLD, values))
    all_values.insert(v.begin(), v.end());

  AssertDimension(all_values.size(), tria.n_active_cells());

  return all_values;
}


template <int dim>
void
test(const Function<dim> &function)
{
  parallel::shared::Triangulation<dim> tria(MPI_COMM_WORLD,
                                            Triangulation<dim>::none,
                                            false);
  parallel::shared::Triangulation<dim> tria_artificial(MPI_COMM_WORLD,
                                                       Triangulation<dim>::none,
                                                       true);
  GridGenerator::subdivided_hyper_cube(tria, 2);
  GridGenerator::subdivided_hyper_cube(tria_artificial, 2);

  const auto sol            = refine_and_transfer(function, tria);
  const auto sol_artificial = refine_and_transfer(function, tria_artificial);

  AssertDimension(sol.size(), sol_artificial.size());
  AssertThrow(sol == sol_artificial, ExcInternalError());

  deallog << "OK" << std::endl;
}


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  MPILogInitAll                    log;

  deallog.push("1d");
  test<1>(Functions::CosineFunction<1>());
  deallog.pop();
  deallog.push("2d");
  test<2>(Functions::CosineFunction<2>());
  deallog.pop();
  deallog.push("3d");
  test<3>(Functions::CosineFunction<3>());
  deallog.pop();
}
