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

// Check DoFHandler::renumber_dofs() on a 1d parallel::shared::Triangulation
// with artificial cells. Such a triangulation uses the ParallelDistributed
// policy, which renumbers only the locally owned degrees of freedom. Reverse
// the locally owned degrees of freedom on every process and check the indices
// on locally owned and ghost cells against the indices the owners of the cells
// report.
//
// With the z-order partitioner, the 16 cells are partitioned 6/4/6 among three
// processes (the z-order split 5/5/6 assigns the siblings 4 and 5 to different
// processes, which are then grouped on the lower rank). A vertex on the
// interface between two processes belongs to the process with the lower rank.
// Rank 0 owns the indices [0,12], rank 1 owns [13,20], and rank 2 owns
// [21,32]. The old and new indices of the degrees of freedom at the vertices
// and cell midpoints, from left to right, and the locally owned (o), ghost (g)
// and artificial (.) cells on each process are:
//
// clang-format off
//              |-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|
//   old:       0  2  1  4  3  6  5  8  7 10  9 12 11 14 13 16 15 18 17 20 19 22 21 24 23 26 25 28 27 30 29 32 31
//   new:      12 10 11  8  9  6  7  4  5  2  3  0  1 19 20 17 18 15 16 13 14 31 32 29 30 27 28 25 26 23 24 21 22
//              |-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|
//   owner:        0     0     0     0     0     0     1     1     1     1     2     2     2     2     2     2
//   rank 0:       o     o     o     o     o     o     g     .     .     .     .     .     .     .     .     .
//   rank 1:       .     .     .     .     .     g     o     o     o     o     g     .     .     .     .     .
//   rank 2:       .     .     .     .     .     .     .     .     .     g     o     o     o     o     o     o
// clang-format on

#include <deal.II/base/mpi.h>

#include <deal.II/distributed/shared_tria.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_q.h>

#include <deal.II/grid/grid_generator.h>

#include <set>

#include "../tests.h"


void
test()
{
  const MPI_Comm comm = MPI_COMM_WORLD;

  parallel::shared::Triangulation<1> tria(
    comm,
    Triangulation<1>::none,
    /*allow_artificial_cells=*/true,
    parallel::shared::Triangulation<1>::partition_zorder);
  GridGenerator::hyper_cube(tria);
  tria.refine_global(4);

  const FE_Q<1> fe(2);
  DoFHandler<1> dof_handler(tria);
  dof_handler.distribute_dofs(fe);

  const unsigned int            dofs_per_cell = fe.n_dofs_per_cell();
  const types::global_dof_index n_dofs        = dof_handler.n_dofs();

  const IndexSet locally_owned = dof_handler.locally_owned_dofs();
  const types::global_dof_index n_locally_owned = locally_owned.n_elements();

  const std::vector<IndexSet> locally_owned_per_process =
    Utilities::MPI::all_gather(comm, locally_owned);

  const std::vector<types::subdomain_id> &true_owner =
    tria.get_true_subdomain_ids_of_cells();

  const auto owner_of_dof = [&](const types::global_dof_index i) {
    for (unsigned int p = 0; p < locally_owned_per_process.size(); ++p)
      if (locally_owned_per_process[p].is_element(i))
        return p;
    AssertThrow(false, ExcInternalError());
    return numbers::invalid_unsigned_int;
  };

  //
  // Compute the "reversed" index of an arbitrary degree of freedom, which is
  // obtained by reversing the locally owned range of the process owning it:
  //
  const auto reversed = [&](const types::global_dof_index i) {
    const IndexSet &owned = locally_owned_per_process[owner_of_dof(i)];
    return owned.nth_index_in_set(owned.n_elements() - 1 -
                                  owned.index_within_set(i));
  };

  //
  // Collect the global dof indices of all active cells from the owner of
  // each cell.
  //
  const auto indices_from_owners = [&]() {
    std::vector<types::global_dof_index> local(tria.n_active_cells() *
                                                 dofs_per_cell,
                                               0);
    std::vector<types::global_dof_index> indices(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators())
      if (cell->is_locally_owned())
        {
          cell->get_dof_indices(indices);
          std::copy(indices.begin(),
                    indices.end(),
                    local.begin() + cell->active_cell_index() * dofs_per_cell);
        }
    std::vector<types::global_dof_index> global(local.size());
    Utilities::MPI::sum(local, comm, global);
    return global;
  };

  //
  // Check that the indices on locally owned and ghost cells match the ones
  // reported by the owners. Artificial cells carry no indices.
  //
  const auto check_against_owners =
    [&](const std::vector<types::global_dof_index> &expected) {
      std::vector<types::global_dof_index> indices(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        if (!cell->is_artificial())
          {
            cell->get_dof_indices(indices);
            for (unsigned int i = 0; i < dofs_per_cell; ++i)
              AssertThrow(
                indices[i] ==
                  expected[cell->active_cell_index() * dofs_per_cell + i],
                ExcInternalError());
          }
    };

  const std::vector<types::global_dof_index> old_indices =
    indices_from_owners();

  //
  // Check that the indices reported by the owners form a consistent global
  // numbering: neighboring cells share the index on their common vertex,
  // every index in [0, n_dofs) is used, and every degree of freedom is owned
  // by the owner of one of the cells it lives on. (For FE_Q in 1d, the first
  // two degrees of freedom of a cell are located on its two vertices.)
  //
  {
    std::set<types::global_dof_index> all_indices;
    for (const auto &cell : tria.active_cell_iterators())
      {
        const unsigned int c = cell->active_cell_index();
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          {
            const types::global_dof_index index =
              old_indices[c * dofs_per_cell + i];
            AssertThrow(index < n_dofs, ExcInternalError());
            all_indices.insert(index);

            std::set<types::subdomain_id> owners = {true_owner[c]};
            if (i < 2 && !cell->at_boundary(i))
              owners.insert(true_owner[cell->neighbor(i)->active_cell_index()]);
            AssertThrow(owners.count(owner_of_dof(index)) == 1,
                        ExcInternalError());
          }

        if (!cell->at_boundary(1))
          AssertThrow(old_indices[c * dofs_per_cell + 1] ==
                        old_indices[cell->neighbor(1)->active_cell_index() *
                                    dofs_per_cell],
                      ExcInternalError());
      }
    AssertThrow(all_indices.size() == n_dofs, ExcInternalError());
  }

  check_against_owners(old_indices);

  std::vector<types::global_dof_index> new_numbers(n_locally_owned);
  for (types::global_dof_index i = 0; i < n_locally_owned; ++i)
    new_numbers[i] = reversed(locally_owned.nth_index_in_set(i));
  dof_handler.renumber_dofs(new_numbers);

  AssertThrow(dof_handler.locally_owned_dofs() == locally_owned,
              ExcInternalError());

  //
  // Check that all indices on locally owned and ghost cells, including the
  // ones owned by other processes, are the reversed old indices, and that
  // the owners report the same:
  //
  std::vector<types::global_dof_index> expected(old_indices.size());
  for (unsigned int i = 0; i < old_indices.size(); ++i)
    expected[i] = reversed(old_indices[i]);
  check_against_owners(expected);

  AssertThrow(indices_from_owners() == expected, ExcInternalError());

  unsigned int n_ghost_cells = 0;
  for (const auto &cell : dof_handler.active_cell_iterators())
    n_ghost_cells += cell->is_ghost();

  deallog << "n_dofs: " << n_dofs
          << ", n_locally_owned_dofs: " << n_locally_owned
          << ", n_ghost_cells: " << n_ghost_cells << std::endl;
}


int
main(int argc, char *argv[])
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  MPILogInitAll                    log;

  test();
}
