// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2026 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------


// Test TransfiniteInterpolationManifold is correctly copied between
// triangulations.

#include <deal.II/distributed/repartitioning_policy_tools.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/manifold_lib.h>
#include <deal.II/grid/tria.h>

#include <deal.II/multigrid/mg_transfer_global_coarsening.h>

#include <memory>

#include "../tests.h"

int
main(int argc, char *argv[])
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  MPILogInitAll                    log;

  const unsigned int dim = 2;

  const auto test = [](const auto &mg_triangulations) {
    for (const auto &mg_triangulation : mg_triangulations)
      {
        const auto tfm =
          dynamic_cast<const TransfiniteInterpolationManifold<dim> *>(
            &mg_triangulation->get_manifold(1));

        Assert(tfm->check_triangulation(*mg_triangulation), ExcInternalError());
        Assert(tfm->get_level_coarse() == 0, ExcInternalError());
      }
  };

  {
    Triangulation<dim> tria;
    GridGenerator::channel_with_cylinder(tria);

    tria.refine_global(2);

    const auto mg_triangulations =
      MGTransferGlobalCoarseningTools::create_geometric_coarsening_sequence(
        tria);
    test(mg_triangulations);
  }

  {
    parallel::distributed::Triangulation<dim> tria(MPI_COMM_WORLD);
    GridGenerator::channel_with_cylinder(tria);

    tria.refine_global(2);

    const auto mg_triangulations =
      MGTransferGlobalCoarseningTools::create_geometric_coarsening_sequence(
        tria);
    test(mg_triangulations);
  }

  {
    parallel::distributed::Triangulation<dim> tria(MPI_COMM_WORLD);
    GridGenerator::channel_with_cylinder(tria);

    tria.refine_global(2);

    RepartitioningPolicyTools::DefaultPolicy<dim> policy(true);
    const auto                                    mg_triangulations =
      MGTransferGlobalCoarseningTools::create_geometric_coarsening_sequence(
        tria, policy);
    test(mg_triangulations);
  }

  deallog << "OK" << std::endl;

  return 0;
}
