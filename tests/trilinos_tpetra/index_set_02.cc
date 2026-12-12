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



// Test conversion from a Tpetra map back to an IndexSet, including
// overlapping IndexSets. Tpetra version of trilinos/index_set_02.

#include <deal.II/base/index_set.h>
#include <deal.II/base/utilities.h>

#include <deal.II/lac/trilinos_tpetra_vector.h>

#include "../tests.h"


void
test()
{
  IndexSet set_my(100);
  IndexSet set_ghost(100);

  unsigned int myid = Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);

  if (myid == 0)
    {
      set_my.add_range(0, 50);
      set_ghost.add_range(0, 50);
      set_ghost.add_range(55, 60);
    }
  else if (myid == 1)
    {
      set_my.add_range(50, 100);
      set_ghost.add_range(45, 100);
    }
  else
    {
    }

  auto check = [&](IndexSet &idxset) {
    deallog << "IndexSet before size=" << idxset.size() << " values: ";
    idxset.print(deallog);
    using MapType =
      LinearAlgebra::TpetraWrappers::TpetraTypes::MapType<MemorySpace::Host>;
    const Teuchos::RCP<const MapType> map =
      idxset.make_tpetra_map_rcp(MPI_COMM_WORLD, true);
    IndexSet back(map);
    deallog << "IndexSet after size=" << back.size() << " values: ";
    back.print(deallog);
  };

  deallog << "without overlap:" << std::endl;
  check(set_my);

  deallog << "with overlap:" << std::endl;
  check(set_ghost);

  LinearAlgebra::TpetraWrappers::Vector<double, MemorySpace::Host> v;

  v.reinit(set_my, set_ghost, MPI_COMM_WORLD);
  IndexSet from_partitioner(Teuchos::rcpFromRef(v.trilinos_partitioner()));
  deallog << "vec size: " << v.size()
          << " from_partitioner: " << from_partitioner.size() << std::endl;

  from_partitioner.print(deallog);
}



int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

  MPILogInitAll log;
  test();
}
