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


//
// Check TpetraWrappers::Vector::reinit() and
// TpetraWrappers::BlockVector::reinit() from Utilities::MPI::Partitioner
// objects: size, locally owned elements, ghost state, and the values of ghost
// entries after importing from a non-ghosted vector.
//

#include <deal.II/base/index_set.h>
#include <deal.II/base/partitioner.h>

#include <deal.II/lac/trilinos_tpetra_block_vector.h>
#include <deal.II/lac/trilinos_tpetra_vector.h>

#include "../tests.h"


void
test()
{
  using VectorType      = LinearAlgebra::TpetraWrappers::Vector<double>;
  using BlockVectorType = LinearAlgebra::TpetraWrappers::BlockVector<double>;

  const MPI_Comm     comm    = MPI_COMM_WORLD;
  const unsigned int myid    = Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_procs = Utilities::MPI::n_mpi_processes(comm);

  constexpr unsigned int n_per_proc = 4;
  const unsigned int     size       = n_per_proc * n_procs;

  IndexSet owned(size);
  owned.add_range(n_per_proc * myid, n_per_proc * (myid + 1));

  //
  // Ghost the first entry owned by the next process, and the first entry
  // overall.
  //
  IndexSet relevant = owned;
  relevant.add_index((n_per_proc * (myid + 1)) % size);
  relevant.add_index(0);

  const auto partitioner =
    std::make_shared<const Utilities::MPI::Partitioner>(owned, relevant, comm);

  //
  // Non-ghosted vector
  //
  VectorType v;
  v.reinit(partitioner, /*make_ghosted=*/false);
  AssertThrow(v.size() == size, ExcInternalError());
  AssertThrow(v.locally_owned_elements() == owned, ExcInternalError());
  AssertThrow(v.has_ghost_elements() == false, ExcInternalError());
  deallog << "Vector, not ghosted: size " << v.size() << ", owned ";
  owned.print(deallog);

  for (const auto i : owned)
    v(i) = 1. + i;
  v.compress(VectorOperation::insert);

  //
  // Ghosted vector, filled by importing from the non-ghosted one
  //
  VectorType g;
  g.reinit(partitioner, /*make_ghosted=*/true);
  AssertThrow(g.size() == size, ExcInternalError());
  AssertThrow(g.has_ghost_elements() == true, ExcInternalError());
  g = v;
  deallog << "Vector, ghosted: values";
  for (const auto i : relevant)
    deallog << ' ' << i << ':' << g(i);
  deallog << std::endl;

  //
  // Block vector with two blocks of the same layout
  //
  BlockVectorType bv;
  bv.reinit(std::vector<std::shared_ptr<const Utilities::MPI::Partitioner>>(
              2, partitioner),
            /*make_ghosted=*/true);
  AssertThrow(bv.n_blocks() == 2, ExcInternalError());
  AssertThrow(bv.size() == 2 * size, ExcInternalError());
  AssertThrow(bv.has_ghost_elements() == true, ExcInternalError());
  for (unsigned int b = 0; b < bv.n_blocks(); ++b)
    AssertThrow(bv.block(b).locally_owned_elements() == owned,
                ExcInternalError());
  deallog << "BlockVector, ghosted: " << bv.n_blocks() << " blocks, size "
          << bv.size() << std::endl;
}



int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  MPILogInitAll                    log;

  test();
}
