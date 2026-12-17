// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2019 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------


// check MPI::CollectiveMutex

#include <deal.II/base/mpi.h>

#include "../tests.h"


void
unguarded(MPI_Comm comm)
{
  int        tag     = 12345;
  const auto my_rank = Utilities::MPI::this_mpi_process(comm);
  const auto n_ranks = Utilities::MPI::n_mpi_processes(comm);

  if (my_rank == 0)
    {
      std::set<int> received_from;
      MPI_Status    status;

      for (unsigned int n = 1; n < n_ranks; ++n)
        {
          unsigned int value;
          MPI_Recv(&value, 1, MPI_UNSIGNED, MPI_ANY_SOURCE, tag, comm, &status);

          AssertThrow(received_from.count(status.MPI_SOURCE) == 0,
                      ExcMessage("oh no!"));
          received_from.insert(status.MPI_SOURCE);
        }
    }
  else
    {
      unsigned int value = 123;
      int          dest  = 0;
      MPI_Send(&value, 1, MPI_UNSIGNED, dest, tag, comm);
    }
}



void
test(MPI_Comm comm)
{
  // check that we can use a static mutex:
  static Utilities::MPI::CollectiveMutex      mutex;
  Utilities::MPI::CollectiveMutex::ScopedLock lock(mutex, comm);
  unguarded(comm);
}



void
test2(MPI_Comm comm)
{
  // Check that we can use a mutex that is not static:
  Utilities::MPI::CollectiveMutex mutex;
  mutex.lock(comm);
  Utilities::MPI::barrier(comm);
  mutex.unlock(comm);
  mutex.lock(comm);
  mutex.unlock(comm);
}


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(
    argc, argv, testing_max_num_threads());

  initlog();

  test(MPI_COMM_WORLD);
  test(MPI_COMM_WORLD);
  test(MPI_COMM_WORLD);

  test2(MPI_COMM_WORLD);
}
