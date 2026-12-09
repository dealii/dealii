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


// Check that element-wise access to LinearAlgebra::TpetraWrappers::Vector
// works correctly if it happens concurrently from multiple threads. Different
// threads write into different entries of the vector (locally owned entries,
// entries of a predetermined nonlocal buffer, or entries stored in the cache
// of nonlocal entries). Afterwards, multiple threads read from a ghosted
// vector through operator() const, through the reference object returned by
// the non-const operator(), and through extract_subvector_to().
//
// The locally owned index sets are strided, so that the Tpetra maps are not
// contiguous and the global-to-local index lookup uses a lookup table.

#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/parallel.h>

#include <deal.II/lac/trilinos_tpetra_vector.h>

#include <atomic>
#include <string>
#include <vector>

#include "../tests.h"


using VectorType =
  LinearAlgebra::TpetraWrappers::Vector<double, MemorySpace::Host>;

enum class WriteMode
{
  // Only write into locally owned entries.
  locally_owned,
  // Also write into entries owned by another process, using a vector with a
  // predetermined buffer for nonlocal entries.
  nonlocal_buffer,
  // Also write into entries owned by another process, using a vector without
  // a predetermined buffer, i.e. nonlocal entries are cached.
  nonlocal_cache
};



void
test(const WriteMode mode, const std::string &name)
{
  const MPI_Comm     comm    = MPI_COMM_WORLD;
  const unsigned int rank    = Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = Utilities::MPI::n_mpi_processes(comm);

  const types::global_dof_index n = 20000;

  // Strided ownership leads to non-contiguous Tpetra maps
  IndexSet owned(n);
  for (types::global_dof_index i = rank; i < n; i += n_ranks)
    owned.add_index(i);
  owned.compress();

  IndexSet relevant(n);
  relevant.add_range(0, n);

  const std::vector<types::global_dof_index> my_indices(owned.begin(),
                                                        owned.end());

  // Use a small grain size to create many tasks
  const unsigned int grain_size = 16;

  for (unsigned int round = 0; round < 5; ++round)
    {
      VectorType vector;
      if (mode == WriteMode::nonlocal_cache)
        vector.reinit(owned, comm);
      else
        vector.reinit(owned, relevant, comm, true);

      // Each process writes the value i into every locally owned entry i.
      // In addition, it adds 1 to entry i+1 (wrapping around at the end),
      // which is owned by another process if we write into nonlocal entries,
      // and to entry i itself otherwise. This way, each entry is written into
      // by only one thread. If there is only one process, entry i+1 is
      // locally owned, and could be written into by another thread at the
      // same time, therefore write into entry i in that case.
      const bool write_nonlocal =
        (mode != WriteMode::locally_owned) && (n_ranks > 1);

      parallel::apply_to_subranges(
        std::size_t(0),
        my_indices.size(),
        [&](const std::size_t begin, const std::size_t end) {
          for (std::size_t k = begin; k < end; ++k)
            {
              const types::global_dof_index i = my_indices[k];

              vector.add(std::vector<types::global_dof_index>{i},
                         std::vector<double>{static_cast<double>(i)});

              if (write_nonlocal)
                vector((i + 1) % n) += 1.0;
              else
                vector(i) += 1.0;
            }
        },
        grain_size);
      vector.compress(VectorOperation::add);

      // Every entry i should now have the value i+1. Import into a ghosted
      // vector and check all entries concurrently.
      VectorType ghosted(owned, relevant, comm, false);
      ghosted = vector;

      const VectorType &const_ghosted = ghosted;

      std::atomic<unsigned int> n_errors{0};
      parallel::apply_to_subranges(
        types::global_dof_index(0),
        n,
        [&](const types::global_dof_index begin,
            const types::global_dof_index end) {
          std::vector<types::global_dof_index> indices;
          for (types::global_dof_index i = begin; i < end; ++i)
            {
              const double expected = static_cast<double>(i) + 1.;

              if (const_ghosted(i) != expected)
                ++n_errors;

              if (static_cast<double>(ghosted(i)) != expected)
                ++n_errors;

              indices.push_back(i);
            }

          std::vector<double> values(indices.size());
          const_ghosted.extract_subvector_to(make_array_view(indices),
                                             make_array_view(values));
          for (unsigned int k = 0; k < indices.size(); ++k)
            if (values[k] != static_cast<double>(indices[k]) + 1.)
              ++n_errors;
        },
        grain_size);

      AssertThrow(n_errors == 0,
                  ExcMessage("Found " + std::to_string(n_errors.load()) +
                             " wrong entries in round " +
                             std::to_string(round) + "."));
    }

  deallog << name << ": OK" << std::endl;
}



int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_init(argc,
                                            argv,
                                            testing_max_num_threads());

  MPILogInitAll log;

  test(WriteMode::locally_owned, "locally owned");
  test(WriteMode::nonlocal_buffer, "nonlocal buffer");
  test(WriteMode::nonlocal_cache, "nonlocal cache");

  return 0;
}
