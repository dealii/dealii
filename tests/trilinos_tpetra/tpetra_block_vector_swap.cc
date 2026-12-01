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

// Check that swapping Tpetra block vectors exchanges both values and layout.

#include <deal.II/base/utilities.h>

#include <deal.II/lac/trilinos_tpetra_block_vector.h>

#include <utility>

#include "../tests.h"


template <typename VectorType>
void
check_equal(const VectorType &actual, const VectorType &expected)
{
  AssertThrow(actual.get_block_indices() == expected.get_block_indices(),
              ExcInternalError());
  AssertThrow(actual.locally_owned_elements() ==
                expected.locally_owned_elements(),
              ExcInternalError());
  for (unsigned int b = 0; b < actual.n_blocks(); ++b)
    {
      AssertThrow(actual.block(b).locally_owned_elements() ==
                    expected.block(b).locally_owned_elements(),
                  ExcInternalError());
      AssertThrow(actual.block(b).has_ghost_elements() ==
                    expected.block(b).has_ghost_elements(),
                  ExcInternalError());
    }
  VectorType difference(actual);
  difference -= expected;
  AssertThrow(difference.l2_norm() == 0., ExcInternalError());
}


template <typename MemorySpace>
void
test()
{
  using VectorType =
    LinearAlgebra::TpetraWrappers::BlockVector<double, MemorySpace>;

  const auto partition = [](const unsigned int size) {
    return Utilities::MPI::create_evenly_distributed_partitioning(
      MPI_COMM_WORLD, size);
  };

  VectorType a({partition(5), partition(7)}, MPI_COMM_WORLD);
  VectorType b({partition(9)}, MPI_COMM_WORLD);
  a.block(0) = 1.;
  a.block(1) = 2.;
  b          = 3.;
  const VectorType original_a(a);
  const VectorType original_b(b);

  a.swap(b);
  check_equal(a, original_b);
  check_equal(b, original_a);

  // Generic code must find the overload through argument-dependent lookup,
  // rather than falling back to std::swap and copying the vectors.
  using std::swap;
  static_assert(noexcept(swap(a, b)));
  swap(a, b);
  check_equal(a, original_a);
  check_equal(b, original_b);

  LinearAlgebra::TpetraWrappers::swap(a, b);
  check_equal(a, original_b);
  check_equal(b, original_a);

  a.swap(a);
  check_equal(a, original_b);

  VectorType empty;
  b.swap(empty);
  AssertThrow(b.n_blocks() == 0 && b.size() == 0, ExcInternalError());
  check_equal(empty, original_a);
}


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  initlog();

  test<MemorySpace::Host>();
  test<MemorySpace::Default>();

  deallog << "OK" << std::endl;
}
