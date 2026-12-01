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

// Check MATIS blocks with distinct ownership and overlapping active sets.

#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>

#include <deal.II/lac/block_sparsity_pattern.h>
#include <deal.II/lac/petsc_block_sparse_matrix.h>
#include <deal.II/lac/petsc_block_vector.h>

#include <vector>

#include "../tests.h"


int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm                   comm = MPI_COMM_WORLD;
  const unsigned int rank = Utilities::MPI::this_mpi_process(comm);
  if (rank == 0)
    initlog();

  IndexSet owned_two(2);
  owned_two.add_index(rank);
  IndexSet owned_four(4);
  owned_four.add_range(2 * rank, 2 * rank + 2);

  IndexSet active_rows_four(4);
  active_rows_four.add_range(rank, 2 * rank + 2);
  IndexSet active_columns_four(4);
  active_columns_four.add_range(2 * rank, rank + 3);

  const std::vector<IndexSet> owned_rows     = {owned_two, owned_four};
  const std::vector<IndexSet> owned_columns  = {owned_four, owned_two};
  const std::vector<IndexSet> active_rows    = {complete_index_set(2),
                                                active_rows_four};
  const std::vector<IndexSet> active_columns = {active_columns_four,
                                                complete_index_set(2)};

  // Both ranks contribute to one entry per block.
  const unsigned int                         row_indices[]    = {1, 1};
  const unsigned int                         column_indices[] = {2, 0};
  const std::vector<types::global_dof_index> row_sizes        = {2, 4};
  const std::vector<types::global_dof_index> column_sizes     = {4, 2};
  BlockDynamicSparsityPattern                sparsity(row_sizes, column_sizes);
  for (unsigned int r = 0; r < 2; ++r)
    for (unsigned int c = 0; c < 2; ++c)
      sparsity.block(r, c).add(row_indices[r], column_indices[c]);

  PETScWrappers::MPI::BlockSparseMatrix matrix;
  matrix.reinit(
    owned_rows, active_rows, owned_columns, active_columns, sparsity, comm);

  AssertThrow(matrix.locally_owned_range_indices() == owned_rows,
              ExcInternalError());
  AssertThrow(matrix.locally_owned_domain_indices() == owned_columns,
              ExcInternalError());
  for (unsigned int r = 0; r < 2; ++r)
    for (unsigned int c = 0; c < 2; ++c)
      {
        auto                &block = matrix.block(r, c);
        PetscBool            is_matis;
        const PetscErrorCode ierr =
          PetscObjectTypeCompare(reinterpret_cast<PetscObject>(
                                   block.petsc_matrix()),
                                 MATIS,
                                 &is_matis);
        AssertThrow(ierr == 0, ExcPETScError(ierr));
        AssertThrow(is_matis, ExcInternalError());
        block.add(row_indices[r],
                  column_indices[c],
                  (rank + 1) * (2 * r + c + 1));
      }
  matrix.compress(VectorOperation::add);

  PETScWrappers::MPI::BlockVector src(owned_columns, comm);
  PETScWrappers::MPI::BlockVector dst(owned_rows, comm);
  src.block(0) = 1.;
  src.block(1) = 2.;
  matrix.vmult(dst, src);

  // The two contributions sum to 3, 6, 9 and 12 in block order.
  const PetscScalar expected[] = {15., 33.};
  const auto       &result     = dst;
  for (unsigned int r = 0; r < 2; ++r)
    for (const auto i : owned_rows[r])
      AssertThrow(result.block(r)[i] ==
                    (i == row_indices[r] ? expected[r] : 0.),
                  ExcInternalError());

  if (rank == 0)
    deallog << "OK" << std::endl;
}
