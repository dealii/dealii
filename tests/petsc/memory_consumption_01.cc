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



// Check that PETScWrappers::SparseMatrix::memory_consumption() accounts for
// the entries the matrix stores. Before #18668, the function added the
// 'memory' field of PETSc's MatInfo, which PETSc no longer fills in, so it
// returned only sizeof(*this) however many entries the matrix held.

#include <deal.II/lac/petsc_sparse_matrix.h>

#include "../tests.h"



int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  initlog();

  // A tridiagonal matrix with 28 nonzero entries.
  const unsigned int          n = 10;
  PETScWrappers::SparseMatrix m(n, n, 3);
  for (unsigned int i = 0; i < n; ++i)
    for (unsigned int j = (i > 0 ? i - 1 : 0); j <= std::min(i + 1, n - 1); ++j)
      m.set(i, j, 1. + i + j);
  m.compress(VectorOperation::insert);

  deallog << "Nonzero entries: " << m.n_nonzero_elements() << std::endl;

  // Storing the entries in compressed row form needs at least one scalar
  // and one index per entry, plus one index per row.
  const std::size_t lower_bound =
    m.n_nonzero_elements() * (sizeof(PetscScalar) + sizeof(PetscInt)) +
    m.m() * sizeof(PetscInt);

  deallog << "Memory consumption covers the stored entries: "
          << (m.memory_consumption() >= lower_bound ? "yes" : "no")
          << std::endl;
}
