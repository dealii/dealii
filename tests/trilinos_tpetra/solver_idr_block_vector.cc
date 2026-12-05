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

// Test SolverIDR with Tpetra block vectors. In particular, instantiate the
// solver's call to BlockVector::swap().

#include <deal.II/base/utilities.h>

#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_idr.h>
#include <deal.II/lac/trilinos_tpetra_block_vector.h>

#include "../tests.h"


struct BlockDiagonalOperator
{
  template <typename VectorType>
  void
  vmult(VectorType &dst, const VectorType &src) const
  {
    dst = src;
    for (unsigned int b = 0; b < dst.n_blocks(); ++b)
      dst.block(b) *= b + 2.;
  }
};


template <typename MemorySpace>
void
test()
{
  using VectorType =
    LinearAlgebra::TpetraWrappers::BlockVector<double, MemorySpace>;

  std::vector<IndexSet> partitioning;
  for (const unsigned int block_size : {5, 7})
    partitioning.push_back(
      Utilities::MPI::create_evenly_distributed_partitioning(MPI_COMM_WORLD,
                                                             block_size));

  VectorType exact_solution(partitioning, MPI_COMM_WORLD);
  exact_solution = 1.;
  VectorType                  rhs(partitioning, MPI_COMM_WORLD);
  const BlockDiagonalOperator matrix;
  matrix.vmult(rhs, exact_solution);

  for (const unsigned int s : {1, 2})
    {
      VectorType            solution(partitioning, MPI_COMM_WORLD);
      SolverControl         control(100, 1.e-12);
      SolverIDR<VectorType> solver(
        control, typename SolverIDR<VectorType>::AdditionalData(s));
      solver.solve(matrix, solution, rhs, PreconditionIdentity());

      VectorType residual(partitioning, MPI_COMM_WORLD);
      matrix.vmult(residual, solution);
      residual -= rhs;
      AssertThrow(residual.l2_norm() < 1.e-10, ExcInternalError());

      solution -= exact_solution;
      AssertThrow(solution.l2_norm() < 1.e-10, ExcInternalError());
    }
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
