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

// On four MPI processes, solve min sum_{i=0}^7 x_i subject to
// (0.9 I+0.1 1 1^T)x>=1. The unique minimizer has x_i=10/17. This test
// exercises the distributed PETSc inequality-only CG path with a globally
// coupled matrix-free operator and transpose action.

#include <deal.II/lac/petsc_vector.h>

#include <deal.II/optimization/linear_optimizer.h>

#include <cmath>

#include "../tests.h"

using VectorType = PETScWrappers::MPI::Vector;

namespace
{
  class MatrixFreeCoupledMatrix : public EnableObserverPointer
  {
  public:
    MatrixFreeCoupledMatrix(const MPI_Comm comm, const PetscInt size)
      : comm(comm)
      , size(size)
    {}

    PetscInt
    m() const
    {
      return size;
    }

    PetscInt
    n() const
    {
      return size;
    }

    void
    vmult(VectorType &dst, const VectorType &src) const
    {
      ++vmult_calls;
      apply(dst, src);
    }

    void
    Tvmult(VectorType &dst, const VectorType &src) const
    {
      ++Tvmult_calls;
      apply(dst, src);
    }

    void
    Tvmult_add(VectorType &dst, const VectorType &src) const
    {
      ++Tvmult_calls;
      VectorType tmp;
      tmp.reinit(dst);
      apply(tmp, src);
      dst += tmp;
      dst.compress(VectorOperation::add);
    }

    unsigned int
    n_vmult_calls() const
    {
      return vmult_calls;
    }

    unsigned int
    n_Tvmult_calls() const
    {
      return Tvmult_calls;
    }

  private:
    void
    apply(VectorType &dst, const VectorType &src) const
    {
      double local_sum = 0.;
      for (auto i = src.local_range().first; i < src.local_range().second; ++i)
        local_sum += src(i);
      const double global_sum = Utilities::MPI::sum(local_sum, comm);

      dst = 0.;
      for (auto i = dst.local_range().first; i < dst.local_range().second; ++i)
        dst(i) = 0.9 * src(i) + 0.1 * global_sum;
      dst.compress(VectorOperation::insert);
    }

    const MPI_Comm       comm;
    const PetscInt       size;
    mutable unsigned int vmult_calls  = 0;
    mutable unsigned int Tvmult_calls = 0;
  };
} // namespace

int
main(int argc, char **argv)
{
  initlog();
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

  const MPI_Comm comm  = MPI_COMM_WORLD;
  const PetscInt first = 2 * Utilities::MPI::this_mpi_process(comm);

  VectorType solution(comm, 8, 2);
  VectorType objective(comm, 8, 2);
  VectorType rhs(comm, 8, 2);
  solution  = 0.;
  objective = 1.;
  rhs       = 1.;
  solution.compress(VectorOperation::insert);
  objective.compress(VectorOperation::insert);
  rhs.compress(VectorOperation::insert);

  MatrixFreeCoupledMatrix     inequality_matrix(comm, 8);
  LinearOptimizer<VectorType> solver;
  const auto                  iterations =
    solver.solve(solution, objective, inequality_matrix, rhs);

  for (PetscInt index = first; index < first + 2; ++index)
    AssertThrow(std::abs(solution(index) - 10. / 17.) < 1e-5,
                ExcInternalError());
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "vmult calls: " << inequality_matrix.n_vmult_calls() << std::endl;
  deallog << "Tvmult calls: " << inequality_matrix.n_Tvmult_calls()
          << std::endl;
  deallog << "OK" << std::endl;
}
