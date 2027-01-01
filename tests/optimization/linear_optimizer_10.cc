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

// Solve min x_0+2x_1 subject to x_0>=1 and x_1>=2. The minimizer is (1,2).
// This test exercises the inequality-only CG path with a matrix-free
// inequality operator and its transpose.

#include <deal.II/lac/vector.h>

#include <deal.II/optimization/linear_optimizer.h>

#include <cmath>

#include "../tests.h"

namespace
{
  class MatrixFreeBounds : public EnableObserverPointer
  {
  public:
    unsigned int
    m() const
    {
      return 2;
    }

    unsigned int
    n() const
    {
      return 2;
    }

    void
    vmult(Vector<double> &dst, const Vector<double> &src) const
    {
      ++vmult_calls;
      dst = src;
    }

    void
    Tvmult(Vector<double> &dst, const Vector<double> &src) const
    {
      ++Tvmult_calls;
      dst = src;
    }

    void
    Tvmult_add(Vector<double> &dst, const Vector<double> &src) const
    {
      ++Tvmult_calls;
      dst += src;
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
    mutable unsigned int vmult_calls  = 0;
    mutable unsigned int Tvmult_calls = 0;
  };
} // namespace

int
main()
{
  initlog();

  using VectorType = Vector<double>;

  VectorType solution(2), objective(2), rhs(2);
  solution     = 2.;
  objective(0) = 1.;
  objective(1) = 2.;
  rhs(0)       = 1.;
  rhs(1)       = 2.;

  MatrixFreeBounds            bounds;
  LinearOptimizer<VectorType> solver;
  const auto iterations = solver.solve(solution, objective, bounds, rhs);

  AssertThrow(std::abs(solution(0) - 1.) < 1e-5 &&
                std::abs(solution(1) - 2.) < 1e-5,
              ExcInternalError());
  deallog << "Iterations: " << iterations << std::endl;
  deallog << "vmult calls: " << bounds.n_vmult_calls() << std::endl;
  deallog << "Tvmult calls: " << bounds.n_Tvmult_calls() << std::endl;
  deallog << "OK" << std::endl;
}
