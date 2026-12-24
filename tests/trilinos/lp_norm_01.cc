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



// check that TrilinosWrappers::MPI::Vector::lp_norm() returns the global norm
// for distributed vectors

#include <deal.II/base/index_set.h>
#include <deal.II/base/utilities.h>

#include <deal.II/lac/trilinos_vector.h>
#include <deal.II/lac/vector.h>

#include <cmath>

#include "../tests.h"


void
test()
{
  const unsigned int n           = 100;
  const unsigned int n_processes =
    Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD);
  const unsigned int rank =
    Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);

  IndexSet locally_owned(n);
  for (unsigned int i = rank; i < n; i += n_processes)
    locally_owned.add_index(i);

  Vector<double> reference(n);
  for (unsigned int i = 0; i < n; ++i)
    reference[i] = (i % 2 == 0 ? 1. : -1.) * static_cast<double>(i + 1);

  TrilinosWrappers::MPI::Vector v(locally_owned, MPI_COMM_WORLD);
  for (unsigned int i = 0; i < n; ++i)
    if (locally_owned.is_element(i))
      v(i) = reference[i];
  v.compress(VectorOperation::insert);

  for (const double p : {1., 2., 3., 4., 2.5})
    {
      const double expected = reference.lp_norm(p);
      const double actual   = v.lp_norm(p);
      AssertThrow(std::fabs(actual - expected) < 1e-12 * std::max(1., expected),
                  ExcMessage("Problem in lp_norm."));
    }

  deallog << "OK" << std::endl;
}



int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  initlog();
  test();
}
