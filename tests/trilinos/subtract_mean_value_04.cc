// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2017 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------



// check VectorTools::subtract_mean_value() for Trilinos vectors

#include <deal.II/lac/read_write_vector.h>
#include <deal.II/lac/trilinos_epetra_vector.h>
#include <deal.II/lac/trilinos_parallel_block_vector.h>
#include <deal.II/lac/trilinos_vector.h>

#include <deal.II/numerics/vector_tools.h>

#include <vector>

#include "../tests.h"

// This test checks VectorTools::subtract_mean_value() with the deprecated
// LinearAlgebra::EpetraWrappers::Vector class, among others.
DEAL_II_TESTS_DISABLE_DEPRECATION_WARNINGS

template <class VectorType>
void
test(VectorType &v)
{
  // set some elements of the vector
  unsigned int my_id = Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
  for (unsigned int i = 5 * my_id; i < 5 * (my_id + 1); ++i)
    {
      v(i) = i;
    }
  v.compress(VectorOperation::insert);

  // then check the norm
  VectorTools::subtract_mean_value(v);
  AssertThrow(std::fabs(v.mean_value()) < 1e-10 * v.l2_norm(),
              ExcInternalError());

  deallog << "OK" << std::endl;
}

int
main(int argc, char *argv[])
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  mpi_initlog();

  unsigned int my_id = Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);

  try
    {
      IndexSet local_range(10);
      local_range.add_range(5 * my_id, 5 * (my_id + 1));
      {
        TrilinosWrappers::MPI::Vector v1(local_range, MPI_COMM_WORLD);
        test(v1);

#ifdef DEAL_II_TRILINOS_WITH_EPETRA
        LinearAlgebra::ReadWriteVector<double> v_tmp(local_range);
        LinearAlgebra::EpetraWrappers::Vector  v2(local_range, MPI_COMM_WORLD);
        v_tmp.import_elements(v1, VectorOperation::insert);
        v2.import_elements(v_tmp, VectorOperation::insert);
        VectorTools::subtract_mean_value(v2);
        AssertThrow(std::fabs(v2.mean_value()) < 1e-10 * v2.l2_norm(),
                    ExcInternalError());
#endif
        deallog << "OK" << std::endl;
      }
      {
        TrilinosWrappers::MPI::BlockVector v(std::vector<IndexSet>(1,
                                                                   local_range),
                                             MPI_COMM_WORLD);
        test(v);
      }
    }
  catch (const std::exception &exc)
    {
      deallog << std::endl
              << std::endl
              << "----------------------------------------------------"
              << std::endl;
      deallog << "Exception on processing: " << std::endl
              << exc.what() << std::endl
              << "Aborting!" << std::endl
              << "----------------------------------------------------"
              << std::endl;

      return 1;
    }
  catch (...)
    {
      deallog << std::endl
              << std::endl
              << "----------------------------------------------------"
              << std::endl;
      deallog << "Unknown exception!" << std::endl
              << "Aborting!" << std::endl
              << "----------------------------------------------------"
              << std::endl;
      return 1;
    };
}
