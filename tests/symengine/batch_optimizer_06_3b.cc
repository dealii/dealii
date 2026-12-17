// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2020 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------


// Check that serialization for the BatchOptimizer works as expected.
// In this test, we destroy the optimizer as well as all other expressions
// and symbols that were used in the creation of the optimizer.
//
// Here we invoke the LLVM optimizer before symbolic evaluation takes place,
// as well as all additional symbolic optimizations.

#include "../tests.h"

#include "sd_common_tests/batch_optimizer_06.h"

int
main()
{
  initlog();

  // LLVM's SLP vectorizer divides by zero in unused vector lanes, raising
  // spurious floating point exceptions. So switch them off for this test.
#if defined(DEBUG) && defined(DEAL_II_HAVE_FP_EXCEPTIONS)
  fedisableexcept(FE_DIVBYZERO | FE_INVALID);
#endif
  deallog << std::setprecision(10);

  const enum SD::OptimizerType     opt_method = SD::OptimizerType::llvm;
  const enum SD::OptimizationFlags opt_flags =
    SD::OptimizationFlags::optimize_all;

  const int dim = 2;
  run_tests<dim, opt_method, opt_flags>();
}
