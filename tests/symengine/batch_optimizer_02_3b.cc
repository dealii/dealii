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


// Check that the wrapper for symengine numbers can be integrated into the
// tensor class and works as expected.
// This test is the same as symengine_wrapper_03.cc, except that we invoke the
// batch optimizer  before symbolic evaluation takes place.
//
// Here we invoke the LLVM optimizer before symbolic evaluation takes place,
// as well as all additional symbolic optimizations.

#include "../tests.h"

#include "sd_common_tests/batch_optimizer_02.h"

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

  // Show the difference between a SymEngine "value" and
  // an evaluated, floating point number
  // deallog << std::setprecision(3);

  const enum SD::OptimizerType     opt_method = SD::OptimizerType::llvm;
  const enum SD::OptimizationFlags opt_flags =
    SD::OptimizationFlags::optimize_all;

  const int dim    = 2;
  const int n_runs = 1000;
  run_tests<dim, opt_method, opt_flags>(n_runs);
}
