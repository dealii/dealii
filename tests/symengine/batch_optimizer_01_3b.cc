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


// Test that all of the low-level math operations function as expected
// and that their values and derivatives can be computed using the
// optimizer.
// For this test the optimizer is in mode "llvm", i.e. using optimisation
// via the LLVM JIT compiler.
// This test is based on function_verification_01.cc

#include "../tests.h"

#include "sd_common_tests/batch_optimizer_01.h"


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

  run_tests<opt_method, opt_flags>();

  deallog << "OK" << std::endl;
}
