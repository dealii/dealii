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

#include <deal.II/lac/vector.h>

#include <deal.II/sundials/arkode.h>

#if DEAL_II_SUNDIALS_VERSION_LT(7, 1, 0)
#  include <arkode/arkode_arkstep.h>
#endif

#include <cmath>

#include "../tests.h"

// Solve y' = 1 with equal minimum and maximum adaptive step sizes. Both the
// initial step size and the output period are below the minimum: on a restart,
// deal.II uses the previous output interval as the new initial step size. This
// checks that the minimum is applied both on initialization and on restarts.
// Powers of two make the expected number of steps independent of rounding and
// of the integration method.

void
run(const bool with_restart)
{
  using VectorType = Vector<double>;

  SUNDIALS::ARKode<VectorType>::AdditionalData data;
  data.initial_time      = 0.0;
  data.final_time        = 2.0;
  data.initial_step_size = 1.0 / 1024.0;
  data.minimum_step_size = 0.125;
  data.output_period     = 0.0625;

  SUNDIALS::ARKStepper<VectorType> stepper;
  SUNDIALS::ARKode<VectorType>     ode(stepper, data);

  stepper.explicit_function = [](double, const VectorType &, VectorType &ydot) {
    ydot[0] = 1.0;
  };

  ode.custom_setup = [&](void *arkode_mem) {
#if DEAL_II_SUNDIALS_VERSION_GTE(7, 1, 0)
    const int status = ARKodeSetMaxStep(arkode_mem, data.minimum_step_size);
#else
    const int status = ARKStepSetMaxStep(arkode_mem, data.minimum_step_size);
#endif
    AssertThrow(status == 0, ExcInternalError());
  };

  unsigned int n_restarts = 0;
  if (with_restart)
    ode.solver_should_restart = [&](const double t, VectorType &) {
      if (t >= 1.0 && n_restarts == 0)
        {
          ++n_restarts;
          return true;
        }
      return false;
    };

  VectorType y(1);
  const auto n_steps = ode.solve_ode(y);

  AssertThrow(n_restarts == (with_restart ? 1 : 0), ExcInternalError());
  AssertThrow(n_steps == 16, ExcInternalError());
  AssertThrow(std::abs(y[0] - data.final_time) < 1e-12, ExcInternalError());

  deallog << "Restarts: " << n_restarts << ", steps: " << n_steps << std::endl;
}


int
main()
{
  initlog();
  run(false);
  run(true);
}
