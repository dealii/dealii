// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2024 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------


// Test ScalarFunctionFromFunctionObject with functions with and without
// time dependency (see functions_15.cc).

#include <deal.II/base/function.h>

#include "../tests.h"


template <int dim>
void
check1()
{
  const unsigned int n_components = 2;

  FunctionFromFunctionObjects<dim> object(
    [](const auto &p, const auto c) { return p.norm() * (c + 1); },
    n_components);

  for (unsigned int i = 0; i < 10; ++i)
    {
      Point<dim> p;
      for (unsigned int d = 0; d < dim; ++d)
        p[d] = i + d;

      for (unsigned int c = 0; c < n_components; ++c)
        AssertThrow(object.value(p, c) == (p.norm() * (c + 1)),
                    ExcInternalError());
    }

  deallog << "OK" << std::endl;
}


template <int dim>
void
check2()
{
  const unsigned int n_components = 2;

  FunctionFromFunctionObjects<dim> object(
    [](const auto t, const auto &p, const auto c) {
      return p.norm() * (c + 1) * t;
    },
    n_components);

  for (unsigned int i = 0; i < 10; ++i)
    {
      object.set_time(i);

      Point<dim> p;
      for (unsigned int d = 0; d < dim; ++d)
        p[d] = i + d;

      for (unsigned int c = 0; c < n_components; ++c)
        AssertThrow(object.value(p, c) ==
                      (p.norm() * (c + 1) * static_cast<double>(i)),
                    ExcInternalError());
    }

  deallog << "OK" << std::endl;
}


int
main()
{
  initlog();

  check1<1>();
  check1<2>();
  check1<3>();

  check2<1>();
  check2<2>();
  check2<3>();
}
