// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2020 - 2024 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------


// Test ReferenceCell::operator==() and ReferenceCell::operator!=().
//
// When we have code such as
//   if (reference_cell == ReferenceCells::Quadrilateral)
// we are comparing a ReferenceCell<dim> object against a
// ReferenceCell<2> object. It makes sense to allow this, but
// if dim!=2, the comparison should return 'false' with no further
// thought -- i.e., the output should be *statically* determined
// simply based on the types, and that should happen at compile
// time. Check this by putting this sort of comparison into a
// static_assert that is evaluated at compile time, i.e., the
// result must be a constexpr.


#include <deal.II/base/geometry_info.h>

#include <deal.II/grid/reference_cell.h>

#include "../tests.h"


int
main()
{
  initlog();

  // Check operator==() with 1d and 2d objects
  static_assert((ReferenceCell<1>() == ReferenceCells::Quadrilateral) == false);
  // Same for 3d and 2d.
  static_assert((ReferenceCell<3>() == ReferenceCells::Quadrilateral) == false);

  // Now also check operator!=():
  static_assert((ReferenceCell<1>() != ReferenceCells::Quadrilateral) == true);
  static_assert((ReferenceCell<3>() != ReferenceCells::Quadrilateral) == true);

  deallog << "OK" << std::endl;
}
