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


// Check that FEFieldFunction rejects a point inside the bounding square
// of the cached triangle but outside the triangle itself.

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_simplex_p.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/vector.h>

#include <deal.II/numerics/fe_field_function.h>
#include <deal.II/numerics/vector_tools_common.h>

#include "../tests.h"


int
main()
{
  initlog();

  Triangulation<2> tria;
  GridGenerator::reference_cell(tria, ReferenceCells::Triangle);

  DoFHandler<2> dof_handler(tria);
  dof_handler.distribute_dofs(FE_SimplexP<2>(1));

  const Vector<double>                data(dof_handler.n_dofs());
  const Functions::FEFieldFunction<2> field(dof_handler, data);

  // Evaluate an interior point first to cache the cell.
  AssertThrow(field.value(Point<2>(0.25, 0.25)) == 0., ExcInternalError());

  try
    {
      field.value(Point<2>(0.75, 0.75));
    }
  catch (const VectorTools::ExcPointNotAvailableHere &)
    {
      deallog << "OK" << std::endl;
      return 0;
    }

  AssertThrow(false, ExcMessage("Accepted a point outside the triangle."));
}
