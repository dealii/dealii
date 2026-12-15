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



// Check that Triangulation::execute_coarsening_and_refinement() reports
// cells whose children are distorted when the triangulation was created
// with check_for_distorted_cells set to true.
//
// A manifold attached to one boundary face (in 2d a line, in 3d a quad and
// its four lines) places the new vertices on that face far outside the
// cell, so that the children are inverted. Before the fix in #20037, the
// check after refinement was never run, and no exception was thrown.

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/manifold.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>

#include "../tests.h"



template <int dim>
class MyManifold : public FlatManifold<dim>
{
public:
  virtual std::unique_ptr<Manifold<dim>>
  clone() const override
  {
    return std::make_unique<MyManifold<dim>>();
  }

  virtual Point<dim>
  get_new_point_on_line(
    const typename Triangulation<dim>::line_iterator &line) const override
  {
    // Place the new point well beyond the opposite side of the unit
    // square, rather than at the midpoint of the line.
    Point<dim> p = (line->vertex(0) + line->vertex(1)) / 2;
    p[1] += 2.;
    return p;
  }

  virtual Point<dim>
  get_new_point_on_quad(
    const typename Triangulation<dim>::quad_iterator &quad) const override
  {
    // In 3d, move the new point in the middle of the face in the same way.
    Point<dim> p = quad->center();
    p[1] += 2.;
    return p;
  }
};



template <int dim>
void
check()
{
  Triangulation<dim> tria(Triangulation<dim>::none, true);
  GridGenerator::hyper_cube(tria);

  // Attach the manifold to the face at y = 0 of the unit square or cube,
  // and in 3d also to the lines bounding that face.
  for (const unsigned int f : tria.begin_active()->face_indices())
    if (std::abs(tria.begin_active()->face(f)->center()[1]) < 1e-12)
      tria.begin_active()->face(f)->set_all_manifold_ids(99);

  MyManifold<dim> manifold;
  tria.set_manifold(99, manifold);

  try
    {
      tria.refine_global(1);
      deallog << "No distorted cells found" << std::endl;
    }
  catch (typename Triangulation<dim>::DistortedCellList &dcv)
    {
      deallog << "Found " << dcv.distorted_cells.size()
              << " cell(s) with distorted children" << std::endl;
      Assert(dcv.distorted_cells.front() == tria.begin(0), ExcInternalError());
    }

  deallog << "Number of active cells: " << tria.n_active_cells() << std::endl;
}



int
main()
{
  initlog();

  deallog.push("2d");
  check<2>();
  deallog.pop();

  deallog.push("3d");
  check<3>();
  deallog.pop();
}
