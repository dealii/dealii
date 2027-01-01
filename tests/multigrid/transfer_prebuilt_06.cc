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


// Check MGTransferPrebuilt for H(curl) and H(div) conforming elements on
// meshes with non-standard orientations. FEValues changes the sign of some
// shape functions of these elements depending on the orientation of lines and
// faces, and the prolongation has to take this into account.
//
// Interpolate a polynomial that is contained in the finite element space to
// levels 0 and 1. Prolongating the former has to give the latter. Print the
// number of meshes for which this is the case.

#include <deal.II/base/function.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_raviart_thomas.h>
#include <deal.II/fe/fe_system.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/vector.h>

#include <deal.II/multigrid/mg_transfer.h>

#include <deal.II/numerics/vector_tools.h>

#include "../tests.h"


// A constant (degree 0) or linear (degree 1) function.
template <int dim>
class Polynomial : public Function<dim>
{
public:
  Polynomial(const unsigned int n_components, const unsigned int degree)
    : Function<dim>(n_components)
    , degree(degree)
  {}

  double
  value(const Point<dim> &p, const unsigned int component) const override
  {
    double value = 1. + component;
    for (unsigned int d = 0; d < dim; ++d)
      value += degree * std::sin(1. + component + 3. * d) * p[d];
    return value;
  }

private:
  const unsigned int degree;
};



// Two unit squares, the second one rotated by 90 degrees. The reference normals
// of their common face point in opposite directions.
void
make_grid(Triangulation<2> &tria, const unsigned int /*variant*/)
{
  const std::vector<Point<2>> vertices = {
    {0., 0.}, {1., 0.}, {2., 0.}, {0., 1.}, {1., 1.}, {2., 1.}};
  std::vector<CellData<2>> cells(2);
  cells[0].vertices = {0, 1, 3, 4};
  cells[1].vertices = {2, 5, 1, 4};
  tria.create_triangulation(vertices, cells, SubCellData());
}



void
make_grid(Triangulation<3> &tria, const unsigned int variant)
{
  GridGenerator::non_standard_orientation_mesh(
    tria, variant & 1, variant & 2, variant & 4, variant & 8);
}



template <int dim>
void
check(const FiniteElement<dim> &fe, const unsigned int degree)
{
  // compute the prolongation matrices only once, not in every copy of fe
  fe.get_prolongation_matrix(0);

  const unsigned int n_variants = (dim == 2 ? 1 : 16);
  unsigned int       n_correct  = 0;
  for (unsigned int variant = 0; variant < n_variants; ++variant)
    {
      Triangulation<dim> tria(
        Triangulation<dim>::limit_level_difference_at_vertices);
      make_grid(tria, variant);
      tria.refine_global(1);

      DoFHandler<dim> dof_handler(tria);
      dof_handler.distribute_dofs(fe);
      dof_handler.distribute_mg_dofs();

      const Polynomial<dim> function(fe.n_components(), degree);
      Vector<double>        coarse(dof_handler.n_dofs(0));
      Vector<double>        fine(dof_handler.n_dofs(1));
      Vector<double>        prolongated(dof_handler.n_dofs(1));
      VectorTools::interpolate(dof_handler, function, coarse, {}, 0);
      VectorTools::interpolate(dof_handler, function, fine, {}, 1);

      MGTransferPrebuilt<Vector<double>> transfer;
      transfer.build(dof_handler);
      transfer.prolongate(1, prolongated, coarse);

      prolongated -= fine;
      if (prolongated.linfty_norm() < 1e-10)
        ++n_correct;
    }
  deallog << fe.get_name() << ": correct on " << n_correct << " of "
          << n_variants << " meshes" << std::endl;
}



int
main()
{
  initlog();

  check(FE_Nedelec<2>(0), 0);
  check(FE_Nedelec<2>(1), 1);
  check(FE_RaviartThomas<2>(0), 0);
  check(FE_RaviartThomas<2>(1), 1);
  check(FESystem<2>(FE_RaviartThomas<2>(1), 1, FE_Q<2>(1), 1), 1);

  check(FE_Nedelec<3>(0), 0);
  check(FE_Nedelec<3>(1), 1);
  check(FE_RaviartThomas<3>(0), 0);
  check(FE_RaviartThomas<3>(1), 1);
  check(FESystem<3>(FE_Nedelec<3>(1), 1, FE_Q<3>(1), 1), 1);
}
