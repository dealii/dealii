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


// Test DoFTools::make_periodicity_constraints() for two opposite faces in 3d
// with all relative orientations: the support points of the two DoFs in each
// constraint have to be the same up to a translation, for DoFs on vertices,
// on lines, and in the interior of the faces.

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/affine_constraints.h>

#include "../tests.h"

// Two cells that do not touch each other, the unit cube and its translate by 2
// in the given direction, whose vertices are numbered such that the outer faces
// have the given relative orientation.
void
make_grid(Triangulation<3>                  &tria,
          const unsigned int                 direction,
          const types::geometric_orientation orientation)
{
  const auto reference_cell = ReferenceCells::Hexahedron;

  std::vector<Point<3>> vertices;
  for (unsigned int c = 0; c < 2; ++c)
    for (const unsigned int v : reference_cell.vertex_indices())
      {
        const Point<3> unit = reference_cell.vertex(v);
        // rotate the axes: the last one becomes direction
        Point<3> p;
        for (unsigned int d = 0; d < 3; ++d)
          p[(direction + 1 + d) % 3] = unit[d];
        p[direction] += 2. * c;
        vertices.push_back(p);
      }

  std::vector<CellData<3>> cells(2);
  for (const unsigned int v : reference_cell.vertex_indices())
    cells[0].vertices[v] = v;
  for (unsigned int layer = 0; layer < 2; ++layer)
    {
      const std::array<unsigned int, 4> layer_vertices{
        {8 + 4 * layer, 9 + 4 * layer, 10 + 4 * layer, 11 + 4 * layer}};
      const auto permuted =
        ReferenceCells::Quadrilateral.permute_by_combined_orientation(
          make_array_view(layer_vertices), orientation);
      // an orientation that changes the handedness of the face needs the
      // layers of the cell to be exchanged
      const unsigned int l = (orientation % 2 == 0) ? layer : 1 - layer;
      for (unsigned int v = 0; v < 4; ++v)
        cells[1].vertices[4 * l + v] = permuted[v];
    }
  tria.create_triangulation(vertices, cells, SubCellData());

  for (const auto &face : tria.active_face_iterators())
    {
      if (std::abs(face->center()[direction]) < 1e-12)
        face->set_boundary_id(1);
      else if (std::abs(face->center()[direction] - 3.) < 1e-12)
        face->set_boundary_id(2);
    }
}



void
test(const FiniteElement<3> &fe)
{
  deallog << fe.get_name() << std::endl;
  for (unsigned int direction = 0; direction < 3; ++direction)
    for (types::geometric_orientation orientation = 0; orientation < 8;
         ++orientation)
      {
        Triangulation<3> tria;
        make_grid(tria, direction, orientation);

        DoFHandler<3> dof_handler(tria);
        dof_handler.distribute_dofs(fe);

        std::vector<
          GridTools::PeriodicFacePair<typename DoFHandler<3>::cell_iterator>>
          pairs;
        GridTools::collect_periodic_faces(dof_handler, 1, 2, direction, pairs);
        AssertDimension(pairs.size(), 1);

        AffineConstraints<double> constraints;
        DoFTools::make_periodicity_constraints<3, 3>(pairs, constraints);
        constraints.close();

        const auto support_points =
          DoFTools::map_dofs_to_support_points(MappingQ1<3>(), dof_handler);

        std::vector<unsigned int>            components(dof_handler.n_dofs());
        std::vector<types::global_dof_index> dof_indices(fe.n_dofs_per_cell());
        for (const auto &cell : dof_handler.active_cell_iterators())
          {
            cell->get_dof_indices(dof_indices);
            for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
              components[dof_indices[i]] =
                fe.system_to_component_index(i).first;
          }

        unsigned int n_errors = 0;
        for (const auto &line : constraints.get_lines())
          {
            AssertDimension(line.entries.size(), 1);
            const types::global_dof_index other = line.entries[0].first;

            Tensor<1, 3> difference =
              support_points.at(line.index) - support_points.at(other);
            difference[direction] = std::abs(difference[direction]) - 3.;
            if (difference.norm() > 1e-10 || line.entries[0].second != 1. ||
                components[line.index] != components[other])
              ++n_errors;
          }

        deallog << "direction " << direction << ", orientation "
                << int(pairs[0].orientation) << ": "
                << constraints.n_constraints() << " constraints, " << n_errors
                << " errors" << std::endl;
      }
}



int
main()
{
  initlog();

  test(FE_Q<3>(2));
  test(FE_Q<3>(3));
  test(FE_Q<3>(4));
  test(FESystem<3>(FE_Q<3>(3), 3));
}
