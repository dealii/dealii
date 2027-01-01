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


// Test FETools::face_to_cell_index() for hexahedra on all faces and for all
// orientations: the support point of the cell DoF has to be the one of the face
// DoF, mapped to the cell with the vertices of the rotated face.

#include <deal.II/fe/fe_q.h>

#include <deal.II/grid/reference_cell.h>

#include "../tests.h"

int
main()
{
  initlog();

  const auto reference_cell = ReferenceCells::Hexahedron;

  for (unsigned int degree = 1; degree <= 5; ++degree)
    {
      const FE_Q<3> fe(degree);
      deallog << fe.get_name() << std::endl;

      for (const unsigned int face_no : reference_cell.face_indices())
        for (types::geometric_orientation combined_orientation = 0;
             combined_orientation < reference_cell.n_face_orientations(face_no);
             ++combined_orientation)
          {
            const auto face_reference_cell =
              reference_cell.face_reference_cell(face_no);

            unsigned int n_errors = 0;
            for (unsigned int i = 0; i < fe.n_dofs_per_face(face_no); ++i)
              {
                Point<3> p;
                for (const unsigned int v :
                     face_reference_cell.vertex_indices())
                  p +=
                    face_reference_cell.d_linear_shape_function(
                      fe.unit_face_support_point(i, face_no), v) *
                    reference_cell.vertex(reference_cell.face_to_cell_vertices(
                      face_no, v, combined_orientation));

                const unsigned int cell_index =
                  fe.face_to_cell_index(i, face_no, combined_orientation);
                if (p.distance(fe.unit_support_point(cell_index)) > 1e-10)
                  ++n_errors;
              }

            deallog << "face " << face_no << ", orientation "
                    << int(combined_orientation) << ": " << n_errors
                    << " errors" << std::endl;
          }
    }
}
