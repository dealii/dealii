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

#include <deal.II/base/geometry_info.h>

#include <deal.II/grid/reference_cell.h>

#include "../tests.h"

// Test some less commonly used refinement functions (typically for anisotropic
// refinement)

// This function also implicitly tests face_refinement_case()
template <int dim>
void
test_child_cell_on_face(const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string() << std::endl;
  for (const RefinementCase<dim> &cell_refinement :
       reference_cell.refinement_cases())
    {
      deallog << "refinement " << int(cell_refinement) << std::endl;
      for (const unsigned int &face_no : reference_cell.face_indices())
        for (types::geometric_orientation orientation = 0;
             orientation < reference_cell.n_face_orientations(face_no);
             ++orientation)
          {
            const auto face_reference_cell =
              reference_cell.face_reference_cell(face_no);
            deallog << face_no << "-" << int(orientation) << ":";
            const auto [face_orientation, face_rotation, face_flip] =
              internal::split_face_orientation(orientation);
            const auto present_face_refinement =
              GeometryInfo<dim>::face_refinement_case(cell_refinement,
                                                      face_no,
                                                      face_orientation,
                                                      face_flip,
                                                      face_rotation);

            auto print = [&](const RefinementCase<dim - 1> &face_refinement) {
              for (unsigned int subface_no = 0;
                   subface_no < face_reference_cell.n_children(face_refinement);
                   ++subface_no)
                deallog
                  << " "
                  << GeometryInfo<dim>::child_cell_on_face(cell_refinement,
                                                           face_no,
                                                           subface_no,
                                                           face_orientation,
                                                           face_flip,
                                                           face_rotation,
                                                           face_refinement);
            };

            // present_face_refinement is only the minimum refinement: check
            // more refined faces as well.
            if constexpr (dim == 2)
              {
                if (present_face_refinement ==
                    RefinementPossibilities<1>::no_refinement)
                  {
                    print(RefinementPossibilities<1>::no_refinement);
                    for (const auto &face_refinement :
                         face_reference_cell.refinement_cases())
                      print(face_refinement);
                  }
                else
                  print(present_face_refinement);
              }
            if constexpr (dim == 3)
              {
                if (present_face_refinement ==
                    RefinementPossibilities<2>::no_refinement)
                  {
                    print(RefinementPossibilities<2>::no_refinement);
                    for (const auto &face_refinement :
                         face_reference_cell.refinement_cases())
                      print(face_refinement);
                  }
                else if (present_face_refinement ==
                           RefinementPossibilities<2>::cut_x ||
                         present_face_refinement ==
                           RefinementPossibilities<2>::cut_y)
                  {
                    print(present_face_refinement);
                    print(RefinementPossibilities<2>::cut_xy);
                  }
                else if (present_face_refinement ==
                         RefinementPossibilities<2>::cut_xy)
                  print(present_face_refinement);
                else
                  DEAL_II_NOT_IMPLEMENTED();
              }
            deallog << std::endl;
          }
    }
  deallog << std::endl;
}

template <int dim>
void
test_min_cell_refinement_case_for_face_refinement(
  const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string() << std::endl;
  for (const unsigned int &face_no : reference_cell.face_indices())
    {
      const auto face_reference_cell =
        reference_cell.face_reference_cell(face_no);
      for (const auto &face_refinement_case :
           face_reference_cell.refinement_cases())
        {
          deallog << face_no << "-" << int(face_refinement_case) << ":";
          for (types::geometric_orientation orientation = 0;
               orientation < reference_cell.n_face_orientations(face_no);
               ++orientation)
            {
              const auto [face_orientation, face_rotation, face_flip] =
                internal::split_face_orientation(orientation);
              deallog << "  "
                      << int(GeometryInfo<dim>::
                               min_cell_refinement_case_for_face_refinement(
                                 face_refinement_case,
                                 face_no,
                                 face_orientation,
                                 face_flip,
                                 face_rotation));
            }
          deallog << std::endl;
        }
    }
  deallog << std::endl;
}

template <int dim>
void
test_min_cell_refinement_case_for_line_refinement(
  const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string();
  for (const unsigned int line_no : reference_cell.line_indices())
    deallog
      << "  "
      << int(GeometryInfo<dim>::min_cell_refinement_case_for_line_refinement(
           line_no));
  deallog << std::endl;
}

template <int dim>
void
test_line_refinement_case(const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string() << std::endl;
  for (const RefinementCase<dim> &cell_refinement :
       reference_cell.refinement_cases())
    {
      deallog << "refinement " << int(cell_refinement) << ":";
      for (const unsigned int line_no : reference_cell.line_indices())
        deallog << "  "
                << int(GeometryInfo<dim>::line_refinement_case(cell_refinement,
                                                               line_no));
      deallog << std::endl;
    }
  deallog << std::endl;
}

int
main()
{
  initlog();

  deallog << "child_cell_on_face" << std::endl;
  test_child_cell_on_face(ReferenceCells::Quadrilateral);
  test_child_cell_on_face(ReferenceCells::Hexahedron);

  deallog << "min_cell_refinement_case_for_face_refinement" << std::endl;
  test_min_cell_refinement_case_for_face_refinement(
    ReferenceCells::Quadrilateral);
  test_min_cell_refinement_case_for_face_refinement(ReferenceCells::Hexahedron);

  deallog << "line_refinement_case" << std::endl;
  test_line_refinement_case(ReferenceCells::Line);
  test_line_refinement_case(ReferenceCells::Quadrilateral);
  test_line_refinement_case(ReferenceCells::Hexahedron);

  deallog << "min_cell_refinement_case_for_line_refinement" << std::endl;
  test_min_cell_refinement_case_for_line_refinement(ReferenceCells::Line);
  test_min_cell_refinement_case_for_line_refinement(
    ReferenceCells::Quadrilateral);
  test_min_cell_refinement_case_for_line_refinement(ReferenceCells::Hexahedron);

  deallog << "OK" << std::endl;
}
