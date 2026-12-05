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

// This function also implicitly tests face_refinement_choice()
template <int dim>
void
test_child_cell_on_face(const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string() << std::endl;
  for (const RefinementChoice<dim> &cell_refinement :
       reference_cell.refinement_choices())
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
            const auto present_face_refinement =
              reference_cell.face_refinement_choice(cell_refinement,
                                                    face_no,
                                                    orientation);

            auto print = [&](const RefinementChoice<dim - 1> &face_refinement) {
              for (unsigned int subface_no = 0;
                   subface_no < face_reference_cell.n_children(face_refinement);
                   ++subface_no)
                deallog << " "
                        << reference_cell.child_cell_on_face(face_no,
                                                             subface_no,
                                                             orientation,
                                                             cell_refinement,
                                                             face_refinement);
            };

            // present_face_refinement is only the minimum refinement: check
            // more refined faces as well.
            if constexpr (dim == 2)
              {
                if (present_face_refinement == RefinementChoices::None<1>)
                  {
                    print(present_face_refinement);
                    for (const auto &face_refinement :
                         face_reference_cell.refinement_choices())
                      print(face_refinement);
                  }
                else
                  print(present_face_refinement);
              }
            if constexpr (dim == 3)
              {
                if (present_face_refinement == RefinementChoices::None<2>)
                  {
                    print(present_face_refinement);
                    for (const auto &face_refinement :
                         face_reference_cell.refinement_choices())
                      print(face_refinement);
                  }
                else if (present_face_refinement ==
                           RefinementChoices::CutX<2> ||
                         present_face_refinement == RefinementChoices::CutY<2>)
                  {
                    print(present_face_refinement);
                    print(RefinementChoices::Isotropic<2>);
                  }
                else if (present_face_refinement ==
                         RefinementChoices::Isotropic<2>)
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
test_min_cell_refinement_choice_for_face_refinement(
  const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string() << std::endl;
  for (const unsigned int &face_no : reference_cell.face_indices())
    {
      const auto face_reference_cell =
        reference_cell.face_reference_cell(face_no);
      for (const RefinementChoice<dim - 1> &face_refinement_choice :
           face_reference_cell.refinement_choices())
        {
          deallog << face_no << "-" << int(face_refinement_choice) << ":";
          for (types::geometric_orientation orientation = 0;
               orientation < reference_cell.n_face_orientations(face_no);
               ++orientation)
            deallog << "  "
                    << int(reference_cell
                             .min_cell_refinement_choice_for_face_refinement(
                               face_refinement_choice, face_no, orientation));
          deallog << std::endl;
        }
    }
  deallog << std::endl;
}

template <int dim>
void
test_min_cell_refinement_choice_for_line_refinement(
  const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string();
  for (const unsigned int line_no : reference_cell.line_indices())
    deallog << "  "
            << int(
                 reference_cell.min_cell_refinement_choice_for_line_refinement(
                   line_no));
  deallog << std::endl;
}

template <int dim>
void
test_line_refinement_choice(const ReferenceCell<dim> &reference_cell)
{
  deallog << reference_cell.to_string() << std::endl;
  for (const RefinementChoice<dim> &cell_refinement :
       reference_cell.refinement_choices())
    {
      deallog << "refinement " << int(cell_refinement) << ":";
      for (const unsigned int line_no : reference_cell.line_indices())
        deallog << "  "
                << int(reference_cell.line_refinement_choice(cell_refinement,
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

  deallog << "min_cell_refinement_choice_for_face_refinement" << std::endl;
  test_min_cell_refinement_choice_for_face_refinement(
    ReferenceCells::Quadrilateral);
  test_min_cell_refinement_choice_for_face_refinement(
    ReferenceCells::Hexahedron);

  deallog << "line_refinement_choice" << std::endl;
  test_line_refinement_choice(ReferenceCells::Line);
  test_line_refinement_choice(ReferenceCells::Quadrilateral);
  test_line_refinement_choice(ReferenceCells::Hexahedron);

  deallog << "min_cell_refinement_choice_for_line_refinement" << std::endl;
  test_min_cell_refinement_choice_for_line_refinement(ReferenceCells::Line);
  test_min_cell_refinement_choice_for_line_refinement(
    ReferenceCells::Quadrilateral);
  test_min_cell_refinement_choice_for_line_refinement(
    ReferenceCells::Hexahedron);

  deallog << "OK" << std::endl;
}
