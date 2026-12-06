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

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/refinement_choice.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>

#include "../tests.h"

// Verify the consistency of the conversions between RefinementCase,
// RefinementChoice, and IsotropicRefinementChoice inside a Triangulation.

void
print_future_refinement(const Triangulation<3>::active_cell_iterator &cell)
{
  deallog << "  refine_flag_set() = " << int(cell->refine_flag_set())
          << ", refine_choice() = " << int(cell->refine_choice())
          << ", future_refinement_choice() = "
          << cell->future_refinement_choice().to_string() << std::endl;
}

void
refine_and_print(Triangulation<3> &tria)
{
  const auto choice = tria.begin_active()->future_refinement_choice();
  tria.execute_coarsening_and_refinement();

  const auto parent = tria.begin(0);
  deallog << "  after refinement: refinement_case() = "
          << int(parent->refinement_case()) << ", refinement_choice() = "
          << parent->refinement_choice().to_string()
          << ", n_children() = " << parent->n_children() << std::endl;
  AssertThrow(parent->refinement_choice() == choice, ExcInternalError());
  AssertThrow(parent->refinement_case() ==
                RefinementCase<3>(static_cast<std::uint8_t>(
                  static_cast<IsotropicRefinementChoice>(choice))),
              ExcInternalError());
  for (const auto &face : parent->face_iterators())
    {
      AssertThrow(face->refinement_case() ==
                    RefinementCase<2>::isotropic_refinement,
                  ExcInternalError());
      AssertThrow(face->refinement_choice() == RefinementChoices::Isotropic<2>,
                  ExcInternalError());
    }
}

int
main()
{
  initlog();

  // No refinement
  {
    Triangulation<3> tria;
    GridGenerator::reference_cell(tria, ReferenceCells::Tetrahedron);
    deallog << "not flagged:" << std::endl;
    print_future_refinement(tria.begin_active());
  }

  // best choice
  {
    Triangulation<3> tria;
    GridGenerator::reference_cell(tria, ReferenceCells::Tetrahedron);
    tria.begin_active()->set_refine_flag();
    deallog << "set_refine_flag():" << std::endl;
    print_future_refinement(tria.begin_active());
    refine_and_print(tria);
  }

  // All IsotropicRefinementChoice values
  for (const auto choice : {IsotropicRefinementChoice::cut_tet_68,
                            IsotropicRefinementChoice::cut_tet_57,
                            IsotropicRefinementChoice::cut_tet_49})
    {
      Triangulation<3> tria;
      GridGenerator::reference_cell(tria, ReferenceCells::Tetrahedron);
      const auto cell = tria.begin_active();
      cell->set_refine_flag(RefinementCase<3>::isotropic_refinement);
      cell->set_refine_choice(static_cast<std::uint8_t>(choice));
      // set_refine_flag() should not alter that selection
      cell->set_refine_flag();
      deallog << "set_refine_choice(" << int(static_cast<std::uint8_t>(choice))
              << "):" << std::endl;
      print_future_refinement(cell);
      refine_and_print(tria);
    }
}
