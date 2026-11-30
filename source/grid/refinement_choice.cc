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

#include <deal.II/grid/refinement_choice.h>

DEAL_II_NAMESPACE_OPEN

template <int dim>
RefinementChoice<dim>::RefinementChoice(const IsotropicRefinementChoice choice)
  : kind(0)
{
  if constexpr (dim != 3)
    DEAL_II_NOT_IMPLEMENTED();
  else
    switch (choice)
      {
        case IsotropicRefinementChoice::isotropic_refinement:
          // We don't support this any more for tetrahedra - users must specify
          // exactly which isotropic refinement they want.
          Assert(choice != IsotropicRefinementChoice::isotropic_refinement,
                 ExcMessage("For RefinementChoice, always use one of the three "
                            "explicit cuts."));
          break;
        case IsotropicRefinementChoice::cut_tet_49:
          *this = RefinementChoices::Cut49<3>;
          break;
        case IsotropicRefinementChoice::cut_tet_57:
          *this = RefinementChoices::Cut57<3>;
          break;
        case IsotropicRefinementChoice::cut_tet_68:
          *this = RefinementChoices::Cut68<3>;
          break;
        default:
          DEAL_II_NOT_IMPLEMENTED();
      }
}



template <int dim>
RefinementChoice<dim>::
operator IsotropicRefinementChoice() const
{
  AssertDimension(dim, 3);
  if constexpr (dim == 3)
    {
      if (*this == RefinementChoices::Cut49<3>)
        return IsotropicRefinementChoice::cut_tet_49;
      if (*this == RefinementChoices::Cut57<3>)
        return IsotropicRefinementChoice::cut_tet_57;
      if (*this == RefinementChoices::Cut68<3>)
        return IsotropicRefinementChoice::cut_tet_68;
    }

  DEAL_II_NOT_IMPLEMENTED();
  return IsotropicRefinementChoice::cut_tet_68;
}



template <int dim>
RefinementChoice<dim>::RefinementChoice(
  const RefinementCase<dim> &refinement_case)
  : kind(0)
{
  // In 0d isotropic refinement has a special value, so explicitly check for it.
  // Otherwise kind exactly matches the bitpattern of refinement_case
  if (refinement_case == RefinementCase<dim>::isotropic_refinement)
    *this = RefinementChoices::Isotropic<dim>;
  else
    this->kind = static_cast<std::uint8_t>(refinement_case);
}



template <int dim>
RefinementCase<dim>
RefinementChoice<dim>::to_refinement_case() const
{
  Assert(!is_tetrahedral(), ExcNotImplemented());
  // Same thing as the relevant constructor
  if (*this == RefinementChoices::Isotropic<dim>)
    return RefinementCase<dim>::isotropic_refinement;
  else
    return RefinementCase<dim>(this->kind);
}



template <int dim>
std::string
RefinementChoice<dim>::to_string() const
{
  if (*this == RefinementChoices::None<dim>)
    return "None";
  if (*this == RefinementChoices::Isotropic<dim>)
    return "Isotropic";

  if constexpr (dim == 2)
    switch (this->kind)
      {
        case RefinementChoices::CutX<2>:
          return "CutX";
        case RefinementChoices::CutY<2>:
          return "CutY";
        default:
          DEAL_II_ASSERT_UNREACHABLE();
          return "";
      }
  else if constexpr (dim == 3)
    switch (this->kind)
      {
        case RefinementChoices::CutX<3>:
          return "CutX";
        case RefinementChoices::CutY<3>:
          return "CutY";
        case RefinementChoices::CutXY<3>:
          return "CutXY";
        case RefinementChoices::CutZ<3>:
          return "CutZ";
        case RefinementChoices::CutXZ<3>:
          return "CutXZ";
        case RefinementChoices::CutYZ<3>:
          return "CutYZ";
        case RefinementChoices::Cut49<3>:
          return "Cut49";
        case RefinementChoices::Cut57<3>:
          return "Cut57";
        case RefinementChoices::Cut68<3>:
          return "Cut68";
        default:
          DEAL_II_ASSERT_UNREACHABLE();
          return "";
      }

  DEAL_II_ASSERT_UNREACHABLE();
  return "";
}



template class RefinementChoice<0>;
template class RefinementChoice<1>;
template class RefinementChoice<2>;
template class RefinementChoice<3>;

DEAL_II_NAMESPACE_CLOSE
