// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2025 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------


#include <deal.II/base/polynomial.h>
#include <deal.II/base/qprojector.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_accessor.h>

#include <deal.II/fe/fe.h>
#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_nedelec.templates.h>
#include <deal.II/fe/fe_nothing.h>
#include <deal.II/fe/fe_tools.h>
#include <deal.II/fe/mapping.h>

#include <deal.II/matrix_free/shape_info.templates.h>

#include <array>
#include <memory>
#include <sstream>


DEAL_II_NAMESPACE_OPEN


// ---------------- polynomial class for FE_NedelecNodal ---------------

namespace
{
  // Return a vector of "dofs per object" where the components of the returned
  // vector refer to:
  // 0 = vertex
  // 1 = edge
  // 2 = face (which is a cell in 2d)
  // 3 = cell.
  std::vector<unsigned int>
  get_nedelec_dpo_vector(const unsigned int dim, const unsigned int degree)
  {
    std::vector<unsigned int> dpo(dim + 1);
    dpo[0]                               = 0;
    dpo[1]                               = degree + 1;
    unsigned int dofs_per_face_component = degree + 1;
    for (unsigned int d = 2; d < dim; ++d)
      dofs_per_face_component *= degree;
    dpo[dim - 1] = (dim - 1) * dofs_per_face_component;
    dpo[dim]     = dim * degree * dofs_per_face_component;

    return dpo;
  }

} // namespace



// --------------------- actual implementation of element --------------------

template <int dim>
FE_NedelecNodal<dim>::FE_NedelecNodal(const unsigned int degree)
  : FE_PolyTensor<dim>(
      PolynomialsVectorAnisotropic<dim>(degree,
                                        degree + 1,
                                        get_lexicographic_numbering(degree)),
      FiniteElementData<dim>(get_nedelec_dpo_vector(dim, degree),
                             dim,
                             degree + 1,
                             FiniteElementData<dim>::Hcurl),
      std::vector<bool>(
        PolynomialsVectorAnisotropic<dim>::n_polynomials(degree, degree + 1),
        true),
      std::vector<ComponentMask>(
        PolynomialsVectorAnisotropic<dim>::n_polynomials(degree, degree + 1),
        ComponentMask(dim, true)))
{
  Assert(dim >= 2, ExcImpossibleInDim(dim));

  const std::vector<unsigned int> &renumber =
    get_lexicographic_numbering(degree);
  this->mapping_kind = {mapping_nedelec};
  this->generalized_support_points =
    PolynomialsVectorAnisotropic<dim>(degree, degree + 1, renumber)
      .get_polynomial_support_points();

  AssertDimension(this->generalized_support_points.size(),
                  this->n_dofs_per_cell());

  // Nodal edge DoFs are ordered monotonically along each edge at symmetric
  // Gauss-Lobatto points (or the midpoint for degree = 0), so reversing an
  // edge reverses the DoF ordering along that edge. The accompanying sign flip
  // of the edge tangent is handled in FE_PolyTensor::get_dof_sign_changes().
  for (unsigned int i = 0; i < this->n_dofs_per_line(); ++i)
    this->adjust_line_dof_index_for_line_orientation_table[i] =
      static_cast<int>(this->n_dofs_per_line() - 1) - static_cast<int>(2 * i);

  // Initialize the 3d face (quad) DoF permutation and sign-change tables.
  initialize_quad_dof_index_permutation_and_sign_change();
}



template <int dim>
void
FE_NedelecNodal<dim>::initialize_quad_dof_index_permutation_and_sign_change()
{
  // Only three-dimensional Nedelec elements share quad (face) DoFs between
  // neighboring cells.
  if constexpr (dim != 3)
    return;
  else
    {
      const unsigned int k = this->tensor_degree() - 1;

      // The lowest-order Nedelec element (k = 0) has no quad DoFs.
      if (k == 0)
        return;

      AssertDimension(this->n_unique_faces(), 1);
      const unsigned int face_no   = 0;
      const unsigned int half_dofs = k * (k + 1);
      AssertDimension(2 * half_dofs, this->n_dofs_per_quad(face_no));

      // On every 3d face with standard local coordinates (u, v) in [0, 1]^2,
      // FE_NedelecNodal<3>(k) orders its 2*k*(k+1) quad DoFs in two blocks of
      // size half_dofs = k*(k+1):
      //   - Block U (index_u = b*(k+1) + a, for a in [0, k], b in [0, k-1]):
      //       point evaluation of E . e_u at (u_a, v_{b+1})
      //   - Block V (index_v = half_dofs + a*k + b):
      //       point evaluation of E . e_v at (u_{b+1}, v_a)
      // where u_0 < ... < u_k are the symmetric (k+1)-point Gauss-Lobatto nodes
      // and u_1, ..., u_k (indices 1..k of the (k+2)-point Gauss-Lobatto rule)
      // are the symmetric interior transverse nodes.
      //
      // Under each combined_orientation in 0..7, the local face coordinates
      // (u, v) map to global face coordinates (u', v'):
      //   0: (u, v)     -> (u, v)
      //   1: (u, v)     -> (v, u)
      //   2: (u, v)     -> (v, 1-u)
      //   3: (u, v)     -> (u, 1-v)
      //   4: (u, v)     -> (1-u, 1-v)
      //   5: (u, v)     -> (1-v, 1-u)
      //   6: (u, v)     -> (1-v, u)
      //   7: (u, v)     -> (1-u, v)
      // Reflecting u -> 1-u reverses indices along u and flips the tangent
      // vector e_u (sign change on Block U); reflecting v -> 1-v reverses
      // indices along v and flips e_v (sign change on Block V); transposing
      // (u, v) -> (v, u) swaps Block U and Block V.
      struct QuadOrientationAction
      {
        bool swap;
        bool flip_u;
        bool flip_v;
      };

      constexpr std::array<QuadOrientationAction, 8> actions = {{
        {false, false, false}, // 0
        {true, false, false},  // 1
        {true, true, false},   // 2
        {false, false, true},  // 3
        {false, true, true},   // 4
        {true, true, true},    // 5
        {true, false, true},   // 6
        {false, true, false},  // 7
      }};

      AssertDimension(this->reference_cell().n_face_orientations(face_no),
                      actions.size());

      for (types::geometric_orientation combined_orientation = 0;
           combined_orientation <
           this->reference_cell().n_face_orientations(face_no);
           ++combined_orientation)
        {
          const auto &[swap, flip_u, flip_v] = actions[combined_orientation];

          for (unsigned int a = 0; a <= k; ++a)
            for (unsigned int b = 0; b < k; ++b)
              {
                const unsigned int index_u = b * (k + 1) + a;
                const unsigned int index_v = half_dofs + a * k + b;

                const unsigned int a_u = flip_u ? (k - a) : a;
                const unsigned int b_u = flip_v ? (k - 1 - b) : b;
                const unsigned int target_u =
                  swap ? (half_dofs + a_u * k + b_u) : (b_u * (k + 1) + a_u);

                const unsigned int a_v = flip_v ? (k - a) : a;
                const unsigned int b_v = flip_u ? (k - 1 - b) : b;
                const unsigned int target_v =
                  swap ? (b_v * (k + 1) + a_v) : (half_dofs + a_v * k + b_v);

                this->adjust_quad_dof_index_for_face_orientation_table[face_no](
                  index_u, combined_orientation) =
                  static_cast<int>(target_u) - static_cast<int>(index_u);
                this->adjust_quad_dof_index_for_face_orientation_table[face_no](
                  index_v, combined_orientation) =
                  static_cast<int>(target_v) - static_cast<int>(index_v);

                this->adjust_quad_dof_sign_for_face_orientation_table[face_no](
                  index_u, combined_orientation) = flip_u;
                this->adjust_quad_dof_sign_for_face_orientation_table[face_no](
                  index_v, combined_orientation) = flip_v;
              }
        }
    }
}



template <int dim>
unsigned int
FE_NedelecNodal<dim>::face_to_cell_index(
  const unsigned int                 face_dof_index,
  const unsigned int                 face,
  const types::geometric_orientation combined_orientation) const
{
  const auto reference_cell = this->reference_cell();
  AssertIndexRange(face_dof_index, this->n_dofs_per_face(face));
  AssertIndexRange(face, reference_cell.n_faces());
  AssertIndexRange(combined_orientation,
                   reference_cell.n_face_orientations(face));

  // FE_NedelecNodal has no vertex DoFs; face DoFs are ordered as line DoFs
  // followed (in 3d) by quad DoFs.
  AssertDimension(this->n_dofs_per_vertex(), 0);

  if (face_dof_index < this->get_first_face_quad_index(face))
    {
      const unsigned int index =
        face_dof_index - this->get_first_face_line_index(face);
      const unsigned int n_dofs_per_line   = this->n_dofs_per_line();
      const unsigned int face_line         = index / n_dofs_per_line;
      const unsigned int dof_index_on_line = index % n_dofs_per_line;

      if constexpr (dim == 2)
        {
          const unsigned int adjusted_dof_index_on_line =
            (combined_orientation == numbers::default_geometric_orientation) ?
              dof_index_on_line :
              (n_dofs_per_line - 1 - dof_index_on_line);
          return this->get_first_line_index() + face * n_dofs_per_line +
                 adjusted_dof_index_on_line;
        }
      else if constexpr (dim == 3)
        {
          const unsigned int cell_line =
            reference_cell.face_to_cell_lines(face,
                                              face_line,
                                              combined_orientation);
          const ReferenceCell face_ref =
            reference_cell.face_reference_cell(face);
          const unsigned int face_v0 =
            face_ref.line_to_cell_vertices(face_line, 0);
          const unsigned int face_v1 =
            face_ref.line_to_cell_vertices(face_line, 1);
          const unsigned int mapped_v0 =
            reference_cell.face_to_cell_vertices(face,
                                                 face_v0,
                                                 combined_orientation);
          const unsigned int mapped_v1 =
            reference_cell.face_to_cell_vertices(face,
                                                 face_v1,
                                                 combined_orientation);
          const unsigned int cell_line_v0 =
            reference_cell.line_to_cell_vertices(cell_line, 0);
          const unsigned int cell_line_v1 =
            reference_cell.line_to_cell_vertices(cell_line, 1);

          unsigned int adjusted_dof_index_on_line = dof_index_on_line;
          if (mapped_v0 == cell_line_v1 && mapped_v1 == cell_line_v0)
            adjusted_dof_index_on_line =
              n_dofs_per_line - 1 - dof_index_on_line;
          else
            Assert(mapped_v0 == cell_line_v0 && mapped_v1 == cell_line_v1,
                   ExcInternalError());

          return this->get_first_line_index() + cell_line * n_dofs_per_line +
                 adjusted_dof_index_on_line;
        }
      else
        {
          DEAL_II_ASSERT_UNREACHABLE();
          return numbers::invalid_unsigned_int;
        }
    }
  else
    {
      Assert(dim == 3, ExcInternalError());
      const unsigned int face_quad_index =
        face_dof_index - this->get_first_face_quad_index(face);
      // DoFCellAccessor maps cell_quad_index -> face_quad_index via
      // adjust_quad_dof_index_for_face_orientation(..., combined_orientation),
      // so face_to_cell_index applies the inverse orientation permutation.
      constexpr std::array<types::geometric_orientation, 8>
        inverse_orientation = {{0, 1, 6, 3, 4, 5, 2, 7}};
      const types::geometric_orientation inv_orient =
        inverse_orientation[combined_orientation];
      const unsigned int cell_quad_index =
        this->adjust_quad_dof_index_for_face_orientation(face_quad_index,
                                                         face,
                                                         inv_orient);
      return this->get_first_quad_index(face) + cell_quad_index;
    }
}



template <int dim>
std::string
FE_NedelecNodal<dim>::get_name() const
{
  /*Note, that the FETools::get_fe_by_name function depends on the particular
   format of the string this function returns. So, they have to be kept in
   sync.*/

  // Note, that this->degree is the maximal polynomial degree and is thus one
  // higher than the argument given to the constructor.
  return "FE_NedelecNodal<" + std::to_string(dim) + ">(" +
         std::to_string(this->degree - 1) + ")";
}


template <int dim>
std::unique_ptr<FiniteElement<dim, dim>>
FE_NedelecNodal<dim>::clone() const
{
  return std::make_unique<FE_NedelecNodal<dim>>(*this);
}

template <int dim>
void
FE_NedelecNodal<dim>::convert_generalized_support_point_values_to_dof_values(
  const std::vector<Vector<double>> &support_point_values,
  std::vector<double>               &nodal_values) const
{
  Assert(support_point_values.size() == this->generalized_support_points.size(),
         ExcDimensionMismatch(support_point_values.size(),
                              this->generalized_support_points.size()));
  Assert(nodal_values.size() == this->n_dofs_per_cell(),
         ExcDimensionMismatch(nodal_values.size(), this->n_dofs_per_cell()));
  Assert(support_point_values[0].size() == this->n_components(),
         ExcDimensionMismatch(support_point_values[0].size(),
                              this->n_components()));

  // First do interpolation on lines. The component evaluated there depends
  // on the face direction and orientation.
  unsigned int base = 0;
  for (unsigned int l = 0; l < GeometryInfo<dim>::lines_per_cell;
       ++l, base += this->n_dofs_per_line())
    {
      for (unsigned int i = 0; i < this->n_dofs_per_line(); ++i)
        {
          nodal_values[base + i] =
            support_point_values[base + i](l < 8 ? ((l % 4) / 2) ^ 1 : 2);
        }
    }

  if (dim == 3)
    {
      // On every 3d face f with unit normal direction n, the standard right-
      // handed face coordinates (u, v) correspond to components (n+1)%3 and
      // (n+2)%3, with Block U followed by Block V.
      for (unsigned int f = 0; f < GeometryInfo<dim>::faces_per_cell; ++f)
        {
          const unsigned int normal =
            GeometryInfo<dim>::unit_normal_direction[f];
          const unsigned int u_comp    = (normal + 1) % dim;
          const unsigned int v_comp    = (normal + 2) % dim;
          const unsigned int half_dofs = this->n_dofs_per_quad(f) / 2;

          for (unsigned int i = 0; i < half_dofs; ++i)
            nodal_values[base + i] = support_point_values[base + i](u_comp);
          base += half_dofs;

          for (unsigned int i = 0; i < half_dofs; ++i)
            nodal_values[base + i] = support_point_values[base + i](v_comp);
          base += half_dofs;
        }
    }
  // The remaining points form dim chunks, one for each component.
  const unsigned int istep = (this->n_dofs_per_cell() - base) / dim;
  Assert((this->n_dofs_per_cell() - base) % dim == 0, ExcInternalError());

  int f = 0;
  while (base < this->n_dofs_per_cell())
    {
      for (unsigned int i = 0; i < istep; ++i)
        {
          nodal_values[base + i] = support_point_values[base + i](f);
        }
      base += istep;
      ++f;
    }
  Assert(base == this->n_dofs_per_cell(), ExcInternalError());
}



template <int dim>
std::vector<unsigned int>
FE_NedelecNodal<dim>::get_lexicographic_numbering(
  const unsigned int degree) const
{
  const unsigned int n_dofs_edges =
    (dim == 2) ? 4 * (degree + 1) : 12 * (degree + 1);
  const unsigned int n_dofs_faces_3D = 2 * 6 * (degree * (degree + 1));
  const unsigned     n_dofs_per_component_face = degree * (degree + 1);
  const unsigned int n_dofs_D_1 =
    (dim == 2) ? n_dofs_edges : n_dofs_edges + n_dofs_faces_3D;
  std::vector<unsigned int> lexicographic_renumbering(
    (dim == 2) ? 2 * (degree + 1) * (degree + 2) :
                 3 * (degree + 1) * (degree + 2) * (degree + 2));
  unsigned int ind_lex_numbering = 0;

  // Component 1
  for (unsigned int i = 2 * (degree + 1); i < 3 * (degree + 1); ++i)
    lexicographic_renumbering[ind_lex_numbering++] = i;
  const unsigned int n_dofs_before =
    n_dofs_edges + ((dim == 3) ? 8 * n_dofs_per_component_face : 0);
  for (unsigned int i = n_dofs_before;
       i < n_dofs_before + n_dofs_per_component_face;
       ++i)
    lexicographic_renumbering[ind_lex_numbering++] = i;
  for (unsigned int i = 3 * (degree + 1); i < 4 * (degree + 1); ++i)
    lexicographic_renumbering[ind_lex_numbering++] = i;
  if (dim == 3)
    {
      // Faces 2 and 3 have standard local coordinates (u, v) = (z, x), so
      // x-component face DoFs form Block V (second half of each face) with
      // u = z running fastest (index i) and v = x outer (index j).
      for (unsigned int i = 0; i < degree; ++i)
        {
          for (unsigned int j = 0; j < degree + 1; ++j)
            lexicographic_renumbering[ind_lex_numbering++] =
              n_dofs_edges + 5 * n_dofs_per_component_face + j * degree + i;
          for (unsigned int j = 0; j < n_dofs_per_component_face; ++j)
            lexicographic_renumbering[ind_lex_numbering++] =
              n_dofs_D_1 + i * n_dofs_per_component_face + j;
          for (unsigned int j = 0; j < degree + 1; ++j)
            lexicographic_renumbering[ind_lex_numbering++] =
              n_dofs_edges + 7 * n_dofs_per_component_face + j * degree + i;
        }
      for (unsigned int i = 6 * (degree + 1); i < 7 * (degree + 1); ++i)
        lexicographic_renumbering[ind_lex_numbering++] = i;
      for (unsigned int i = n_dofs_edges + 10 * n_dofs_per_component_face;
           i < n_dofs_edges + 11 * n_dofs_per_component_face;
           ++i)
        lexicographic_renumbering[ind_lex_numbering++] = i;
      for (unsigned int i = 7 * (degree + 1); i < 8 * (degree + 1); ++i)
        lexicographic_renumbering[ind_lex_numbering++] = i;
    }

  // Component 2
  unsigned int n_dofs_faces_before =
    n_dofs_edges + ((dim == 3) ? 9 : 1) * n_dofs_per_component_face;
  for (unsigned int i = 0; i < degree + 1; ++i)
    {
      lexicographic_renumbering[ind_lex_numbering++] = i;
      for (unsigned int j = n_dofs_faces_before + i * degree;
           j < n_dofs_faces_before + (i + 1) * degree;
           ++j)
        {
          lexicographic_renumbering[ind_lex_numbering++] = j;
        }
      lexicographic_renumbering[ind_lex_numbering++] = (degree + 1) + i;
    }

  if (dim == 3)
    {
      for (unsigned int i = 0; i < n_dofs_per_component_face; ++i)
        {
          lexicographic_renumbering[ind_lex_numbering++] = n_dofs_edges + i;
          for (unsigned int j = 0; j < degree; j++)
            {
              lexicographic_renumbering[ind_lex_numbering++] =
                n_dofs_D_1 + n_dofs_per_component_face * degree + i * degree +
                j;
            }
          lexicographic_renumbering[ind_lex_numbering++] =
            n_dofs_edges + 2 * n_dofs_per_component_face + i;
        }
      unsigned int n_dofs_before = n_dofs_edges + 11 * degree * (degree + 1);
      for (unsigned int i = 0; i < degree + 1; i++)
        {
          lexicographic_renumbering[ind_lex_numbering++] = 4 * (degree + 1) + i;
          for (unsigned int j = 0; j < degree; j++)
            {
              lexicographic_renumbering[ind_lex_numbering++] =
                n_dofs_before + i * degree + j;
            }
          lexicographic_renumbering[ind_lex_numbering++] = 5 * (degree + 1) + i;
        }
    }
  // Component 3
  if (dim == 3)
    {
      // Faces 2 and 3 have standard local coordinates (u, v) = (z, x), so
      // z-component face DoFs form Block U (first half of each face) with
      // u = z running fastest (index i) and v = x outer (index j).
      for (unsigned int i = 0; i < degree + 1; i++)
        {
          lexicographic_renumbering[ind_lex_numbering++] = 8 * (degree + 1) + i;
          unsigned int n_dofs_before =
            n_dofs_edges + 4 * n_dofs_per_component_face;
          for (unsigned int j = 0; j < degree; j++)
            {
              lexicographic_renumbering[ind_lex_numbering++] =
                n_dofs_before + j * (degree + 1) + i;
            }
          lexicographic_renumbering[ind_lex_numbering++] = 9 * (degree + 1) + i;
          for (unsigned int j = 0; j < degree; ++j)
            {
              lexicographic_renumbering[ind_lex_numbering++] =
                n_dofs_edges + n_dofs_per_component_face + i * degree + j;
              n_dofs_before = n_dofs_D_1 +
                              2 * degree * n_dofs_per_component_face +
                              i * degree * degree + j * degree;
              for (unsigned int k = 0; k < degree; k++)
                {
                  lexicographic_renumbering[ind_lex_numbering++] =
                    n_dofs_before + k;
                }
              lexicographic_renumbering[ind_lex_numbering++] =
                n_dofs_edges + 3 * n_dofs_per_component_face + i * degree + j;
            }
          lexicographic_renumbering[ind_lex_numbering++] =
            10 * (degree + 1) + i;
          for (unsigned int j = 0; j < degree; j++)
            {
              lexicographic_renumbering[ind_lex_numbering++] =
                n_dofs_edges + 6 * n_dofs_per_component_face +
                j * (degree + 1) + i;
            }
          lexicographic_renumbering[ind_lex_numbering++] =
            11 * (degree + 1) + i;
        }
    }
  return lexicographic_renumbering;
}


template <int dim>
FiniteElementDomination::Domination
FE_NedelecNodal<dim>::compare_for_domination(const FiniteElement<dim> &fe_other,
                                             const unsigned int codim) const
{
  Assert(codim <= dim, ExcImpossibleInDim(dim));
  (void)codim;

  // vertex/line/face/cell domination
  // --------------------------------
  if (const FE_NedelecNodal<dim> *fe_nedelec_nodal_other =
        dynamic_cast<const FE_NedelecNodal<dim> *>(&fe_other))
    {
      if (this->degree < fe_nedelec_nodal_other->degree)
        return FiniteElementDomination::this_element_dominates;
      else if (this->degree == fe_nedelec_nodal_other->degree)
        return FiniteElementDomination::either_element_can_dominate;
      else
        return FiniteElementDomination::other_element_dominates;
    }
  else if (const FE_Nothing<dim> *fe_nothing =
             dynamic_cast<const FE_Nothing<dim> *>(&fe_other))
    {
      if (fe_nothing->is_dominating())
        return FiniteElementDomination::other_element_dominates;
      else
        // the FE_Nothing has no degrees of freedom and it is typically used
        // in a context where we don't require any continuity along the
        // interface
        return FiniteElementDomination::no_requirements;
    }

  DEAL_II_NOT_IMPLEMENTED();
  return FiniteElementDomination::neither_element_dominates;
}


// explicit instantiations
#include "fe/fe_nedelec_nodal.inst"



DEAL_II_NAMESPACE_CLOSE
