// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2021 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#include <deal.II/base/config.h>

#include <deal.II/base/polynomials_barycentric.h>
#include <deal.II/base/qprojector.h>
#include <deal.II/base/std_cxx26/inplace_vector.h>

#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_nothing.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p_bubbles.h>
#include <deal.II/fe/fe_tools.h>

#include <array>
#include <cmath>

DEAL_II_NAMESPACE_OPEN

namespace FE_P_BubblesImplementation
{
  /**
   * Return the parameter $a$ which places the two support points of the
   * degree three element on each line of a cell of dimension @p dim at the
   * barycentric coordinates $(1 - a, a)$ and $(a, 1 - a)$. In 1d these are
   * the Gauss-Lobatto points.
   *
   * The three support points on each triangle are at the barycentric
   * coordinates $(1 - 2b, b, b)$ and permutations thereof, where
   * $b = a(1 - a)$.
   */
  template <int dim>
  double
  cubic_line_parameter()
  {
    switch (dim)
      {
        case 1:
          return 0.5 - 0.5 / std::sqrt(5.0);
        case 2:
          return 0.5 - 0.5 * std::sqrt((4.0 * std::sqrt(7.0) - 7.0) / 21.0);
        case 3:
          return 0.5 - 0.5 * std::sqrt((std::sqrt(2.0) - 1.0) / 3.0);
        default:
          DEAL_II_NOT_IMPLEMENTED();
      }
    return 0.0;
  }



  /**
   * Return the barycentric coordinates of the support points in the interior of
   * a sub-simplex of dimension structdim (i.e., a vertex, line, triangle, or
   * tetrahedron) of a cell of dimension @p dim.
   *
   * Every support point has one barycentric coordinate which may differ from
   * the others: when there are several points they are ordered by which of
   * these coordinates it is, i.e., the k-th one is closest to the k-th vertex
   * of the sub-simplex.
   *
   * @note std::array<double, structdim + 1> is the same type used by
   * BarycentricPolynomial for barycentric points.
   *
   * @note The capacity of the returned value is hard-coded at 4 because that is
   * the maximum number of barycentric corodinates per sub-simplex at the
   * present time (i.e., the four vertices of a simplex). Future elements may
   * need to increase this value.
   */
  template <int structdim, int dim>
  std_cxx26::inplace_vector<std::array<double, structdim + 1>, 4>
  barycentric_support_points(const unsigned int degree)
  {
    static_assert(structdim <= dim);
    constexpr unsigned int n_vertices = structdim + 1;

    std_cxx26::inplace_vector<std::array<double, structdim + 1>, 4> result;
    const auto add_points = [&](const unsigned int n_points,
                                const double       nearest_coordinate) {
      for (unsigned int k = 0; k < n_points; ++k)
        {
          std::array<double, structdim + 1> point;
          // We should never divide by structdim when it is 0
          constexpr auto denominator =
            structdim == 0 ? std::numeric_limits<double>::signaling_NaN() :
                             double(structdim);
          for (unsigned int m = 0; m < n_vertices; ++m)
            point[m] = m == k ? nearest_coordinate :
                                (1.0 - nearest_coordinate) / denominator;
          result.push_back(point);
        }
    };

    // The degree zero element only has a support point at the centroid (i.e.,
    // no points on faces)
    if (degree == 0)
      {
        if constexpr (structdim == dim)
          add_points(1, 1.0 / n_vertices);
      }
    else if constexpr (structdim == 0)
      add_points(1, 1.0);
    else
      switch (degree)
        {
          case 1:
            break;
          case 2:
            add_points(1, 1.0 / n_vertices);
            break;
          case 3:
            if constexpr (structdim == 1)
              add_points(2, 1.0 - cubic_line_parameter<dim>());
            else if constexpr (structdim == 2)
              {
                const double a = cubic_line_parameter<dim>();
                add_points(3, 1.0 - 2.0 * a * (1.0 - a));
              }
            else
              add_points(4, 0.5);
            break;
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }

    return result;
  }



  template <int dim>
  std::vector<unsigned int>
  get_dpo_vector(const unsigned int degree)
  {
    Assert(dim > 0, ExcNotImplemented());
    std::vector<unsigned int> dpo(dim + 1);
    dpo[0] = barycentric_support_points<0, dim>(degree).size();
    if constexpr (dim > 0)
      dpo[1] = barycentric_support_points<1, dim>(degree).size();
    if constexpr (dim > 1)
      dpo[2] = barycentric_support_points<2, dim>(degree).size();
    if constexpr (dim > 2)
      dpo[3] = barycentric_support_points<3, dim>(degree).size();

    return dpo;
  }



  /**
   * Append support points from a subcell entity of dimension simplexdim for a
   * cell of dimension dim and object of dimension structdim. Like
   * unit_support_points(), structdim here must be dim or dim - 1 (for cells
   * and faces, respectively).
   *
   * @note This function is needed primarily because barycentric_support_points
   * also has a structdim template argument.
   */
  template <int simplexdim, int structdim, int dim>
  void
  append_support_points(
    const unsigned int                                degree,
    const std_cxx26::inplace_vector<unsigned int, 4> &vertex_indices,
    std::vector<Point<structdim>>                    &points)
  {
    static_assert(structdim == dim - 1 || structdim == dim);
    const auto reference_cell = ReferenceCells::get_simplex<structdim>();
    for (const auto &coordinates :
         barycentric_support_points<simplexdim, dim>(degree))
      {
        Point<structdim> point;
        for (unsigned int m = 0; m < vertex_indices.size(); ++m)
          point += coordinates[m] * reference_cell.vertex(vertex_indices[m]);
        points.push_back(point);
      }
  }



  /**
   * Return the support points on the reference simplex of dimension
   * @p structdim, which is either the reference cell (if @p structdim equals
   * @p dim) or its face (if @p structdim equals <tt>dim - 1</tt>). The
   * support points are ordered in the standard way: vertices, then lines, then
   * (in 3d) triangles, and finally the interior. By default, these are the
   * support points of the reference cell.
   */
  template <int structdim, int dim>
  std::vector<Point<structdim>>
  unit_support_points(const unsigned int degree)
  {
    static_assert(structdim == dim - 1 || structdim == dim);
    const auto reference_cell = ReferenceCells::get_simplex<structdim>();
    std::vector<Point<structdim>> points;

    for (const unsigned int v : reference_cell.vertex_indices())
      append_support_points<0, structdim, dim>(degree, {v}, points);

    if constexpr (structdim > 0)
      for (const unsigned int l : reference_cell.line_indices())
        append_support_points<1, structdim, dim>(
          degree,
          {reference_cell.line_to_cell_vertices(l, 0),
           reference_cell.line_to_cell_vertices(l, 1)},
          points);

    if constexpr (structdim == 3)
      for (const unsigned int f : reference_cell.face_indices())
        append_support_points<2, structdim, dim>(
          degree,
          {reference_cell.face_to_cell_vertices(
             f, 0, numbers::default_geometric_orientation),
           reference_cell.face_to_cell_vertices(
             f, 1, numbers::default_geometric_orientation),
           reference_cell.face_to_cell_vertices(
             f, 2, numbers::default_geometric_orientation)},
          points);

    if constexpr (structdim > 1)
      {
        std_cxx26::inplace_vector<unsigned int, 4> vertices;
        for (const unsigned int v : reference_cell.vertex_indices())
          vertices.push_back(v);
        append_support_points<structdim, structdim, dim>(degree,
                                                         vertices,
                                                         points);
      }

    return points;
  }



  template <int dim>
  BarycentricPolynomials<dim>
  get_basis(const unsigned int degree)
  {
    const auto       reference_cell = ReferenceCells::get_simplex<dim>();
    const Point<dim> centroid       = reference_cell.barycenter();

    auto M = [](const unsigned int d) {
      return BarycentricPolynomial<dim, double>::monomial(d);
    };

    switch (degree)
      {
        // we don't need to add bubbles to P0 or P1
        case 0:
        case 1:
          return BarycentricPolynomials<dim>::get_fe_p_basis(degree);
        case 2:
          {
            const auto fe_p =
              BarycentricPolynomials<dim>::get_fe_p_basis(degree);
            // no further work is needed in 1d
            if (dim == 1)
              return fe_p;

            // in 2d and 3d we add a centroid bubble function
            auto c_bubble = BarycentricPolynomial<dim>() + 1;
            for (const auto &vertex : reference_cell.vertex_indices())
              c_bubble = c_bubble * M(vertex);
            c_bubble = c_bubble / c_bubble.value(centroid);

            std::vector<BarycentricPolynomial<dim>> bubble_functions;
            if (dim == 2)
              {
                bubble_functions.push_back(c_bubble);
              }
            else if (dim == 3)
              {
                // need 'face bubble' functions in addition to the centroid.
                // Furthermore we need to subtract them off from the other
                // functions so that we end up with an interpolatory basis
                for (const auto &face_no : reference_cell.face_indices())
                  {
                    std::vector<unsigned int> vertices;
                    for (const auto face_vertex_no :
                         reference_cell.face_reference_cell(0).vertex_indices())
                      vertices.push_back(reference_cell.face_to_cell_vertices(
                        face_no,
                        face_vertex_no,
                        numbers::default_geometric_orientation));

                    Assert(vertices.size() == 3, ExcInternalError());
                    auto b =
                      27.0 * M(vertices[0]) * M(vertices[1]) * M(vertices[2]);
                    bubble_functions.push_back(b -
                                               b.value(centroid) * c_bubble);
                  }

                bubble_functions.push_back(c_bubble);
              }

            // Extract out the support points for the extra bubble (both
            // volume and face) functions:
            const std::vector<Point<dim>> support_points =
              unit_support_points<dim, dim>(degree);
            const std::vector<Point<dim>> bubble_support_points(
              support_points.begin() + fe_p.n(), support_points.end());
            Assert(bubble_support_points.size() == bubble_functions.size(),
                   ExcInternalError());
            const unsigned int n_bubbles = bubble_support_points.size();

            // Assemble the final basis:
            std::vector<BarycentricPolynomial<dim>> lump_polys;
            for (unsigned int i = 0; i < fe_p.n(); ++i)
              {
                BarycentricPolynomial<dim> p = fe_p[i];

                for (unsigned int j = 0; j < n_bubbles; ++j)
                  {
                    p = p -
                        p.value(bubble_support_points[j]) * bubble_functions[j];
                  }

                lump_polys.push_back(p);
              }

            for (auto &p : bubble_functions)
              lump_polys.push_back(std::move(p));

            return BarycentricPolynomials<dim>(lump_polys);
          }
        case 3:
          {
            // The support points on lines are not equispaced, so we cannot
            // start from FE_SimplexP(3). Instead, start with functions for
            // the vertices and lines which are zero at all other vertex and
            // line support points (i.e., the cubic Lagrange basis for these
            // support points on lines) and then add bubbles as in the degree
            // 2 case.
            const std::vector<Point<dim>> support_points =
              unit_support_points<dim, dim>(degree);
            const double a = cubic_line_parameter<dim>();
            const double b = a * (1.0 - a);

            std::vector<BarycentricPolynomial<dim>> lump_polys;
            for (const auto &vertex : reference_cell.vertex_indices())
              lump_polys.push_back(M(vertex) *
                                   (M(vertex) * M(vertex) - M(vertex) + b));
            for (const auto &line : reference_cell.line_indices())
              {
                const auto v0 = reference_cell.line_to_cell_vertices(line, 0);
                const auto v1 = reference_cell.line_to_cell_vertices(line, 1);
                // the first support point is closer to v0
                lump_polys.push_back(M(v0) * M(v1) *
                                     ((1.0 - a) * M(v0) - a * M(v1)));
                lump_polys.push_back(M(v0) * M(v1) *
                                     ((1.0 - a) * M(v1) - a * M(v0)));
              }
            for (unsigned int i = 0; i < lump_polys.size(); ++i)
              lump_polys[i] =
                lump_polys[i] / lump_polys[i].value(support_points[i]);

            const std::vector<Point<dim>> bubble_support_points(
              support_points.begin() + lump_polys.size(), support_points.end());

            std::vector<BarycentricPolynomial<dim>> bubble_functions;
            if (dim > 1)
              {
                auto c_bubble = BarycentricPolynomial<dim>() + 1;
                for (const auto &vertex : reference_cell.vertex_indices())
                  c_bubble = c_bubble * M(vertex);

                // In 3d, the cell bubble times linear functions, one for each
                // of the four interior support points (which come after the
                // twelve support points on faces):
                std::vector<BarycentricPolynomial<dim>> cell_functions;
                if (dim == 3)
                  for (const auto &vertex : reference_cell.vertex_indices())
                    {
                      const auto p = c_bubble * (6.0 * M(vertex) - 1.0);
                      cell_functions.push_back(
                        p / p.value(bubble_support_points[12 + vertex]));
                    }

                // A face bubble times linear functions, one for each of
                // the three support points on the face. In 3d, we need to
                // subtract off the cell functions so that we end up with an
                // interpolatory basis.
                const auto add_face_functions =
                  [&](const std::array<unsigned int, 3> &vertices) {
                    const auto t_bubble =
                      M(vertices[0]) * M(vertices[1]) * M(vertices[2]);
                    for (const unsigned int vertex : vertices)
                      {
                        auto p = t_bubble * (M(vertex) - b);
                        for (unsigned int j = 0; j < cell_functions.size(); ++j)
                          p = p - p.value(bubble_support_points[12 + j]) *
                                    cell_functions[j];
                        bubble_functions.push_back(
                          p /
                          p.value(
                            bubble_support_points[bubble_functions.size()]));
                      }
                  };

                if (dim == 2)
                  add_face_functions({{0, 1, 2}});
                else
                  for (const auto &face_no : reference_cell.face_indices())
                    add_face_functions(
                      {{reference_cell.face_to_cell_vertices(
                          face_no, 0, numbers::default_geometric_orientation),
                        reference_cell.face_to_cell_vertices(
                          face_no, 1, numbers::default_geometric_orientation),
                        reference_cell.face_to_cell_vertices(
                          face_no,
                          2,
                          numbers::default_geometric_orientation)}});

                for (auto &p : cell_functions)
                  bubble_functions.push_back(std::move(p));
              }
            Assert(bubble_support_points.size() == bubble_functions.size(),
                   ExcInternalError());

            // Assemble the final basis:
            for (auto &p : lump_polys)
              for (unsigned int j = 0; j < bubble_functions.size(); ++j)
                p = p - p.value(bubble_support_points[j]) * bubble_functions[j];

            for (auto &p : bubble_functions)
              lump_polys.push_back(std::move(p));

            return BarycentricPolynomials<dim>(lump_polys);
          }
        default:
          Assert(degree < 4, ExcNotImplemented());
      }

    Assert(degree < 4, ExcNotImplemented());
    // bogus return to placate compilers
    return BarycentricPolynomials<dim>::get_fe_p_basis(degree);
  }



  template <int dim>
  FiniteElementData<dim>
  get_fe_data(const unsigned int degree)
  {
    // It's not efficient, but delegate computation of the degree of the
    // finite element (which is different from the input argument) to the
    // basis.
    const auto polys = get_basis<dim>(degree);
    return FiniteElementData<dim>(get_dpo_vector<dim>(degree),
                                  ReferenceCells::get_simplex<dim>(),
                                  1, // n_components
                                  polys.degree(),
                                  FiniteElementData<dim>::H1);
  }
} // namespace FE_P_BubblesImplementation



template <int dim, int spacedim>
FE_SimplexP_Bubbles<dim, spacedim>::FE_SimplexP_Bubbles(
  const unsigned int degree)
  : FE_SimplexPoly<dim, spacedim>(
      FE_P_BubblesImplementation::get_basis<dim>(degree),
      FE_P_BubblesImplementation::get_fe_data<dim>(degree),
      false,
      FE_P_BubblesImplementation::unit_support_points<dim, dim>(degree),
      {FE_P_BubblesImplementation::unit_support_points<dim - 1, dim>(degree)},
      // Interface constraints are not yet implemented
      FullMatrix<double>())
  , approximation_degree(degree)
{
  // The DoFs on a line are in the reverse order if the line is reversed
  for (unsigned int i = 0; i < this->n_dofs_per_line(); ++i)
    this->adjust_line_dof_index_for_line_orientation_table[i] =
      this->n_dofs_per_line() - 1 - i - i;

  // The DoFs on a face are permuted in the same way as their support points.
  // Permute the barycentric coordinates of each support point and find the
  // DoF whose support point has these coordinates.
  if constexpr (dim == 3)
    {
      const unsigned int face_no = 0;
      const auto         face_reference_cell =
        this->reference_cell().face_reference_cell(face_no);
      const std::vector<Point<dim - 1>> &face_points =
        this->unit_face_support_points[face_no];
      const unsigned int first_face_dof =
        face_reference_cell.n_vertices() +
        face_reference_cell.n_lines() * this->n_dofs_per_line();

      // Get the barycentric coordinates of a face support point.
      const auto face_barycentric_coordinates = [&](const unsigned int i) {
        const Point<dim - 1> &p = face_points[first_face_dof + i];
        return std::array<double, 3>{{1.0 - p[0] - p[1], p[0], p[1]}};
      };

      for (unsigned int i = 0; i < this->n_dofs_per_quad(face_no); ++i)
        {
          // Identify dof indices by rotating (in barycentric coordinates) and
          // then finding the corresponding support point.
          const std::array<double, 3> coordinates =
            face_barycentric_coordinates(i);
          for (types::geometric_orientation orientation = 0;
               orientation <
               this->reference_cell().n_face_orientations(face_no);
               ++orientation)
            {
              const auto permuted_coordinates =
                face_reference_cell.permute_by_combined_orientation(
                  make_array_view(coordinates),
                  face_reference_cell.get_inverse_combined_orientation(
                    orientation));

              bool         found = false;
              unsigned int j     = 0;
              for (; j < this->n_dofs_per_quad(face_no); ++j)
                {
                  const std::array<double, 3> other =
                    face_barycentric_coordinates(j);
                  double distance = 0.0;
                  for (unsigned int m = 0; m < 3; ++m)
                    distance += std::abs(permuted_coordinates[m] - other[m]);
                  if (distance < 1e-12)
                    {
                      found = true;
                      break;
                    }
                }
              Assert(found, ExcInternalError());

              this->adjust_quad_dof_index_for_face_orientation_table[face_no](
                i, orientation) = static_cast<int>(j) - static_cast<int>(i);
            }
        }
    }

  // Sanity check: the shape functions should be a partition of unity.
  if constexpr (running_in_debug_mode())
    {
      Point<dim> test;
      for (unsigned int d = 0; d < dim; ++d)
        test[d] = 2.0;

      // The shape functions are large outside the cell, so scale the
      // tolerance by the size of the terms in the sum.
      double sum = 0.0, abs_sum = 0.0;
      for (unsigned int i = 0; i < this->n_dofs_per_cell(); ++i)
        {
          sum += this->shape_value(i, test);
          abs_sum += std::abs(this->shape_value(i, test));
        }
      Assert(std::abs(sum - 1.0) < 1e-12 * abs_sum, ExcInternalError());
    }
}



template <int dim, int spacedim>
std::string
FE_SimplexP_Bubbles<dim, spacedim>::get_name() const
{
  return "FE_SimplexP_Bubbles<" + Utilities::dim_string(dim, spacedim) + ">" +
         "(" + std::to_string(approximation_degree) + ")";
}



template <int dim, int spacedim>
std::unique_ptr<FiniteElement<dim, spacedim>>
FE_SimplexP_Bubbles<dim, spacedim>::clone() const
{
  return std::make_unique<FE_SimplexP_Bubbles<dim, spacedim>>(*this);
}

// explicit instantiations
#include "fe/fe_simplex_p_bubbles.inst"

DEAL_II_NAMESPACE_CLOSE
