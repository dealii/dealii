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

// Test FE_Nedelec<3>(k) for high orders (k >= 4, including k >= 5) on meshes
// with non-standard face and edge orientations:
//   1. Exact tangential continuity of all shared edge and quad shape functions
//      across all 8 combined face orientations for k = 1, ..., 7.
//   2. Exact reproduction of degree-k polynomial vector fields under
//      VectorTools::interpolate() on non-standard orientation meshes and on a
//      cube with rotated cells for k = 4, 5, 6 (which exercises both quad DoF
//      permutations and FE_PolyTensor::get_dof_sign_changes()).

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_orientation.h>

#include <deal.II/lac/vector.h>

#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>
#include <vector>

#include "../tests.h"

#include "../test_grids.h"


namespace
{
  // Generic vector field in [Q_k]^3 <= FE_Nedelec<3>(k) with nonzero edge and
  // face moments of all degrees up to k.
  class TensorProductField : public Function<3>
  {
  public:
    explicit TensorProductField(const unsigned int degree)
      : Function<3>(3)
      , degree(degree)
    {}

    double
    value(const Point<3> &p, const unsigned int component) const override
    {
      double result = 1.0;
      for (unsigned int d = 0; d < 3; ++d)
        result *= std::pow(0.3 + 0.1 * (component + d) + (0.7 - 0.2 * d) * p[d],
                           degree);
      return result;
    }

  private:
    const unsigned int degree;
  };



  void
  create_non_standard_mesh(
    Triangulation<3>                  &tria,
    const types::geometric_orientation combined_face_orientation)
  {
    const auto [face_orientation, face_rotation, face_flip] =
      dealii::internal::split_face_orientation(combined_face_orientation);

    GridGenerator::non_standard_orientation_mesh(
      tria, face_orientation, face_flip, face_rotation, false);
  }



  void
  create_rotated_cube(Triangulation<3> &tria)
  {
    Triangulation<3> cube;
    GridGenerator::subdivided_hyper_cube(cube, 2);
    auto [vertices, cells, subcell_data] =
      GridTools::get_coarse_mesh_description(cube);
    const auto   rots    = TestGrids::hypercube_rotations();
    unsigned int counter = 0;
    for (auto &cell : cells)
      TestGrids::rotate_cell(cell, rots[(7 * counter++ + 3) % rots.size()]);
    tria.create_triangulation(vertices, cells, SubCellData());
  }



  double
  compute_interpolation_error(const Triangulation<3> &tria,
                              const FE_Nedelec<3>    &fe,
                              const unsigned int      order)
  {
    DoFHandler<3> dof_handler(tria);
    dof_handler.distribute_dofs(fe);

    const MappingQ1<3>       mapping;
    const TensorProductField function(order);
    Vector<double>           interpolated(dof_handler.n_dofs());
    VectorTools::interpolate(mapping, dof_handler, function, interpolated);

    Vector<double> cellwise_error(tria.n_active_cells());
    VectorTools::integrate_difference(mapping,
                                      dof_handler,
                                      interpolated,
                                      function,
                                      cellwise_error,
                                      QGauss<3>(order + 2),
                                      VectorTools::L2_norm);
    return VectorTools::compute_global_error(tria,
                                             cellwise_error,
                                             VectorTools::L2_norm);
  }



  void
  test_shared_face_continuity(const unsigned int order)
  {
    const FE_Nedelec<3>              fe(order);
    const MappingQ1<3>               mapping;
    const QGauss<2>                  face_quad(order + 2);
    const FEValuesExtractors::Vector extractor(0);
    const unsigned int               expected_shared =
      4 * (order + 1) + 2 * order * (order + 1);

    for (types::geometric_orientation combined_orientation = 0;
         combined_orientation < 8;
         ++combined_orientation)
      {
        Triangulation<3> tria;
        create_non_standard_mesh(tria, combined_orientation);

        DoFHandler<3> dof_handler(tria);
        dof_handler.distribute_dofs(fe);

        auto cell0 = dof_handler.begin_active();
        auto cell1 = std::next(cell0);

        unsigned int shared_face_0 = numbers::invalid_unsigned_int;
        for (const unsigned int f : cell0->face_indices())
          if (cell0->neighbor_index(f) != -1)
            shared_face_0 = f;
        AssertThrow(shared_face_0 != numbers::invalid_unsigned_int,
                    ExcInternalError());

        FEFaceValues<3> fe_face_values_0(mapping,
                                         fe,
                                         face_quad,
                                         update_values |
                                           update_quadrature_points |
                                           update_normal_vectors);
        fe_face_values_0.reinit(cell0, shared_face_0);

        const auto &phys_pts = fe_face_values_0.get_quadrature_points();
        std::vector<Point<3>> unit_pts_1(phys_pts.size());
        for (unsigned int q = 0; q < phys_pts.size(); ++q)
          unit_pts_1[q] =
            mapping.transform_real_to_unit_cell(cell1, phys_pts[q]);

        const Quadrature<3> quad_1(unit_pts_1);
        FEValues<3>         fe_values_1(mapping, fe, quad_1, update_values);
        fe_values_1.reinit(cell1);

        std::vector<types::global_dof_index> dofs_0(fe.n_dofs_per_cell());
        std::vector<types::global_dof_index> dofs_1(fe.n_dofs_per_cell());
        cell0->get_dof_indices(dofs_0);
        cell1->get_dof_indices(dofs_1);

        std::map<types::global_dof_index, unsigned int> map_1;
        for (unsigned int i = 0; i < dofs_1.size(); ++i)
          map_1[dofs_1[i]] = i;

        unsigned int n_shared            = 0;
        double       max_shared_jump     = 0.0;
        double       max_nonshared_trace = 0.0;

        for (unsigned int i0 = 0; i0 < dofs_0.size(); ++i0)
          {
            const auto it = map_1.find(dofs_0[i0]);
            if (it != map_1.end())
              {
                ++n_shared;
                const unsigned int i1 = it->second;
                for (unsigned int q = 0; q < phys_pts.size(); ++q)
                  {
                    const Tensor<1, 3> diff =
                      fe_face_values_0[extractor].value(i0, q) -
                      fe_values_1[extractor].value(i1, q);
                    const double tang_jump =
                      cross_product_3d(fe_face_values_0.normal_vector(q), diff)
                        .norm();
                    AssertThrow(std::isfinite(tang_jump), ExcInternalError());
                    max_shared_jump = std::max(max_shared_jump, tang_jump);
                  }
              }
            else
              {
                for (unsigned int q = 0; q < phys_pts.size(); ++q)
                  {
                    const double tang_trace =
                      cross_product_3d(fe_face_values_0.normal_vector(q),
                                       fe_face_values_0[extractor].value(i0, q))
                        .norm();
                    AssertThrow(std::isfinite(tang_trace), ExcInternalError());
                    max_nonshared_trace =
                      std::max(max_nonshared_trace, tang_trace);
                  }
              }
          }

        std::map<types::global_dof_index, unsigned int> map_0;
        for (unsigned int i = 0; i < dofs_0.size(); ++i)
          map_0[dofs_0[i]] = i;
        for (unsigned int i1 = 0; i1 < dofs_1.size(); ++i1)
          if (map_0.find(dofs_1[i1]) == map_0.end())
            for (unsigned int q = 0; q < phys_pts.size(); ++q)
              {
                const double tang_trace =
                  cross_product_3d(fe_face_values_0.normal_vector(q),
                                   fe_values_1[extractor].value(i1, q))
                    .norm();
                AssertThrow(std::isfinite(tang_trace), ExcInternalError());
                max_nonshared_trace = std::max(max_nonshared_trace, tang_trace);
              }

        AssertThrow(n_shared == expected_shared,
                    ExcMessage("Unexpected number of shared DoFs."));
        AssertThrow(max_shared_jump < 1e-11,
                    ExcMessage("Shared shape function tangential jump " +
                               std::to_string(max_shared_jump) + " for k = " +
                               std::to_string(order) + ", orientation = " +
                               std::to_string(combined_orientation)));
        AssertThrow(max_nonshared_trace < 1e-11,
                    ExcMessage("Non-shared shape function tangential trace " +
                               std::to_string(max_nonshared_trace)));
      }

    deallog << "FE_Nedelec<3>(" << order
            << ") shared face continuity: 8 orientations OK (shared_dofs = "
            << expected_shared << ")" << std::endl;
  }



  void
  test_interpolation_orientations(const unsigned int order)
  {
    const FE_Nedelec<3> fe(order);

    for (types::geometric_orientation combined_orientation = 0;
         combined_orientation < 8;
         ++combined_orientation)
      {
        Triangulation<3> tria;
        create_non_standard_mesh(tria, combined_orientation);
        const double err = compute_interpolation_error(tria, fe, order);
        AssertThrow(err < 1e-10,
                    ExcMessage("Non-standard mesh interpolation error " +
                               std::to_string(err) + " for k = " +
                               std::to_string(order) + ", orientation = " +
                               std::to_string(combined_orientation)));
      }

    {
      Triangulation<3> tria;
      create_rotated_cube(tria);
      const double err = compute_interpolation_error(tria, fe, order);
      AssertThrow(err < 1e-10,
                  ExcMessage("Rotated cube interpolation error " +
                             std::to_string(err) +
                             " for k = " + std::to_string(order)));
    }

    deallog << "FE_Nedelec<3>(" << order
            << ") interpolation (8 orientations + rotated cube): OK"
            << std::endl;
  }
} // namespace


int
main()
{
  initlog();

  for (const unsigned int order : {1u, 2u, 3u, 4u, 5u, 6u, 7u})
    test_shared_face_continuity(order);

  // Check exact interpolation reproduction for k = 4 on all 8 face
  // orientations and a rotated cube (which also catches the quad DoF offset
  // bug in FE_PolyTensor::get_dof_sign_changes() that first appears at k = 4).
  test_interpolation_orientations(4);

  // Check exact interpolation reproduction for k = 5 and k = 6 on
  // representative non-standard orientations exercising both quad DoF swaps
  // and sign flips.
  for (const unsigned int order : {5u, 6u})
    {
      const FE_Nedelec<3> fe(order);
      for (const types::geometric_orientation combined_orientation :
           {types::geometric_orientation(2), types::geometric_orientation(5)})
        {
          Triangulation<3> tria;
          create_non_standard_mesh(tria, combined_orientation);
          const double err = compute_interpolation_error(tria, fe, order);
          AssertThrow(err < 1e-10,
                      ExcMessage("Non-standard mesh interpolation error " +
                                 std::to_string(err) + " for k = " +
                                 std::to_string(order) + ", orientation = " +
                                 std::to_string(combined_orientation)));
        }
      deallog << "FE_Nedelec<3>(" << order
              << ") interpolation (orientations 2, 5): OK" << std::endl;
    }
}
