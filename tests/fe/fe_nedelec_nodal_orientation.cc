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

// Test FE_NedelecNodal<dim>(k) on 2d and 3d meshes with non-standard edge and
// face orientations:
//   1. 2d non-standard orientation mesh (reversed shared edges) for k = 0..4:
//      tangential continuity of all shared edge shape functions and exact
//      VectorTools::interpolate() reproduction.
//   2. 3d non-standard orientation mesh across all 8 combined face
//      orientations for k = 0..4: exact tangential continuity of all shared
//      edge and quad shape functions and zero trace of non-shared functions.
//   3. 3d rotated 2x2x2 cube (where faces 0..5 meet in arbitrary pairs and
//      orientations) for k = 0..3: exact tangential continuity across every
//      interior face and exact VectorTools::interpolate() reproduction.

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
#include <vector>

#include "../tests.h"

#include "../test_grids.h"


namespace
{
  template <int dim>
  class TensorProductField : public Function<dim>
  {
  public:
    explicit TensorProductField(const unsigned int degree)
      : Function<dim>(dim)
      , degree(degree)
    {}

    double
    value(const Point<dim> &p, const unsigned int component) const override
    {
      double result = 1.0;
      for (unsigned int d = 0; d < dim; ++d)
        result *= std::pow(0.3 + 0.1 * (component + d) + (0.7 - 0.2 * d) * p[d],
                           degree);
      return result;
    }

    Tensor<1, dim>
    gradient(const Point<dim> &p, const unsigned int component) const override
    {
      Tensor<1, dim> grad;
      if (degree == 0)
        return grad;
      for (unsigned int m = 0; m < dim; ++m)
        {
          double prod =
            static_cast<double>(degree) * (0.7 - 0.2 * m) *
            std::pow(0.3 + 0.1 * (component + m) + (0.7 - 0.2 * m) * p[m],
                     degree - 1);
          for (unsigned int d = 0; d < dim; ++d)
            if (d != m)
              prod *=
                std::pow(0.3 + 0.1 * (component + d) + (0.7 - 0.2 * d) * p[d],
                         degree);
          grad[m] = prod;
        }
      return grad;
    }

  private:
    const unsigned int degree;
  };



  double
  tangential_norm(const Tensor<1, 2> &normal, const Tensor<1, 2> &v)
  {
    return std::abs(normal[0] * v[1] - normal[1] * v[0]);
  }



  double
  tangential_norm(const Tensor<1, 3> &normal, const Tensor<1, 3> &v)
  {
    return cross_product_3d(normal, v).norm();
  }



  template <int dim>
  void
  check_all_interior_faces_continuity(const Triangulation<dim>   &tria,
                                      const FE_NedelecNodal<dim> &fe,
                                      const unsigned int          order)
  {
    DoFHandler<dim> dof_handler(tria);
    dof_handler.distribute_dofs(fe);

    const MappingQ1<dim>             mapping;
    const QGauss<dim - 1>            face_quad(order + 2);
    const FEValuesExtractors::Vector extractor(0);
    const unsigned int               expected_shared = fe.n_dofs_per_face();

    FEFaceValues<dim> fe_face_values_0(mapping,
                                       fe,
                                       face_quad,
                                       update_values |
                                         update_quadrature_points |
                                         update_normal_vectors);

    std::vector<types::global_dof_index> dofs_0(fe.n_dofs_per_cell());
    std::vector<types::global_dof_index> dofs_1(fe.n_dofs_per_cell());

    for (const auto &cell0 : dof_handler.active_cell_iterators())
      {
        cell0->get_dof_indices(dofs_0);
        for (const unsigned int f0 : cell0->face_indices())
          {
            if (cell0->at_boundary(f0))
              continue;
            const auto cell1 = cell0->neighbor(f0);
            if (!(cell0->id() < cell1->id()))
              continue;

            cell1->get_dof_indices(dofs_1);
            std::map<types::global_dof_index, unsigned int> map_1;
            for (unsigned int i = 0; i < dofs_1.size(); ++i)
              map_1[dofs_1[i]] = i;

            fe_face_values_0.reinit(cell0, f0);
            const auto &phys_pts = fe_face_values_0.get_quadrature_points();
            std::vector<Point<dim>> unit_pts_1(phys_pts.size());
            for (unsigned int q = 0; q < phys_pts.size(); ++q)
              unit_pts_1[q] =
                mapping.transform_real_to_unit_cell(cell1, phys_pts[q]);

            const Quadrature<dim> quad_1(unit_pts_1);
            FEValues<dim> fe_values_1(mapping, fe, quad_1, update_values);
            fe_values_1.reinit(cell1);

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
                        const Tensor<1, dim> diff =
                          fe_face_values_0[extractor].value(i0, q) -
                          fe_values_1[extractor].value(i1, q);
                        max_shared_jump =
                          std::max(max_shared_jump,
                                   tangential_norm(
                                     fe_face_values_0.normal_vector(q), diff));
                      }
                  }
                else
                  {
                    for (unsigned int q = 0; q < phys_pts.size(); ++q)
                      {
                        max_nonshared_trace =
                          std::max(max_nonshared_trace,
                                   tangential_norm(
                                     fe_face_values_0.normal_vector(q),
                                     fe_face_values_0[extractor].value(i0, q)));
                      }
                  }
              }

            AssertThrow(n_shared == expected_shared,
                        ExcMessage("Unexpected number of shared DoFs."));
            AssertThrow(max_shared_jump < 1e-11,
                        ExcMessage("Shared shape function tangential jump " +
                                   std::to_string(max_shared_jump)));
            AssertThrow(max_nonshared_trace < 1e-11,
                        ExcMessage("Non-shared shape function trace " +
                                   std::to_string(max_nonshared_trace)));
          }
      }
  }



  template <int dim>
  void
  check_interpolation_reproduction(const Triangulation<dim>   &tria,
                                   const FE_NedelecNodal<dim> &fe,
                                   const unsigned int          order)
  {
    DoFHandler<dim> dof_handler(tria);
    dof_handler.distribute_dofs(fe);

    const MappingQ1<dim>          mapping;
    const TensorProductField<dim> function(order);
    Vector<double>                interpolated(dof_handler.n_dofs());
    VectorTools::interpolate(mapping, dof_handler, function, interpolated);

    Vector<double> cellwise_error(tria.n_active_cells());
    VectorTools::integrate_difference(mapping,
                                      dof_handler,
                                      interpolated,
                                      function,
                                      cellwise_error,
                                      QGauss<dim>(order + 2),
                                      VectorTools::L2_norm);
    const double err = VectorTools::compute_global_error(tria,
                                                         cellwise_error,
                                                         VectorTools::L2_norm);
    AssertThrow(err < 1e-10,
                ExcMessage("Interpolation L2 error " + std::to_string(err) +
                           " for " + fe.get_name()));

    // Also verify gradients/curls (H1 seminorm covers all partial derivatives,
    // exercising dof_sign in the mapping_nedelec gradient/curl path).
    VectorTools::integrate_difference(mapping,
                                      dof_handler,
                                      interpolated,
                                      function,
                                      cellwise_error,
                                      QGauss<dim>(order + 2),
                                      VectorTools::H1_seminorm);
    const double grad_err =
      VectorTools::compute_global_error(tria,
                                        cellwise_error,
                                        VectorTools::H1_seminorm);
    AssertThrow(grad_err < 1e-9,
                ExcMessage("Interpolation H1 seminorm error " +
                           std::to_string(grad_err) + " for " + fe.get_name()));

    // Verify FE_NedelecNodal::face_to_cell_index() agrees with
    // cell->get_dof_indices() and face->get_dof_indices() on every cell/face
    // (including non-default orientations).
    std::vector<types::global_dof_index> cell_dofs(fe.n_dofs_per_cell());
    std::vector<types::global_dof_index> face_dofs(fe.n_dofs_per_face());
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        cell->get_dof_indices(cell_dofs);
        for (const unsigned int f : cell->face_indices())
          {
            const types::geometric_orientation orient =
              cell->combined_face_orientation(f);
            cell->face(f)->get_dof_indices(face_dofs);
            for (unsigned int j = 0; j < fe.n_dofs_per_face(f); ++j)
              {
                const unsigned int c_idx = fe.face_to_cell_index(j, f, orient);
                AssertThrow(cell_dofs[c_idx] == face_dofs[j],
                            ExcMessage("face_to_cell_index mismatch for " +
                                       fe.get_name()));
              }
          }
      }
  }



  void
  create_rotated_cube_3d(Triangulation<3> &tria)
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



  void
  test_2d(const unsigned int order)
  {
    const FE_NedelecNodal<2> fe(order);
    for (const unsigned int n_rotations : {0u, 1u, 2u, 3u})
      {
        Triangulation<2> tria;
        GridGenerator::non_standard_orientation_mesh(tria, n_rotations);
        check_all_interior_faces_continuity(tria, fe, order);
        check_interpolation_reproduction(tria, fe, order);
      }
    deallog << fe.get_name() << " 2d orientations + interpolation: OK"
            << std::endl;
  }



  void
  test_3d_all_orientations(const unsigned int order)
  {
    const FE_NedelecNodal<3> fe(order);
    for (types::geometric_orientation combined_orientation = 0;
         combined_orientation < 8;
         ++combined_orientation)
      {
        const auto [face_orientation, face_rotation, face_flip] =
          dealii::internal::split_face_orientation(combined_orientation);
        Triangulation<3> tria;
        GridGenerator::non_standard_orientation_mesh(
          tria, face_orientation, face_flip, face_rotation, false);
        check_all_interior_faces_continuity(tria, fe, order);
        if (order <= 4)
          check_interpolation_reproduction(tria, fe, order);
      }
    deallog << fe.get_name()
            << " 3d 8 orientations (shared_dofs = " << fe.n_dofs_per_face()
            << "): OK" << std::endl;
  }



  void
  test_3d_rotated_cube(const unsigned int order)
  {
    const FE_NedelecNodal<3> fe(order);
    Triangulation<3>         tria;
    create_rotated_cube_3d(tria);
    check_all_interior_faces_continuity(tria, fe, order);
    check_interpolation_reproduction(tria, fe, order);
    deallog << fe.get_name() << " 3d rotated cube: OK" << std::endl;
  }
} // namespace


int
main()
{
  initlog();

  for (const unsigned int order : {0u, 1u, 2u, 3u, 4u})
    test_2d(order);

  for (const unsigned int order : {0u, 1u, 2u, 3u, 4u})
    test_3d_all_orientations(order);

  for (const unsigned int order : {0u, 1u, 2u, 3u})
    test_3d_rotated_cube(order);
}
