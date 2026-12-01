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

// Verify that FE_RaviartThomasNodal hanging-node constraints enforce physical
// normal-component continuity across hanging faces in 2D and 3D:
//   1. get_subface_interpolation_matrix() matches interface_constraints
//      (computed via FETools::compute_face_embedding_matrices with Piola
//      transformation) for degrees 0, 1, 2.
//   2. Physical normal continuity |(v_coarse - v_fine) . n| < 1e-12 on 2D and
//      3D h-AMR meshes (degrees 0, 1, 2) for arbitrary conforming DoF vectors.
//   3. Physical normal continuity on 2D and 3D hp-AMR meshes for both
//      coarse-dominates (k_coarse <= k_fine) and fine-dominates
//      (k_coarse > k_fine), plus exact polynomial reproduction via L2
//      projection.
//   4. Physical normal continuity on a 3D mesh with a rotated neighbor cell
//      and hanging face.

#include <deal.II/base/function.h>
#include <deal.II/base/geometry_info.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_raviart_thomas.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

#include <deal.II/hp/fe_collection.h>
#include <deal.II/hp/fe_values.h>
#include <deal.II/hp/mapping_collection.h>
#include <deal.II/hp/q_collection.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/vector_tools.h>

#include <cmath>
#include <string>
#include <vector>

#include "../tests.h"

#include "../test_grids.h"


namespace
{
  template <int dim>
  class LinearVectorField : public Function<dim>
  {
  public:
    LinearVectorField()
      : Function<dim>(dim)
    {}

    void
    vector_value(const Point<dim> &p, Vector<double> &v) const override
    {
      if constexpr (dim == 2)
        {
          v[0] = 1.5 - 0.7 * p[0];
          v[1] = -0.3 + 1.1 * p[1];
        }
      else
        {
          v[0] = 1.5 - 0.7 * p[0];
          v[1] = -0.3 + 1.1 * p[1];
          v[2] = 0.8 + 0.5 * p[2];
        }
    }
  };


  template <int dim>
  void
  check_subface_vs_interface_constraints(const unsigned int degree)
  {
    FE_RaviartThomasNodal<dim> fe(degree);
    const unsigned int         n_face_dofs = fe.n_dofs_per_face(0);
    const FullMatrix<double>  &ic          = fe.constraints();

    double max_diff = 0.0;
    for (unsigned int sf = 0; sf < GeometryInfo<dim>::max_children_per_face;
         ++sf)
      {
        FullMatrix<double> M(n_face_dofs, n_face_dofs);
        fe.get_subface_interpolation_matrix(fe, sf, M, 0);
        for (unsigned int i = 0; i < n_face_dofs; ++i)
          for (unsigned int j = 0; j < n_face_dofs; ++j)
            max_diff =
              std::max(max_diff,
                       std::abs(M(i, j) - ic(sf * n_face_dofs + i, j)));
      }

    AssertThrow(max_diff < 1e-12,
                ExcMessage("subface_vs_interface dim=" + std::to_string(dim) +
                           " k=" + std::to_string(degree) +
                           ": max_diff = " + std::to_string(max_diff)));
    deallog << "subface_vs_interface_" << dim << "d_k" << degree << ": OK"
            << std::endl;
  }


  template <int dim>
  double
  measure_max_normal_jump(const DoFHandler<dim>           &dh,
                          const AffineConstraints<double> &constraints,
                          const unsigned int               max_degree)
  {
    Vector<double> u(dh.n_dofs());
    for (types::global_dof_index i = 0; i < dh.n_dofs(); ++i)
      if (!constraints.is_constrained(i))
        u[i] = std::sin(1.37 * static_cast<double>(i + 1)) +
               0.5 * std::cos(0.61 * static_cast<double>(i + 1));
    constraints.distribute(u);

    const hp::FECollection<dim> &fes = dh.get_fe_collection();
    hp::QCollection<dim - 1>     face_quads;
    for (unsigned int i = 0; i < fes.size(); ++i)
      face_quads.push_back(QGauss<dim - 1>(max_degree + 2));

    hp::FEFaceValues<dim>    fe_face(fes,
                                     face_quads,
                                     update_values | update_normal_vectors |
                                       update_quadrature_points);
    hp::FESubfaceValues<dim> fe_subface(fes,
                                        face_quads,
                                        update_values | update_normal_vectors |
                                          update_quadrature_points);
    const FEValuesExtractors::Vector vec(0);

    double max_jump = 0.0;
    for (const auto &cell : dh.active_cell_iterators())
      for (const unsigned int f : cell->face_indices())
        {
          if (cell->at_boundary(f))
            continue;
          if (cell->face(f)->has_children())
            {
              for (unsigned int sf = 0; sf < cell->face(f)->n_children(); ++sf)
                {
                  const auto neighbor = cell->neighbor_child_on_subface(f, sf);
                  const unsigned int nf = cell->neighbor_of_neighbor(f);

                  fe_subface.reinit(cell, f, sf);
                  fe_face.reinit(neighbor, nf);

                  const auto &fv_c = fe_subface.get_present_fe_values();
                  const auto &fv_f = fe_face.get_present_fe_values();

                  const unsigned int          nq = fv_c.n_quadrature_points;
                  std::vector<Tensor<1, dim>> val_c(nq), val_f(nq);
                  fv_c[vec].get_function_values(u, val_c);
                  fv_f[vec].get_function_values(u, val_f);

                  for (unsigned int q = 0; q < nq; ++q)
                    {
                      unsigned int q_match = numbers::invalid_unsigned_int;
                      for (unsigned int p = 0; p < nq; ++p)
                        if (fv_f.quadrature_point(p).distance(
                              fv_c.quadrature_point(q)) < 1e-12)
                          {
                            q_match = p;
                            break;
                          }
                      AssertThrow(q_match != numbers::invalid_unsigned_int,
                                  ExcInternalError());
                      const double jump = std::abs((val_c[q] - val_f[q_match]) *
                                                   fv_c.normal_vector(q));
                      max_jump          = std::max(max_jump, jump);
                    }
                }
            }
          else if (!cell->neighbor_is_coarser(f))
            {
              const auto         neighbor = cell->neighbor(f);
              const unsigned int nf       = cell->neighbor_of_neighbor(f);
              fe_face.reinit(cell, f);
              const auto fv_c_pts =
                fe_face.get_present_fe_values().get_quadrature_points();
              const auto fv_c_nrm =
                fe_face.get_present_fe_values().get_normal_vectors();
              const unsigned int          nq = fv_c_pts.size();
              std::vector<Tensor<1, dim>> val_c(nq), val_f(nq);
              fe_face.get_present_fe_values()[vec].get_function_values(u,
                                                                       val_c);

              fe_face.reinit(neighbor, nf);
              const auto &fv_f = fe_face.get_present_fe_values();
              fv_f[vec].get_function_values(u, val_f);

              for (unsigned int q = 0; q < nq; ++q)
                {
                  unsigned int q_match = numbers::invalid_unsigned_int;
                  for (unsigned int p = 0; p < nq; ++p)
                    if (fv_f.quadrature_point(p).distance(fv_c_pts[q]) < 1e-12)
                      {
                        q_match = p;
                        break;
                      }
                  AssertThrow(q_match != numbers::invalid_unsigned_int,
                              ExcInternalError());
                  const double jump =
                    std::abs((val_c[q] - val_f[q_match]) * fv_c_nrm[q]);
                  max_jump = std::max(max_jump, jump);
                }
            }
        }
    return max_jump;
  }


  template <int dim>
  void
  test_h_amr(const unsigned int degree)
  {
    Triangulation<dim> tria;
    GridGenerator::subdivided_hyper_cube(tria, 2);
    tria.begin_active()->set_refine_flag();
    tria.execute_coarsening_and_refinement();

    FE_RaviartThomasNodal<dim> fe(degree);
    DoFHandler<dim>            dh(tria);
    dh.distribute_dofs(fe);

    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dh, constraints);
    constraints.close();

    const double max_jump = measure_max_normal_jump(dh, constraints, degree);
    AssertThrow(max_jump < 1e-12,
                ExcMessage("h_amr_" + std::to_string(dim) + "d_k" +
                           std::to_string(degree) +
                           ": max_jump = " + std::to_string(max_jump)));

    // Also verify exact reproduction of a field in RT_0 subset RT_k.
    Vector<double> proj(dh.n_dofs());
    VectorTools::project(
      dh, constraints, QGauss<dim>(degree + 2), LinearVectorField<dim>(), proj);
    Vector<double> cell_err(tria.n_active_cells());
    VectorTools::integrate_difference(dh,
                                      proj,
                                      LinearVectorField<dim>(),
                                      cell_err,
                                      QGauss<dim>(degree + 2),
                                      VectorTools::L2_norm);
    const double l2_err = cell_err.l2_norm();
    AssertThrow(l2_err < 1e-10,
                ExcMessage("h_amr_" + std::to_string(dim) + "d_k" +
                           std::to_string(degree) +
                           ": projection l2_err = " + std::to_string(l2_err)));

    deallog << "h_amr_" << dim << "d_k" << degree << ": OK" << std::endl;
  }


  template <int dim>
  void
  test_hp_amr(const unsigned int coarse_deg,
              const unsigned int fine_deg,
              const std::string &label)
  {
    Triangulation<dim> tria;
    GridGenerator::subdivided_hyper_cube(tria, 2);
    tria.begin_active()->set_refine_flag();
    tria.execute_coarsening_and_refinement();

    hp::FECollection<dim> fes;
    fes.push_back(FE_RaviartThomasNodal<dim>(coarse_deg));
    fes.push_back(FE_RaviartThomasNodal<dim>(fine_deg));

    DoFHandler<dim> dh(tria);
    for (const auto &cell : dh.active_cell_iterators())
      cell->set_active_fe_index(cell->level() == 0 ? 0 : 1);
    dh.distribute_dofs(fes);

    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dh, constraints);
    constraints.close();

    const unsigned int max_deg = std::max(coarse_deg, fine_deg);
    const double max_jump = measure_max_normal_jump(dh, constraints, max_deg);
    AssertThrow(max_jump < 1e-12,
                ExcMessage(label + ": max_jump = " + std::to_string(max_jump)));

    hp::QCollection<dim> quads;
    quads.push_back(QGauss<dim>(coarse_deg + 2));
    quads.push_back(QGauss<dim>(fine_deg + 2));
    hp::MappingCollection<dim> mappings;
    mappings.push_back(MappingQ1<dim>());
    mappings.push_back(MappingQ1<dim>());

    Vector<double> proj(dh.n_dofs());
    VectorTools::project(
      mappings, dh, constraints, quads, LinearVectorField<dim>(), proj);
    Vector<double> cell_err(tria.n_active_cells());
    VectorTools::integrate_difference(mappings,
                                      dh,
                                      proj,
                                      LinearVectorField<dim>(),
                                      cell_err,
                                      quads,
                                      VectorTools::L2_norm);
    const double l2_err = cell_err.l2_norm();
    AssertThrow(l2_err < 1e-10,
                ExcMessage(label +
                           ": projection l2_err = " + std::to_string(l2_err)));

    deallog << label << ": OK" << std::endl;
  }


  void
  test_3d_rotated_hanging_face(const unsigned int degree)
  {
    const auto rots     = TestGrids::hypercube_rotations();
    double     max_jump = 0.0;

    for (const bool refine_rotated : {true, false})
      for (const auto &rotation : rots)
        {
          std::vector<Point<3>> vertices;
          for (unsigned int k = 0; k < 2; ++k)
            for (unsigned int j = 0; j < 2; ++j)
              for (unsigned int i = 0; i < 3; ++i)
                vertices.emplace_back(i, j, k);
          std::vector<CellData<3>> cells(2);
          for (unsigned int c = 0; c < 2; ++c)
            for (unsigned int v = 0; v < 8; ++v)
              cells[c].vertices[v] =
                (c + (v & 1)) + 3 * ((v >> 1) & 1) + 6 * (v >> 2);
          TestGrids::rotate_cell(cells[1], rotation);

          Triangulation<3> tria;
          tria.create_triangulation(vertices, cells, SubCellData());
          for (const auto &c : tria.active_cell_iterators())
            if (refine_rotated ? (c->center()[0] > 1.0) :
                                 (c->center()[0] < 1.0))
              c->set_refine_flag();
          tria.execute_coarsening_and_refinement();

          FE_RaviartThomasNodal<3> fe(degree);
          DoFHandler<3>            dh(tria);
          dh.distribute_dofs(fe);

          AffineConstraints<double> constraints;
          DoFTools::make_hanging_node_constraints(dh, constraints);
          constraints.close();

          max_jump = std::max(max_jump,
                              measure_max_normal_jump(dh, constraints, degree));
        }

    AssertThrow(max_jump < 1e-12,
                ExcMessage("rotated_hanging_3d_k" + std::to_string(degree) +
                           ": max_jump = " + std::to_string(max_jump)));
    deallog << "rotated_hanging_3d_k" << degree << ": OK" << std::endl;
  }


  void
  test_3d_distorted_hanging_face(const unsigned int degree)
  {
    Triangulation<3> tria;
    GridGenerator::subdivided_hyper_cube(tria, 2);
    GridTools::distort_random(0.1, tria, /*keep_boundary=*/false);
    tria.begin_active()->set_refine_flag();
    tria.execute_coarsening_and_refinement();

    FE_RaviartThomasNodal<3> fe(degree);
    DoFHandler<3>            dh(tria);
    dh.distribute_dofs(fe);

    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dh, constraints);
    constraints.close();

    const double max_jump = measure_max_normal_jump(dh, constraints, degree);
    AssertThrow(max_jump < 1e-12,
                ExcMessage("distorted_hanging_3d_k" + std::to_string(degree) +
                           ": max_jump = " + std::to_string(max_jump)));
    deallog << "distorted_hanging_3d_k" << degree << ": OK" << std::endl;
  }
} // namespace


int
main()
{
  initlog();

  for (unsigned int k = 0; k <= 2; ++k)
    {
      check_subface_vs_interface_constraints<2>(k);
      check_subface_vs_interface_constraints<3>(k);
      test_h_amr<2>(k);
      test_h_amr<3>(k);
    }

  test_hp_amr<2>(0, 1, "hp_amr_2d_coarse_dom_0_1");
  test_hp_amr<2>(1, 0, "hp_amr_2d_fine_dom_1_0");
  test_hp_amr<2>(1, 2, "hp_amr_2d_coarse_dom_1_2");
  test_hp_amr<2>(2, 1, "hp_amr_2d_fine_dom_2_1");

  test_hp_amr<3>(0, 1, "hp_amr_3d_coarse_dom_0_1");
  test_hp_amr<3>(1, 0, "hp_amr_3d_fine_dom_1_0");
  test_hp_amr<3>(1, 2, "hp_amr_3d_coarse_dom_1_2");
  test_hp_amr<3>(2, 1, "hp_amr_3d_fine_dom_2_1");

  for (unsigned int k = 0; k <= 2; ++k)
    test_3d_rotated_hanging_face(k);

  test_3d_distorted_hanging_face(1);

  return 0;
}
