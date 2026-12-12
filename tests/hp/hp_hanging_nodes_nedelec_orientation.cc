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

// Test DoFTools::make_hanging_node_constraints() for FE_Nedelec<3> and
// FESystem<3> containing FE_Nedelec<3> on 3d meshes with hanging nodes and
// non-standard line/face orientations (rotated cells), covering uniform orders,
// hp Case 1 (coarse dominates), hp Case 2 (fine dominates),
// neither_element_dominates, and equal-level hp interfaces.

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

#include <deal.II/hp/fe_collection.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/vector_tools.h>

#include <random>

#include "../tests.h"

#include "../test_grids.h"


// A polynomial vector field in Q_k^3 (hence in FE_Nedelec<3>(k) on affine
// cells). When n_components > 3 (for FESystem tests), remaining components
// are filled with matching polynomial fields.
class PolynomialVectorField : public Function<3>
{
public:
  PolynomialVectorField(const unsigned int degree,
                        const unsigned int n_components = 3)
    : Function<3>(n_components)
    , degree(degree)
  {}

  double
  value(const Point<3> &p, const unsigned int component) const override
  {
    double result = 1.0;
    for (unsigned int d = 0; d < 3; ++d)
      result *= std::pow(0.4 + 0.13 * (component + d) + (0.6 - 0.15 * d) * p[d],
                         degree);
    return result;
  }

private:
  const unsigned int degree;
};


// Compute maximum tangential jump |n x [E]| over all interior faces (sampled
// from the finer or same-level side) for vector components starting at
// first_comp.
double
max_tangential_jump(const DoFHandler<3>  &dh,
                    const Vector<double> &u,
                    const unsigned int    first_comp = 0)
{
  const MappingQ1<3> mapping;
  const QGauss<2>    qf(5);
  double             max_jump = 0.0;

  for (const auto &cell : dh.active_cell_iterators())
    for (const unsigned int f : cell->face_indices())
      {
        if (cell->at_boundary(f) || cell->face(f)->has_children())
          continue;

        const auto         nb   = cell->neighbor(f);
        const auto         face = cell->face(f);
        const Tensor<1, 3> e0   = face->vertex(1) - face->vertex(0);
        const Tensor<1, 3> e1   = face->vertex(2) - face->vertex(0);
        Tensor<1, 3>       n    = cross_product_3d(e0, e1);
        n /= n.norm();

        std::vector<types::global_dof_index> dofs_a(
          cell->get_fe().n_dofs_per_cell());
        std::vector<types::global_dof_index> dofs_b(
          nb->get_fe().n_dofs_per_cell());
        cell->get_dof_indices(dofs_a);
        nb->get_dof_indices(dofs_b);

        std::vector<Point<3>> pts_a(qf.size()), pts_b(qf.size());
        for (unsigned int q = 0; q < qf.size(); ++q)
          {
            const Point<3> p =
              face->vertex(0) + qf.point(q)[0] * e0 + qf.point(q)[1] * e1;
            pts_a[q] = mapping.transform_real_to_unit_cell(cell, p);
            pts_b[q] = mapping.transform_real_to_unit_cell(nb, p);
          }

        FEValues<3> fv_a(mapping,
                         cell->get_fe(),
                         Quadrature<3>(pts_a),
                         update_values);
        FEValues<3> fv_b(mapping,
                         nb->get_fe(),
                         Quadrature<3>(pts_b),
                         update_values);
        fv_a.reinit(cell);
        fv_b.reinit(nb);

        for (unsigned int q = 0; q < qf.size(); ++q)
          {
            Tensor<1, 3> va, vb;
            for (unsigned int i = 0; i < dofs_a.size(); ++i)
              for (unsigned int d = 0; d < 3; ++d)
                va[d] += u[dofs_a[i]] *
                         fv_a.shape_value_component(i, q, first_comp + d);
            for (unsigned int i = 0; i < dofs_b.size(); ++i)
              for (unsigned int d = 0; d < 3; ++d)
                vb[d] += u[dofs_b[i]] *
                         fv_b.shape_value_component(i, q, first_comp + d);

            max_jump = std::max(max_jump, cross_product_3d(n, va - vb).norm());
          }
      }
  return max_jump;
}


// Build the 4-cell box with one cell rotated 180 degrees around the x-axis
// (creating a reversed line orientation on the shared coarse edge) and refine
// one cell adjacent to that edge.
void
make_flipped_box(Triangulation<3> &tria)
{
  std::vector<Point<3>> vertices;
  auto                  vid = [&](const Point<3> &p) {
    for (unsigned int i = 0; i < vertices.size(); ++i)
      if (vertices[i].distance(p) < 1e-12)
        return i;
    vertices.push_back(p);
    return static_cast<unsigned int>(vertices.size() - 1);
  };

  std::vector<CellData<3>> cells(4);
  for (unsigned int k = 0; k < 8; ++k)
    {
      const double x       = k % 2;
      const double y       = (k / 2) % 2;
      const double z       = k / 4;
      cells[0].vertices[k] = vid(Point<3>(x, y, z));
      cells[1].vertices[k] = vid(Point<3>(x - 1, 1 - y, 1 - z)); // rotated
      cells[2].vertices[k] = vid(Point<3>(x, y - 1, z));
      cells[3].vertices[k] = vid(Point<3>(x - 1, y - 1, z));
    }
  tria.create_triangulation(vertices, cells, SubCellData());

  for (const auto &cell : tria.active_cell_iterators())
    if (cell->center()[0] > 0 && cell->center()[1] > 0)
      cell->set_refine_flag();
  tria.execute_coarsening_and_refinement();
}


// Build a 2x2x2 cube with all cells rotated via TestGrids::hypercube_rotations
// and refine two opposite octants to create hanging faces with arbitrary
// edge/face orientations.
void
make_rotated_hanging_cube(Triangulation<3> &tria)
{
  Triangulation<3> cube;
  GridGenerator::subdivided_hyper_cube(cube, 2);
  auto [vertices, cells, subcell_data] =
    GridTools::get_coarse_mesh_description(cube);
  const auto   rots    = TestGrids::hypercube_rotations();
  unsigned int counter = 0;
  for (auto &cell : cells)
    TestGrids::rotate_cell(cell, rots[(7 * counter++ + 5) % rots.size()]);
  tria.create_triangulation(vertices, cells, SubCellData());

  for (const auto &cell : tria.active_cell_iterators())
    if ((cell->center()[0] > 0.5) == (cell->center()[1] > 0.5) &&
        cell->center()[2] < 0.5)
      cell->set_refine_flag();
  tria.execute_coarsening_and_refinement();
}


void
check_space(
  const Triangulation<3>    &tria,
  const hp::FECollection<3> &fes,
  const std::function<unsigned int(const DoFHandler<3>::active_cell_iterator &)>
                                  &fe_selector,
  const unsigned int               poly_degree,
  const std::vector<unsigned int> &nedelec_first_comps,
  const std::string               &label)
{
  DoFHandler<3> dh(tria);
  for (const auto &cell : dh.active_cell_iterators())
    cell->set_active_fe_index(fe_selector(cell));
  dh.distribute_dofs(fes);

  AffineConstraints<double> constraints;
  DoFTools::make_hanging_node_constraints(dh, constraints);
  constraints.close();

  // 1. A random distributed vector must be tangentially continuous across all
  //    interior faces.
  std::mt19937                           rng(12345);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  Vector<double>                         rand_vec(dh.n_dofs());
  for (auto &v : rand_vec)
    v = dist(rng);
  constraints.distribute(rand_vec);

  for (const unsigned int comp : nedelec_first_comps)
    {
      const double jump = max_tangential_jump(dh, rand_vec, comp);
      AssertThrow(jump < 1e-12,
                  ExcMessage("Tangential jump in " + label + ": " +
                             std::to_string(jump)));
    }

  // 2. An exact polynomial field of degree <= min_k in the space must be
  //    preserved identically by constraints.distribute() after interpolation.
  const PolynomialVectorField field(poly_degree, fes.n_components());
  Vector<double>              u(dh.n_dofs());
  VectorTools::interpolate(MappingQ1<3>(), dh, field, u);
  constraints.distribute(u);

  Vector<double> cell_err(tria.n_active_cells());
  VectorTools::integrate_difference(MappingQ1<3>(),
                                    dh,
                                    u,
                                    field,
                                    cell_err,
                                    QGauss<3>(poly_degree + 3),
                                    VectorTools::L2_norm);
  const double l2_err =
    VectorTools::compute_global_error(tria, cell_err, VectorTools::L2_norm);
  AssertThrow(l2_err < 1e-12,
              ExcMessage("Exact polynomial reproduction failed in " + label +
                         ": " + std::to_string(l2_err)));

  deallog << label << ": OK" << std::endl;
}


int
main()
{
  initlog();

  // Part 1: Flipped 4-cell box with reversed shared coarse edge.
  {
    Triangulation<3> tria;
    make_flipped_box(tria);

    // Uniform orders k = 0, 1, 2, 3
    for (unsigned int k = 0; k <= 3; ++k)
      {
        hp::FECollection<3> fes;
        fes.push_back(FE_Nedelec<3>(k));
        check_space(
          tria,
          fes,
          [](const auto &) { return 0; },
          k,
          {0},
          "flipped_box uniform k=" + std::to_string(k));
      }

    // hp Case 1 (coarse cells k=0 dominate fine children k=1)
    {
      hp::FECollection<3> fes;
      fes.push_back(FE_Nedelec<3>(0));
      fes.push_back(FE_Nedelec<3>(1));
      check_space(
        tria,
        fes,
        [](const auto &cell) { return cell->level() == 0 ? 0 : 1; },
        0,
        {0},
        "flipped_box hp Case 1 (coarse k=0, fine k=1)");
    }

    // hp Case 2 (fine children k=0 dominate coarse mother k=1)
    {
      hp::FECollection<3> fes;
      fes.push_back(FE_Nedelec<3>(0));
      fes.push_back(FE_Nedelec<3>(1));
      check_space(
        tria,
        fes,
        [](const auto &cell) { return cell->level() == 0 ? 1 : 0; },
        0,
        {0},
        "flipped_box hp Case 2 (coarse k=1, fine k=0)");
    }
  }

  // Part 2: 2x2x2 cube with all cells rotated and local refinement.
  {
    Triangulation<3> tria;
    make_rotated_hanging_cube(tria);

    for (unsigned int k = 0; k <= 2; ++k)
      {
        hp::FECollection<3> fes;
        fes.push_back(FE_Nedelec<3>(k));
        check_space(
          tria,
          fes,
          [](const auto &) { return 0; },
          k,
          {0},
          "rotated_cube uniform k=" + std::to_string(k));
      }

    // FESystem(FE_Nedelec<3>(1), 1) (single base element, multiplicity 1)
    {
      hp::FECollection<3> fes;
      fes.push_back(FESystem<3>(FE_Nedelec<3>(1), 1));
      check_space(
        tria,
        fes,
        [](const auto &) { return 0; },
        1,
        {0},
        "rotated_cube FESystem(ND1, 1)");
    }

    // FESystem(FE_Nedelec<3>(1), 2) (multiplicity > 1)
    {
      hp::FECollection<3> fes;
      fes.push_back(FESystem<3>(FE_Nedelec<3>(1), 2));
      check_space(
        tria,
        fes,
        [](const auto &) { return 0; },
        1,
        {0, 3},
        "rotated_cube FESystem(ND1, 2)");
    }

    // FESystem(FE_Nedelec<3>(1), 1, FE_Q<3>(2), 1) (mixed base elements)
    {
      hp::FECollection<3> fes;
      fes.push_back(FESystem<3>(FE_Nedelec<3>(1), 1, FE_Q<3>(2), 1));
      check_space(
        tria,
        fes,
        [](const auto &) { return 0; },
        1,
        {0},
        "rotated_cube FESystem(ND1, Q2)");
    }

    // Hanging face neither_element_dominates:
    // coarse cells use (ND1, Q1), fine cells use (ND0, Q2), least dominating
    // (ND0, Q1).
    {
      hp::FECollection<3> fes;
      fes.push_back(FESystem<3>(FE_Nedelec<3>(1), 1, FE_Q<3>(1), 1));
      fes.push_back(FESystem<3>(FE_Nedelec<3>(0), 1, FE_Q<3>(2), 1));
      fes.push_back(FESystem<3>(FE_Nedelec<3>(0), 1, FE_Q<3>(1), 1));
      check_space(
        tria,
        fes,
        [](const auto &cell) { return cell->level() == 0 ? 0 : 1; },
        0,
        {0},
        "rotated_cube hanging neither_element_dominates");
    }
  }

  // Part 3: Unrefined 2x2x2 rotated cube exercising equal-level hp interfaces
  // (both this_element_dominates and neither_element_dominates) where shared
  // interior faces have non-default face->line_orientation().
  {
    Triangulation<3> cube, tria;
    GridGenerator::subdivided_hyper_cube(cube, 2);
    auto [vertices, cells, subcell_data] =
      GridTools::get_coarse_mesh_description(cube);
    const auto   rots    = TestGrids::hypercube_rotations();
    unsigned int counter = 0;
    for (auto &cell : cells)
      TestGrids::rotate_cell(cell, rots[(7 * counter++ + 5) % rots.size()]);
    tria.create_triangulation(vertices, cells, SubCellData());

    const auto planar_selector = [](const auto &cell) -> unsigned int {
      return cell->center()[0] < 0.5 ? 0 : 1;
    };

    // Verify that the mesh actually contains reversed face->line_orientation()
    // edges on equal-level interior hp interfaces.
    unsigned int n_reversed_hp_face_lines = 0;
    for (const auto &cell : tria.active_cell_iterators())
      for (const unsigned int f : cell->face_indices())
        if (!cell->face(f)->at_boundary() &&
            planar_selector(cell) != planar_selector(cell->neighbor(f)))
          for (unsigned int l = 0; l < GeometryInfo<3>::lines_per_face; ++l)
            if (cell->face(f)->line_orientation(l) !=
                numbers::default_geometric_orientation)
              ++n_reversed_hp_face_lines;
    AssertThrow(n_reversed_hp_face_lines > 0, ExcInternalError());

    // Equal-level this_element_dominates: ND0 vs ND1 across rotated faces
    {
      hp::FECollection<3> fes;
      fes.push_back(FE_Nedelec<3>(0));
      fes.push_back(FE_Nedelec<3>(1));
      check_space(tria,
                  fes,
                  planar_selector,
                  0,
                  {0},
                  "equal_level_rotated hp ND0 vs ND1");
    }

    // Equal-level neither_element_dominates: (ND1, Q1) vs (ND0, Q2)
    {
      hp::FECollection<3> fes;
      fes.push_back(FESystem<3>(FE_Nedelec<3>(1), 1, FE_Q<3>(1), 1));
      fes.push_back(FESystem<3>(FE_Nedelec<3>(0), 1, FE_Q<3>(2), 1));
      fes.push_back(FESystem<3>(FE_Nedelec<3>(0), 1, FE_Q<3>(1), 1));
      check_space(tria,
                  fes,
                  planar_selector,
                  0,
                  {0},
                  "equal_level_rotated neither_element_dominates");
    }
  }
}
