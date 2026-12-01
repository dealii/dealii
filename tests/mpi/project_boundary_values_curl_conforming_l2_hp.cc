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

// Verify that calling DoFTools::make_hanging_node_constraints() BEFORE
// VectorTools::project_boundary_values_curl_conforming_l2() produces a
// tangentially conforming and MPI-partition-independent boundary lifting on
// both h-hanging and p-mixed-order boundary edges (verified pointwise by
// CellId against a single-rank reference), and verify as a negative control
// that reversing the call order produces a measurable tangential jump.

#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/distributed/shared_tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/cell_id.h>
#include <deal.II/grid/grid_generator.h>

#include <deal.II/hp/fe_collection.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/la_parallel_vector.h>

#include <deal.II/numerics/vector_tools.h>

#include <map>
#include <vector>

#include "../tests.h"


// Each component varies nonlinearly along its own coordinate direction so the
// tangential trace varies quadratically along every axis-aligned boundary edge.
class NonlinearBoundaryField : public Function<3>
{
public:
  NonlinearBoundaryField()
    : Function<3>(3)
  {}

  double
  value(const Point<3> &p, const unsigned int component) const override
  {
    if (component == 0)
      return 1.0 + 1.3 * p[0] * p[0] + 2.0 * p[1] + 3.0 * p[2] * p[2];
    else if (component == 1)
      return -0.5 + 1.5 * p[0] + 1.1 * p[1] * p[1] - 0.8 * p[2];
    else
      return 0.7 - 1.2 * p[0] * p[0] + 0.9 * p[1] + 1.4 * p[2] * p[2];
  }
};


double
max_local_tangential_jump(const DoFHandler<3>                              &dh,
                          const LinearAlgebra::distributed::Vector<double> &u)
{
  const MappingQ1<3> mapping;
  const QGauss<2>    qf(4);
  double             local_max = 0.0;

  for (const auto &cell : dh.active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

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
                  va[d] += u[dofs_a[i]] * fv_a.shape_value_component(i, q, d);
              for (unsigned int i = 0; i < dofs_b.size(); ++i)
                for (unsigned int d = 0; d < 3; ++d)
                  vb[d] += u[dofs_b[i]] * fv_b.shape_value_component(i, q, d);

              local_max =
                std::max(local_max, cross_product_3d(n, va - vb).norm());
            }
        }
    }

  return Utilities::MPI::max(local_max, dh.get_mpi_communicator());
}


struct LiftingResult
{
  double                                      max_jump;
  std::map<CellId, std::vector<Tensor<1, 3>>> cell_qp_values;
};


LiftingResult
compute_lifting(const MPI_Comm comm,
                const bool     h_hanging,
                const bool     hanging_first)
{
  parallel::shared::Triangulation<3> tria(comm,
                                          ::dealii::Triangulation<3>::none,
                                          /*allow_artificial_cells=*/true);
  GridGenerator::subdivided_hyper_cube(tria, 3);

  const double cutoff = 2.0 / 3.0;
  if (h_hanging)
    {
      for (const auto &cell : tria.active_cell_iterators())
        if (cell->center()[0] > cutoff && cell->center()[1] > cutoff &&
            cell->center()[2] > cutoff)
          cell->set_refine_flag();
      tria.execute_coarsening_and_refinement();
    }

  hp::FECollection<3> fes;
  fes.push_back(FE_Nedelec<3>(0));
  fes.push_back(FE_Nedelec<3>(1));

  DoFHandler<3> dh(tria);
  for (const auto &cell : dh.active_cell_iterators())
    if (cell->is_locally_owned())
      {
        if (!h_hanging && cell->center()[0] > cutoff &&
            cell->center()[1] > cutoff && cell->center()[2] > cutoff)
          cell->set_active_fe_index(1);
        else
          cell->set_active_fe_index(0);
      }
  dh.distribute_dofs(fes);

  const IndexSet owned    = dh.locally_owned_dofs();
  const IndexSet relevant = DoFTools::extract_locally_relevant_dofs(dh);

  AffineConstraints<double>    constraints(owned, relevant);
  const NonlinearBoundaryField bdr_fn;
  if (hanging_first)
    {
      DoFTools::make_hanging_node_constraints(dh, constraints);
      VectorTools::project_boundary_values_curl_conforming_l2(
        dh, 0, bdr_fn, 0, constraints);
    }
  else
    {
      VectorTools::project_boundary_values_curl_conforming_l2(
        dh, 0, bdr_fn, 0, constraints);
      DoFTools::make_hanging_node_constraints(dh, constraints);
    }

  constraints.make_consistent_in_parallel(owned, relevant, comm);
  if (hanging_first)
    AssertThrow(constraints.is_consistent_in_parallel(
                  Utilities::MPI::all_gather(comm, owned),
                  DoFTools::extract_locally_active_dofs(dh),
                  comm),
                ExcMessage("Constraints not consistent in parallel"));

  LinearAlgebra::distributed::Vector<double> lifting(owned, relevant, comm);
  lifting = 0.0;
  constraints.distribute(lifting);
  lifting.update_ghost_values();

  LiftingResult result;
  result.max_jump = max_local_tangential_jump(dh, lifting);

  const MappingQ1<3>               mapping;
  const QGauss<3>                  quad(3);
  const FEValuesExtractors::Vector vec(0);
  for (const auto &cell : dh.active_cell_iterators())
    if (cell->is_locally_owned())
      {
        FEValues<3> fv(mapping, cell->get_fe(), quad, update_values);
        fv.reinit(cell);
        std::vector<Tensor<1, 3>> vals(quad.size());
        fv[vec].get_function_values(lifting, vals);
        result.cell_qp_values.emplace(cell->id(), std::move(vals));
      }

  return result;
}


void
run_case(const bool h_hanging, const std::string &label)
{
  const MPI_Comm comm = MPI_COMM_WORLD;

  const LiftingResult mpi_res =
    compute_lifting(comm, h_hanging, /*hanging_first=*/true);
  AssertThrow(mpi_res.max_jump < 1e-12,
              ExcMessage(
                "Non-conforming boundary lifting in " + label +
                ": max tangential jump = " + std::to_string(mpi_res.max_jump)));

  // Compare pointwise on every locally owned cell against a single-rank
  // reference to prove exact MPI partition independence.
  const LiftingResult ref_res =
    compute_lifting(MPI_COMM_SELF, h_hanging, /*hanging_first=*/true);
  double local_max_diff = 0.0;
  for (const auto &[cid, vals] : mpi_res.cell_qp_values)
    {
      const auto &ref_vals = ref_res.cell_qp_values.at(cid);
      AssertThrow(vals.size() == ref_vals.size(), ExcInternalError());
      for (unsigned int q = 0; q < vals.size(); ++q)
        local_max_diff =
          std::max(local_max_diff, (vals[q] - ref_vals[q]).norm());
    }
  const double max_diff = Utilities::MPI::max(local_max_diff, comm);
  AssertThrow(max_diff < 1e-12,
              ExcMessage("Partition-dependent lifting in " + label +
                         ": max pointwise diff = " + std::to_string(max_diff)));

  // Negative control on a single rank: reversing the call order must produce a
  // measurable tangential jump for this edge-varying boundary field.
  if (Utilities::MPI::this_mpi_process(comm) == 0)
    {
      const LiftingResult bad_res =
        compute_lifting(MPI_COMM_SELF, h_hanging, /*hanging_first=*/false);
      AssertThrow(bad_res.max_jump > 1e-3,
                  ExcMessage("Negative control in " + label +
                             " did not exhibit tangential jump: " +
                             std::to_string(bad_res.max_jump)));
      deallog << label << ": OK" << std::endl;
    }
}


int
main(int argc, char *argv[])
{
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  if (Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) == 0)
    initlog();

  run_case(true, "h_hanging_boundary");
  run_case(false, "p_mixed_order_boundary");
}
