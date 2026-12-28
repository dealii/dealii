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



// Compare host and portable operator actions with general affine constraints
// from a no-normal-flux condition on a curved boundary.
// Independent boundary values are nonzero.

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/la_parallel_vector.h>

#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/portable_fe_evaluation.h>
#include <deal.II/matrix_free/portable_matrix_free.h>
#include <deal.II/matrix_free/tools.h>

#include <deal.II/numerics/vector_tools.h>

#include "../tests.h"


template <int dim, int fe_degree, int n_components, typename Number>
class ElasticityOperatorLocal
{
public:
  DEAL_II_HOST_DEVICE void
  operator()(const typename Portable::MatrixFree<dim, Number>::Data *data,
             const Portable::DeviceVector<Number>                   &src,
             Portable::DeviceVector<Number>                         &dst) const
  {
    Portable::FEEvaluation<dim, fe_degree, fe_degree + 1, n_components, Number>
      phi(data);
    phi.read_dof_values(src);
    phi.evaluate(EvaluationFlags::gradients);
    data->for_each_quad_point(
      [&](const int &q_point) { (*this)(&phi, q_point); });
    phi.integrate(EvaluationFlags::gradients);
    phi.distribute_local_to_global(dst);
  }

  DEAL_II_HOST_DEVICE void
  operator()(
    Portable::FEEvaluation<dim, fe_degree, fe_degree + 1, n_components, Number>
             *phi,
    const int q) const
  {
    const auto gradient = phi->get_gradient(q);
    phi->submit_gradient(gradient + transpose(gradient), q);
  }

  static const unsigned int n_q_points = Utilities::pow(fe_degree + 1, dim);
};



template <int dim, int fe_degree, int n_components>
void
test()
{
  using Number = double;

  Triangulation<dim> tria;
  GridGenerator::hyper_shell(
    tria, Point<dim>(), 0.5, 1., dim == 2 ? 12 : 96, true);

  const FESystem<dim> fe(FE_Q<dim>{fe_degree}, n_components);
  DoFHandler<dim>     dof_handler(tria);
  dof_handler.distribute_dofs(fe);

  const MappingQ<dim> mapping(2);
  const QGauss<1>     quadrature(fe_degree + 1);

  AffineConstraints<Number> constraints;
  VectorTools::compute_no_normal_flux_constraints(
    dof_handler, 0, {1}, constraints, mapping);
  constraints.close();

  std::vector<types::global_dof_index> masters;
  for (const auto &line : constraints.get_lines())
    if ((dim == 2 && line.entries.size() == 1 &&
         line.entries[0].second < -1e-10 &&
         line.entries[0].second > -1. + 1e-10) ||
        (dim == 3 && line.entries.size() == 2))
      {
        for (const auto &entry : line.entries)
          masters.push_back(entry.first);
        break;
      }
  AssertThrow(!masters.empty(), ExcInternalError());

  // MatrixFree on the host
  MatrixFree<dim, Number>                          mf_host;
  typename MatrixFree<dim, Number>::AdditionalData data_host;
  data_host.mapping_update_flags = update_gradients;
  mf_host.reinit(mapping, dof_handler, constraints, quadrature, data_host);

  using HostVector =
    LinearAlgebra::distributed::Vector<Number, MemorySpace::Host>;
  HostVector src_host, dst_host;
  mf_host.initialize_dof_vector(src_host);
  mf_host.initialize_dof_vector(dst_host);

  // Only independent DoFs carry input values.
  for (unsigned int i = 0; i < src_host.locally_owned_size(); ++i)
    src_host.local_element(i) =
      constraints.is_constrained(i) ? 0. : 0.5 + std::sin(double(i));

  const std::function<void(const MatrixFree<dim, Number> &,
                           HostVector &,
                           const HostVector &,
                           const std::pair<unsigned int, unsigned int> &)>
    local_apply = [](const MatrixFree<dim, Number>               &data,
                     HostVector                                  &dst,
                     const HostVector                            &src,
                     const std::pair<unsigned int, unsigned int> &range) {
      FEEvaluation<dim, fe_degree, fe_degree + 1, n_components, Number> phi(
        data);
      for (unsigned int cell = range.first; cell < range.second; ++cell)
        {
          phi.reinit(cell);
          phi.read_dof_values(src);
          phi.evaluate(EvaluationFlags::gradients);
          for (const unsigned int q : phi.quadrature_point_indices())
            {
              const auto gradient = phi.get_gradient(q);
              phi.submit_gradient(gradient + transpose(gradient), q);
            }
          phi.integrate(EvaluationFlags::gradients);
          phi.distribute_local_to_global(dst);
        }
    };
  mf_host.cell_loop(local_apply, dst_host, src_host, true);

  // Portable::MatrixFree
  Portable::MatrixFree<dim, Number>                          mf_device;
  typename Portable::MatrixFree<dim, Number>::AdditionalData data_device;
  data_device.mapping_update_flags = update_JxW_values | update_gradients;
  mf_device.reinit(mapping, dof_handler, constraints, quadrature, data_device);

  LinearAlgebra::distributed::Vector<Number, MemorySpace::Default> src_device,
    dst_device;
  mf_device.initialize_dof_vector(src_device);
  mf_device.initialize_dof_vector(dst_device);

  LinearAlgebra::ReadWriteVector<Number> rw(dof_handler.locally_owned_dofs());
  rw.import_elements(src_host, VectorOperation::insert);
  src_device.import_elements(rw, VectorOperation::insert);

  mf_device.cell_loop(
    ElasticityOperatorLocal<dim, fe_degree, n_components, Number>(),
    src_device,
    dst_device);

  rw.import_elements(dst_device, VectorOperation::insert);
  for (const auto i : dof_handler.locally_owned_dofs())
    dst_host(i) -= rw(i);

  const double error = dst_host.linfty_norm();

  // Compare the diagonal on the masters of a general affine constraint with
  // host applications to unit vectors. The symmetric gradient couples
  // components.
  MatrixFreeTools::
    compute_diagonal<dim, fe_degree, fe_degree + 1, n_components, Number>(
      mf_device,
      dst_device,
      ElasticityOperatorLocal<dim, fe_degree, n_components, Number>(),
      EvaluationFlags::gradients,
      EvaluationFlags::gradients);
  rw.import_elements(dst_device, VectorOperation::insert);
  for (const auto master : masters)
    {
      src_host         = 0.;
      src_host(master) = 1.;
      mf_host.cell_loop(local_apply, dst_host, src_host, true);
      AssertThrow(std::abs(dst_host(master) - rw(master)) < 1e-12,
                  ExcMessage("Incorrect diagonal on a master DoF"));
    }

  deallog << "dim=" << dim << " degree=" << fe_degree
          << " n_components=" << n_components << ": "
          << (error < 1e-12 ? std::string("OK") :
                              "error " + std::to_string(error))
          << std::endl;
}



int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_init(argc, argv, 1);
  initlog();

  test<2, 2, 2>();
  test<3, 2, 3>();
}
