// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2018 - 2024 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

// this is a template for matrix-vector products with face integration (DG
// case, symmetric interior penalty + Nitsche) on different kinds of meshes
// (Cartesian, general, with and without hanging nodes). It also tests the
// multithreading in case it was enabled

#include <deal.II/base/logstream.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/matrix_free.h>

#include <deal.II/numerics/vector_tools.h>

#include <iostream>

#include "../tests.h"

#include "../laplace_interior_penalty.h"


// forward declare this function. will be implemented in .cc files
template <int dim, int fe_degree>
void
test();



template <int dim,
          int fe_degree,
          int n_q_points_1d            = fe_degree + 1,
          typename number              = double,
          typename VectorType          = Vector<number>,
          int n_components             = 1,
          typename VectorizedArrayType = VectorizedArray<number>>
class MatrixFreeTest
{
public:
  MatrixFreeTest(const MatrixFree<dim, number, VectorizedArrayType> &data)
    : data(data)
  {}

  void
  vmult(VectorType &dst, const VectorType &src) const
  {
    dst = 0;
    data.loop(&MatrixFreeTest::local_apply,
              &MatrixFreeTest::local_apply_face,
              &MatrixFreeTest::local_apply_boundary_face,
              this,
              dst,
              src);
  }

  void
  manual_loop_vmult(VectorType &dst, const VectorType &src) const
  {
    src.update_ghost_values();
    dst = 0;
    local_apply(data, dst, src, std::make_pair(0, data.n_cell_batches()));
    local_apply_face(data,
                     dst,
                     src,
                     std::make_pair(0, data.n_inner_face_batches()));
    local_apply_boundary_face(data,
                              dst,
                              src,
                              std::make_pair(data.n_inner_face_batches(),
                                             data.n_inner_face_batches() +
                                               data.n_boundary_face_batches()));
    local_apply_face(data,
                     dst,
                     src,
                     std::make_pair(data.n_inner_face_batches() +
                                      data.n_boundary_face_batches(),
                                    data.n_inner_face_batches() +
                                      data.n_boundary_face_batches() +
                                      data.n_ghost_inner_face_batches()));
  }

private:
  void
  local_apply(const MatrixFree<dim, number, VectorizedArrayType> &data,
              VectorType                                         &dst,
              const VectorType                                   &src,
              const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    FEEvaluation<dim,
                 fe_degree,
                 n_q_points_1d,
                 n_components,
                 number,
                 VectorizedArrayType>
      phi(data);

    for (unsigned int cell = cell_range.first; cell < cell_range.second; ++cell)
      {
        phi.reinit(cell);
        phi.read_dof_values(src);
        phi.evaluate(EvaluationFlags::gradients);
        for (unsigned int q = 0; q < phi.n_q_points; ++q)
          phi.submit_gradient(phi.get_gradient(q), q);
        phi.integrate(EvaluationFlags::gradients);
        phi.distribute_local_to_global(dst);
      }
  }

  void
  local_apply_face(
    const MatrixFree<dim, number, VectorizedArrayType> &data,
    VectorType                                         &dst,
    const VectorType                                   &src,
    const std::pair<unsigned int, unsigned int>        &face_range) const
  {
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      fe_eval(data, true);
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      fe_eval_neighbor(data, false);
    using value_type =
      typename FEFaceEvaluation<dim,
                                fe_degree,
                                n_q_points_1d,
                                n_components,
                                number,
                                VectorizedArrayType>::value_type;
    const int actual_degree = data.get_dof_handler().get_fe().degree;

    for (unsigned int face = face_range.first; face < face_range.second; ++face)
      {
        fe_eval.reinit(face);
        fe_eval_neighbor.reinit(face);

        fe_eval.read_dof_values(src);
        fe_eval.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);
        fe_eval_neighbor.read_dof_values(src);
        fe_eval_neighbor.evaluate(EvaluationFlags::values |
                                  EvaluationFlags::gradients);
        VectorizedArrayType sigmaF =
          (std::abs((fe_eval.normal_vector(0) *
                     fe_eval.inverse_jacobian(0))[dim - 1]) +
           std::abs((fe_eval.normal_vector(0) *
                     fe_eval_neighbor.inverse_jacobian(0))[dim - 1])) *
          (number)(std::max(actual_degree, 1) * (actual_degree + 1.0));

        for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
          {
            value_type average_value =
              (fe_eval.get_value(q) - fe_eval_neighbor.get_value(q)) *
              make_vectorized_array<number, VectorizedArrayType::size()>(0.5);
            value_type average_valgrad =
              fe_eval.get_normal_derivative(q) +
              fe_eval_neighbor.get_normal_derivative(q);
            average_valgrad =
              average_value * sigmaF -
              average_valgrad *
                make_vectorized_array<number, VectorizedArrayType::size()>(0.5);
            fe_eval.submit_normal_derivative(-average_value, q);
            fe_eval_neighbor.submit_normal_derivative(-average_value, q);
            fe_eval.submit_value(average_valgrad, q);
            fe_eval_neighbor.submit_value(-average_valgrad, q);
          }
        fe_eval.integrate(EvaluationFlags::values | EvaluationFlags::gradients);
        fe_eval.distribute_local_to_global(dst);
        fe_eval_neighbor.integrate(EvaluationFlags::values |
                                   EvaluationFlags::gradients);
        fe_eval_neighbor.distribute_local_to_global(dst);
      }
  }


  void
  local_apply_boundary_face(
    const MatrixFree<dim, number, VectorizedArrayType> &data,
    VectorType                                         &dst,
    const VectorType                                   &src,
    const std::pair<unsigned int, unsigned int>        &face_range) const
  {
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      fe_eval(data, true);
    using value_type =
      typename FEFaceEvaluation<dim,
                                fe_degree,
                                n_q_points_1d,
                                n_components,
                                number,
                                VectorizedArrayType>::value_type;
    const int actual_degree = data.get_dof_handler().get_fe().degree;
    for (unsigned int face = face_range.first; face < face_range.second; ++face)
      {
        fe_eval.reinit(face);
        fe_eval.read_dof_values(src);
        fe_eval.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);
        VectorizedArrayType sigmaF =
          2.0 *
          std::abs(
            (fe_eval.normal_vector(0) * fe_eval.inverse_jacobian(0))[dim - 1]) *
          number(std::max(actual_degree, 1) * (actual_degree + 1.0));

        for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
          {
            value_type average_value   = fe_eval.get_value(q);
            value_type average_valgrad = -fe_eval.get_normal_derivative(q);
            average_valgrad += average_value * sigmaF;
            fe_eval.submit_normal_derivative(-average_value, q);
            fe_eval.submit_value(average_valgrad, q);
          }

        fe_eval.integrate(EvaluationFlags::values | EvaluationFlags::gradients);
        fe_eval.distribute_local_to_global(dst);
      }
  }

  const MatrixFree<dim, number, VectorizedArrayType> &data;
};



// A variant class used in some of the tests that goes through the combined
// vector-access/evaluate routines that typically give better performance
template <int dim,
          int fe_degree,
          int n_q_points_1d            = fe_degree + 1,
          typename number              = double,
          typename VectorType          = Vector<number>,
          int n_components             = 1,
          typename VectorizedArrayType = VectorizedArray<number>>
class MatrixFreeVariant
{
public:
  MatrixFreeVariant(const MatrixFree<dim, number, VectorizedArrayType> &data,
                    const bool         zero_within_loop       = true,
                    const unsigned int start_vector_component = 0)
    : data(data)
    , zero_within_loop(zero_within_loop)
    , start_vector_component(start_vector_component)
  {}

  void
  vmult(VectorType &dst, const VectorType &src) const
  {
    if (!zero_within_loop)
      dst = 0;
    data.loop(&MatrixFreeVariant::local_apply,
              &MatrixFreeVariant::local_apply_face,
              &MatrixFreeVariant::local_apply_boundary_face,
              this,
              dst,
              src,
              zero_within_loop,
              MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::
                gradients,
              MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::
                gradients);
  }

  void
  vmult_add(VectorType &dst, const VectorType &src) const
  {
    data.loop(&MatrixFreeVariant::local_apply,
              &MatrixFreeVariant::local_apply_face,
              &MatrixFreeVariant::local_apply_boundary_face,
              this,
              dst,
              src,
              false,
              MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::
                gradients,
              MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::
                gradients);
  }

private:
  void
  local_apply(const MatrixFree<dim, number, VectorizedArrayType> &data,
              VectorType                                         &dst,
              const VectorType                                   &src,
              const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    FEEvaluation<dim,
                 fe_degree,
                 n_q_points_1d,
                 n_components,
                 number,
                 VectorizedArrayType>
      phi(data, 0, 0, start_vector_component);

    for (unsigned int cell = cell_range.first; cell < cell_range.second; ++cell)
      {
        phi.reinit(cell);
        phi.gather_evaluate(src, EvaluationFlags::gradients);
        for (unsigned int q = 0; q < phi.n_q_points; ++q)
          phi.submit_gradient(phi.get_gradient(q), q);
        phi.integrate_scatter(EvaluationFlags::gradients, dst);
      }
  }

  void
  local_apply_face(
    const MatrixFree<dim, number, VectorizedArrayType> &data,
    VectorType                                         &dst,
    const VectorType                                   &src,
    const std::pair<unsigned int, unsigned int>        &face_range) const
  {
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      fe_eval(data, true, 0, 0, start_vector_component);
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      fe_eval_neighbor(data, false, 0, 0, start_vector_component);
    using value_type =
      typename FEFaceEvaluation<dim,
                                fe_degree,
                                n_q_points_1d,
                                n_components,
                                number,
                                VectorizedArrayType>::value_type;
    const int actual_degree = data.get_dof_handler().get_fe().degree;

    for (unsigned int face = face_range.first; face < face_range.second; ++face)
      {
        fe_eval.reinit(face);
        fe_eval_neighbor.reinit(face);

        fe_eval.gather_evaluate(src,
                                EvaluationFlags::values |
                                  EvaluationFlags::gradients);
        fe_eval_neighbor.gather_evaluate(src,
                                         EvaluationFlags::values |
                                           EvaluationFlags::gradients);

        VectorizedArrayType sigmaF =
          (std::abs((fe_eval.normal_vector(0) *
                     fe_eval.inverse_jacobian(0))[dim - 1]) +
           std::abs((fe_eval.normal_vector(0) *
                     fe_eval_neighbor.inverse_jacobian(0))[dim - 1])) *
          (number)(std::max(actual_degree, 1) * (actual_degree + 1.0));

        for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
          {
            value_type average_value =
              (fe_eval.get_value(q) - fe_eval_neighbor.get_value(q)) *
              make_vectorized_array<number, VectorizedArrayType::size()>(0.5);
            value_type average_valgrad =
              fe_eval.get_normal_derivative(q) +
              fe_eval_neighbor.get_normal_derivative(q);
            average_valgrad =
              average_value * sigmaF -
              average_valgrad *
                make_vectorized_array<number, VectorizedArrayType::size()>(0.5);
            fe_eval.submit_normal_derivative(-average_value, q);
            fe_eval_neighbor.submit_normal_derivative(-average_value, q);
            fe_eval.submit_value(average_valgrad, q);
            fe_eval_neighbor.submit_value(-average_valgrad, q);
          }
        fe_eval.integrate_scatter(EvaluationFlags::values |
                                    EvaluationFlags::gradients,
                                  dst);
        fe_eval_neighbor.integrate_scatter(EvaluationFlags::values |
                                             EvaluationFlags::gradients,
                                           dst);
      }
  }

  void
  local_apply_boundary_face(
    const MatrixFree<dim, number, VectorizedArrayType> &data,
    VectorType                                         &dst,
    const VectorType                                   &src,
    const std::pair<unsigned int, unsigned int>        &face_range) const
  {
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      fe_eval(data, true, 0, 0, start_vector_component);
    using value_type =
      typename FEFaceEvaluation<dim,
                                fe_degree,
                                n_q_points_1d,
                                n_components,
                                number,
                                VectorizedArrayType>::value_type;
    const int actual_degree = data.get_dof_handler().get_fe().degree;
    for (unsigned int face = face_range.first; face < face_range.second; ++face)
      {
        fe_eval.reinit(face);
        fe_eval.gather_evaluate(src,
                                EvaluationFlags::values |
                                  EvaluationFlags::gradients);
        VectorizedArrayType sigmaF =
          std::abs(
            (fe_eval.normal_vector(0) * fe_eval.inverse_jacobian(0))[dim - 1]) *
          number(std::max(actual_degree, 1) * (actual_degree + 1.0)) * 2.0;

        for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
          {
            value_type average_value   = fe_eval.get_value(q);
            value_type average_valgrad = -fe_eval.get_normal_derivative(q);
            average_valgrad += average_value * sigmaF;
            fe_eval.submit_normal_derivative(-average_value, q);
            fe_eval.submit_value(average_valgrad, q);
          }

        fe_eval.integrate_scatter(EvaluationFlags::values |
                                    EvaluationFlags::gradients,
                                  dst);
      }
  }

  const MatrixFree<dim, number, VectorizedArrayType> &data;
  const bool                                          zero_within_loop;
  const unsigned int                                  start_vector_component;
};



template <int dim, int n_components, typename Number>
Tensor<1, n_components, Tensor<1, dim, Number>>
multiply_by_advection(const Tensor<1, dim, Number>          &advection,
                      const Tensor<1, n_components, Number> &values)
{
  Tensor<1, n_components, Tensor<1, dim, Number>> out;
  for (unsigned int c = 0; c < n_components; ++c)
    for (unsigned int d = 0; d < dim; ++d)
      out[c][d] = advection[d] * values[c];
  return out;
}



template <int dim, typename Number>
Tensor<1, dim, Number>
multiply_by_advection(const Tensor<1, dim, Number> &advection,
                      const Number                 &values)
{
  Tensor<1, dim, Number> out;
  for (unsigned int d = 0; d < dim; ++d)
    out[d] = advection[d] * values;
  return out;
}



// An implementation of matrix-free advection operator
template <int dim,
          int fe_degree,
          int n_q_points_1d            = fe_degree + 1,
          typename number              = double,
          typename VectorType          = Vector<number>,
          int n_components             = 1,
          typename VectorizedArrayType = VectorizedArray<number>>
class MatrixFreeAdvection
{
public:
  MatrixFreeAdvection(const MatrixFree<dim, number, VectorizedArrayType> &data,
                      const bool         zero_within_loop       = true,
                      const unsigned int start_vector_component = 0)
    : data(data)
    , zero_within_loop(zero_within_loop)
    , start_vector_component(start_vector_component)
  {
    for (unsigned int d = 0; d < dim; ++d)
      advection[d] = 0.4 + 0.12 * d;
  }

  void
  vmult(VectorType &dst, const VectorType &src) const
  {
    if (!zero_within_loop)
      dst = 0;
    data.loop(
      &MatrixFreeAdvection::local_apply,
      &MatrixFreeAdvection::local_apply_face,
      &MatrixFreeAdvection::local_apply_boundary_face,
      this,
      dst,
      src,
      zero_within_loop,
      MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::values,
      MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::values);
  }

  void
  vmult_add(VectorType &dst, const VectorType &src) const
  {
    data.loop(
      &MatrixFreeAdvection::local_apply,
      &MatrixFreeAdvection::local_apply_face,
      &MatrixFreeAdvection::local_apply_boundary_face,
      this,
      dst,
      src,
      false,
      MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::values,
      MatrixFree<dim, number, VectorizedArrayType>::DataAccessOnFaces::values);
  }

private:
  void
  local_apply(const MatrixFree<dim, number, VectorizedArrayType> &data,
              VectorType                                         &dst,
              const VectorType                                   &src,
              const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    FEEvaluation<dim,
                 fe_degree,
                 n_q_points_1d,
                 n_components,
                 number,
                 VectorizedArrayType>
      phi(data, 0, 0, start_vector_component);

    for (unsigned int cell = cell_range.first; cell < cell_range.second; ++cell)
      {
        phi.reinit(cell);
        phi.gather_evaluate(src, EvaluationFlags::values);
        for (unsigned int q = 0; q < phi.n_q_points; ++q)
          phi.submit_gradient(multiply_by_advection(advection,
                                                    phi.get_value(q)),
                              q);
        phi.integrate_scatter(EvaluationFlags::gradients, dst);
      }
  }

  void
  local_apply_face(
    const MatrixFree<dim, number, VectorizedArrayType> &data,
    VectorType                                         &dst,
    const VectorType                                   &src,
    const std::pair<unsigned int, unsigned int>        &face_range) const
  {
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      phi_m(data, true, 0, 0, start_vector_component);
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      phi_p(data, false, 0, 0, start_vector_component);
    using value_type =
      typename FEFaceEvaluation<dim,
                                fe_degree,
                                n_q_points_1d,
                                n_components,
                                number,
                                VectorizedArrayType>::value_type;

    for (unsigned int face = face_range.first; face < face_range.second; ++face)
      {
        phi_m.reinit(face);
        phi_m.gather_evaluate(src, EvaluationFlags::values);
        phi_p.reinit(face);
        phi_p.gather_evaluate(src, EvaluationFlags::values);

        for (unsigned int q = 0; q < phi_m.n_q_points; ++q)
          {
            value_type                u_minus = phi_m.get_value(q),
                                      u_plus  = phi_p.get_value(q);
            const VectorizedArrayType normal_times_advection =
              advection * phi_m.normal_vector(q);
            const value_type flux_times_normal =
              make_vectorized_array<number, VectorizedArrayType::size()>(0.5) *
              ((u_minus + u_plus) * normal_times_advection +
               std::abs(normal_times_advection) * (u_minus - u_plus));
            phi_m.submit_value(-flux_times_normal, q);
            phi_p.submit_value(flux_times_normal, q);
          }

        phi_m.integrate_scatter(EvaluationFlags::values, dst);
        phi_p.integrate_scatter(EvaluationFlags::values, dst);
      }
  }

  void
  local_apply_boundary_face(
    const MatrixFree<dim, number, VectorizedArrayType> &data,
    VectorType                                         &dst,
    const VectorType                                   &src,
    const std::pair<unsigned int, unsigned int>        &face_range) const
  {
    FEFaceEvaluation<dim,
                     fe_degree,
                     n_q_points_1d,
                     n_components,
                     number,
                     VectorizedArrayType>
      fe_eval(data, true, 0, 0, start_vector_component);
    using value_type =
      typename FEFaceEvaluation<dim,
                                fe_degree,
                                n_q_points_1d,
                                n_components,
                                number,
                                VectorizedArrayType>::value_type;
    value_type u_plus = {};
    for (unsigned int d = 0; d < n_components; ++d)
      u_plus[d] = 1.3;

    for (unsigned int face = face_range.first; face < face_range.second; ++face)
      {
        fe_eval.reinit(face);
        fe_eval.gather_evaluate(src, EvaluationFlags::values);

        for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
          {
            value_type                u_minus = fe_eval.get_value(q);
            const VectorizedArrayType normal_times_advection =
              advection * fe_eval.normal_vector(q);
            const value_type flux_times_normal =
              make_vectorized_array<number, VectorizedArrayType::size()>(0.5) *
              ((u_minus + u_plus) * normal_times_advection +
               std::abs(normal_times_advection) * (u_minus - u_plus));
            fe_eval.submit_value(-flux_times_normal, q);
          }

        fe_eval.integrate_scatter(EvaluationFlags::values, dst);
      }
  }

  const MatrixFree<dim, number, VectorizedArrayType> &data;
  const bool                                          zero_within_loop;
  const unsigned int                                  start_vector_component;
  Tensor<1, dim, VectorizedArrayType>                 advection;
};



// Reference matrix of the interior penalty discretization of the Laplacian.
// On non-Cartesian meshes, the penalty parameter is computed from the
// Jacobian, as the matrix-free operators above do.
namespace ReferenceMatrix
{
  template <int dim>
  double
  normal_volume_fraction(const FEValuesBase<dim> &fe,
                         const unsigned int       face_no,
                         const Tensor<1, dim>    &normal)
  {
    const Tensor<2, dim> inverse_jacobian =
      transpose(fe.jacobian(0).covariant_form());
    return std::abs(
      inverse_jacobian[GeometryInfo<dim>::unit_normal_direction[face_no]] *
      normal);
  }



  template <int dim>
  void
  assemble(const Mapping<dim>    &mapping,
           const DoFHandler<dim> &dof,
           const unsigned int     n_q_points_1d,
           SparseMatrix<double>  &matrix)
  {
    using Iterator            = typename DoFHandler<dim>::active_cell_iterator;
    const unsigned int degree = dof.get_fe().tensor_degree();
    // As in the original MeshWorker implementation, zero quadrature points
    // mean (degree + 1) points per direction.
    const unsigned int n_q_points =
      (n_q_points_1d > 0) ? n_q_points_1d : degree + 1;

    LaplaceInteriorPenalty::assemble_matrix<dim>(
      mapping,
      dof,
      QGauss<dim>(n_q_points),
      QGauss<dim - 1>(n_q_points),
      update_jacobians,
      [degree](const Iterator &,
               const unsigned int       face_no,
               const FEValuesBase<dim> &fe) {
        return normal_volume_fraction(fe, face_no, fe.normal_vector(0)) *
               std::max(1U, degree) * (degree + 1.0);
      },
      [degree](const Iterator &,
               const unsigned int face_no,
               const Iterator &,
               const unsigned int       nface_no,
               const FEValuesBase<dim> &fe1,
               const FEValuesBase<dim> &fe2) {
        return 0.5 *
               (normal_volume_fraction(fe1, face_no, fe1.normal_vector(0)) +
                normal_volume_fraction(fe2, nface_no, fe1.normal_vector(0))) *
               std::max(1U, degree) * (degree + 1.0);
      },
      matrix);
  }
} // namespace ReferenceMatrix



template <int dim,
          int fe_degree,
          int n_q_points_1d,
          typename number,
          typename VectorizedArrayType = VectorizedArray<number>>
void
do_test(const DoFHandler<dim>           &dof,
        const AffineConstraints<double> &constraints,
        const bool                       also_test_parallel = false)
{
  if (std::is_same_v<number, float> == true)
    deallog.push("float");

  deallog << "Testing " << dof.get_fe().get_name();
  deallog << std::endl;
  // std::cout << "Number of cells: " <<
  // dof.get_triangulation().n_active_cells() << std::endl; std::cout << "Number
  // of degrees of freedom: " << dof.n_dofs() << std::endl; std::cout << "Number
  // of constraints: " << constraints.n_constraints() << std::endl;

  MappingQ<dim> mapping(dof.get_fe().degree + 1);

  Vector<number> in(dof.n_dofs()), out(dof.n_dofs());
  Vector<number> out_dist(out);

  // Set random seed for reproducibility
  Testing::srand(42);
  for (unsigned int i = 0; i < dof.n_dofs(); ++i)
    {
      if (constraints.is_constrained(i))
        continue;
      const double entry = Testing::rand() / (double)RAND_MAX;
      in(i)              = entry;
    }

  // assemble the reference sparse matrix
  SparsityPattern      sparsity;
  SparseMatrix<double> matrix;
  {
    DynamicSparsityPattern d_sparsity(dof.n_dofs());
    DoFTools::make_flux_sparsity_pattern(dof, d_sparsity);
    sparsity.copy_from(d_sparsity);
  }
  matrix.reinit(sparsity);
  ReferenceMatrix::assemble(mapping, dof, n_q_points_1d, matrix);

  matrix.vmult(out, in);

  // zero constrained dofs
  for (unsigned int i = 0; i < dof.n_dofs(); ++i)
    if (constraints.is_constrained(i))
      out(i) = 0;

  MatrixFree<dim, number, VectorizedArrayType> mf_data;
  const QGauss<1> quad(n_q_points_1d > 0 ? n_q_points_1d :
                                           dof.get_fe().degree + 1);
  typename MatrixFree<dim, number, VectorizedArrayType>::AdditionalData data;
  data.tasks_parallel_scheme =
    MatrixFree<dim, number, VectorizedArrayType>::AdditionalData::none;
  data.tasks_block_size = 3;
  data.mapping_update_flags_inner_faces =
    (update_gradients | update_JxW_values);
  data.mapping_update_flags_boundary_faces =
    (update_gradients | update_JxW_values);

  mf_data.reinit(mapping, dof, constraints, quad, data);

  MatrixFreeTest<dim,
                 fe_degree,
                 n_q_points_1d,
                 number,
                 Vector<number>,
                 1,
                 VectorizedArrayType>
    mf(mf_data);
  mf.vmult(out_dist, in);

  out_dist -= out;
  const double diff_norm = out_dist.linfty_norm() / out.linfty_norm();
  deallog << "Norm of difference:          " << diff_norm << std::endl;

  if (also_test_parallel)
    {
      mf_data.clear();
      data.tasks_parallel_scheme =
        MatrixFree<dim, number, VectorizedArrayType>::AdditionalData::
          partition_partition;
      mf_data.reinit(mapping, dof, constraints, quad, data);

      MatrixFreeTest<dim,
                     fe_degree,
                     n_q_points_1d,
                     number,
                     Vector<number>,
                     1,
                     VectorizedArrayType>
        mf(mf_data);
      mf.vmult(out_dist, in);
      out_dist -= out;

      const double diff_norm = out_dist.linfty_norm() / out.linfty_norm();
      deallog << "Norm of difference parallel: " << diff_norm << std::endl;
    }
  deallog << std::endl;

  if (std::is_same_v<number, float> == true)
    deallog.pop();
}



#ifdef DEAL_II_WITH_MPI
int
main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi_init(argc,
                                            argv,
                                            testing_max_num_threads());
  mpi_initlog();
#else
int
main(int argc, char **argv)
{
  initlog();
#endif
  deallog << std::setprecision(3);

  {
    deallog.push("2d");
    test<2, 1>();
    test<2, 2>();
    deallog.pop();
    deallog.push("3d");
    test<3, 1>();
    test<3, 2>();
    deallog.pop();
  }
}
