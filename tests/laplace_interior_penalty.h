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

#ifndef dealii_tests_laplace_interior_penalty_h
#define dealii_tests_laplace_interior_penalty_h

// Assembly of the symmetric interior penalty discretization of the Laplace
// operator for tests that need such a matrix, for example as a reference for
// matrix-free operators or as a test matrix for preconditioners.
//
// The local matrices are the ones of the deprecated functions
// LocalIntegrators::Laplace::cell_matrix(), nitsche_matrix(), ip_matrix(),
// and compute_penalty() that these tests used together with the deprecated
// MeshWorker::integration_loop(). The global matrix is assembled with
// MeshWorker::mesh_loop().

#include <deal.II/base/geometry_info.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_interface_values.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping.h>

#include <deal.II/lac/full_matrix.h>

#include <deal.II/meshworker/mesh_loop.h>
#include <deal.II/meshworker/scratch_data.h>

#include <cmath>
#include <functional>
#include <vector>


namespace LaplaceInteriorPenalty
{
  using namespace dealii;

  /**
   * The cell matrix of the Laplacian, $\int \nabla \phi_j \cdot \nabla
   * \phi_i$, summed over all components.
   */
  template <int dim>
  void
  cell_matrix(FullMatrix<double> &M, const FEValuesBase<dim> &fe)
  {
    const unsigned int n_dofs       = fe.dofs_per_cell;
    const unsigned int n_components = fe.get_fe().n_components();

    for (unsigned int k = 0; k < fe.n_quadrature_points; ++k)
      {
        const double dx = fe.JxW(k);
        for (unsigned int i = 0; i < n_dofs; ++i)
          {
            double Mii = 0.0;
            for (unsigned int d = 0; d < n_components; ++d)
              Mii += dx * (fe.shape_grad_component(i, k, d) *
                           fe.shape_grad_component(i, k, d));

            M(i, i) += Mii;

            for (unsigned int j = i + 1; j < n_dofs; ++j)
              {
                double Mij = 0.0;
                for (unsigned int d = 0; d < n_components; ++d)
                  Mij += dx * (fe.shape_grad_component(j, k, d) *
                               fe.shape_grad_component(i, k, d));

                M(i, j) += Mij;
                M(j, i) += Mij;
              }
          }
      }
  }



  /**
   * The boundary matrix of Nitsche's method for homogeneous Dirichlet
   * boundary conditions with the given penalty parameter.
   */
  template <int dim>
  void
  nitsche_matrix(FullMatrix<double>      &M,
                 const FEValuesBase<dim> &fe,
                 const double             penalty)
  {
    const unsigned int n_dofs = fe.dofs_per_cell;
    const unsigned int n_comp = fe.get_fe().n_components();

    for (unsigned int k = 0; k < fe.n_quadrature_points; ++k)
      {
        const double          dx = fe.JxW(k);
        const Tensor<1, dim> &n  = fe.normal_vector(k);
        for (unsigned int i = 0; i < n_dofs; ++i)
          for (unsigned int j = 0; j < n_dofs; ++j)
            for (unsigned int d = 0; d < n_comp; ++d)
              M(i, j) += dx * (2. * fe.shape_value_component(i, k, d) *
                                 penalty * fe.shape_value_component(j, k, d) -
                               (n * fe.shape_grad_component(i, k, d)) *
                                 fe.shape_value_component(j, k, d) -
                               (n * fe.shape_grad_component(j, k, d)) *
                                 fe.shape_value_component(i, k, d));
      }
  }



  /**
   * The four face matrices of the interior penalty method on a face between
   * two cells: M11 couples test and trial functions of the first cell, M12
   * test functions of the first cell with trial functions of the second
   * cell, M21 the other way around, and M22 those of the second cell.
   */
  template <int dim>
  void
  ip_matrix(FullMatrix<double>      &M11,
            FullMatrix<double>      &M12,
            FullMatrix<double>      &M21,
            FullMatrix<double>      &M22,
            const FEValuesBase<dim> &fe1,
            const FEValuesBase<dim> &fe2,
            const double             penalty)
  {
    const unsigned int n_dofs = fe1.dofs_per_cell;

    for (unsigned int k = 0; k < fe1.n_quadrature_points; ++k)
      {
        const double          dx = fe1.JxW(k);
        const Tensor<1, dim> &n  = fe1.normal_vector(k);
        for (unsigned int d = 0; d < fe1.get_fe().n_components(); ++d)
          for (unsigned int i = 0; i < n_dofs; ++i)
            for (unsigned int j = 0; j < n_dofs; ++j)
              {
                const double vi   = fe1.shape_value_component(i, k, d);
                const double dnvi = n * fe1.shape_grad_component(i, k, d);
                const double ve   = fe2.shape_value_component(i, k, d);
                const double dnve = n * fe2.shape_grad_component(i, k, d);
                const double ui   = fe1.shape_value_component(j, k, d);
                const double dnui = n * fe1.shape_grad_component(j, k, d);
                const double ue   = fe2.shape_value_component(j, k, d);
                const double dnue = n * fe2.shape_grad_component(j, k, d);
                M11(i, j) +=
                  dx * (-.5 * dnvi * ui - .5 * dnui * vi + penalty * ui * vi);
                M12(i, j) +=
                  dx * (.5 * dnvi * ue - .5 * dnue * vi - penalty * vi * ue);
                M21(i, j) +=
                  dx * (-.5 * dnve * ui + .5 * dnui * ve - penalty * ui * ve);
                M22(i, j) +=
                  dx * (.5 * dnve * ue + .5 * dnue * ve + penalty * ue * ve);
              }
      }
  }



  /**
   * The penalty parameter on the face between face @p face_no_1 of
   * @p cell_1 and face @p face_no_2 of @p cell_2 (which is the same cell and
   * face on the boundary), for polynomial degrees @p deg1 and @p deg2. On
   * multigrid levels, the penalty of the first cell is doubled on faces
   * between a refined and an unrefined cell.
   */
  template <typename CellIterator>
  double
  compute_penalty(const CellIterator &cell_1,
                  const unsigned int  face_no_1,
                  const CellIterator &cell_2,
                  const unsigned int  face_no_2,
                  const unsigned int  deg1,
                  const unsigned int  deg2)
  {
    constexpr int      dim = CellIterator::AccessorType::dimension;
    const unsigned int normal1 =
      GeometryInfo<dim>::unit_normal_direction[face_no_1];
    const unsigned int normal2 =
      GeometryInfo<dim>::unit_normal_direction[face_no_2];
    const unsigned int deg1sq = (deg1 == 0) ? 1 : deg1 * (deg1 + 1);
    const unsigned int deg2sq = (deg2 == 0) ? 1 : deg2 * (deg2 + 1);

    double       penalty1 = deg1sq / cell_1->extent_in_direction(normal1);
    const double penalty2 = deg2sq / cell_2->extent_in_direction(normal2);
    if (cell_1->has_children() != cell_2->has_children())
      penalty1 *= 2;
    return 0.5 * (penalty1 + penalty2);
  }



  struct FaceCopyData
  {
    FullMatrix<double>                   matrix_11;
    FullMatrix<double>                   matrix_12;
    FullMatrix<double>                   matrix_21;
    FullMatrix<double>                   matrix_22;
    std::vector<types::global_dof_index> dof_indices_1;
    std::vector<types::global_dof_index> dof_indices_2;
  };

  struct CopyData
  {
    FullMatrix<double>                   cell_matrix;
    std::vector<types::global_dof_index> dof_indices;
    std::vector<FaceCopyData>            face_data;
  };



  /**
   * Assemble the interior penalty matrix on the active cells of @p dof into
   * @p matrix with MeshWorker::mesh_loop(). @p boundary_penalty returns the
   * penalty parameter on a boundary face given the cell, the face number and
   * the FEFaceValues on it; @p face_penalty the one on an interior face
   * given both cells, both face numbers and the FEFaceValuesBase objects on
   * both sides.
   */
  template <int dim, typename MatrixType>
  void
  assemble_matrix(const Mapping<dim>            &mapping,
                  const DoFHandler<dim>         &dof,
                  const Quadrature<dim>         &cell_quadrature,
                  const Quadrature<dim - 1>     &face_quadrature,
                  const UpdateFlags              update_flags,
                  const std::function<double(
                    const typename DoFHandler<dim>::active_cell_iterator &,
                    const unsigned int,
                    const FEValuesBase<dim> &)> &boundary_penalty,
                  const std::function<double(
                    const typename DoFHandler<dim>::active_cell_iterator &,
                    const unsigned int,
                    const typename DoFHandler<dim>::active_cell_iterator &,
                    const unsigned int,
                    const FEValuesBase<dim> &,
                    const FEValuesBase<dim> &)> &face_penalty,
                  MatrixType                    &matrix)
  {
    using Iterator = typename DoFHandler<dim>::active_cell_iterator;

    MeshWorker::ScratchData<dim> sample_scratch_data(
      mapping,
      dof.get_fe(),
      cell_quadrature,
      update_flags | update_values | update_gradients | update_JxW_values,
      face_quadrature,
      update_flags | update_values | update_gradients | update_JxW_values |
        update_normal_vectors);

    const auto cell_worker = [&](const Iterator               &cell,
                                 MeshWorker::ScratchData<dim> &scratch_data,
                                 CopyData                     &copy_data) {
      const FEValues<dim> &fe_values = scratch_data.reinit(cell);
      const unsigned int   n_dofs    = fe_values.dofs_per_cell;
      copy_data.cell_matrix.reinit(n_dofs, n_dofs);
      copy_data.dof_indices.resize(n_dofs);
      cell->get_dof_indices(copy_data.dof_indices);
      copy_data.face_data.clear();
      cell_matrix(copy_data.cell_matrix, fe_values);
    };

    const auto boundary_worker = [&](const Iterator               &cell,
                                     const unsigned int            face_no,
                                     MeshWorker::ScratchData<dim> &scratch_data,
                                     CopyData                     &copy_data) {
      const FEFaceValuesBase<dim> &fe_face_values =
        scratch_data.reinit(cell, face_no);
      nitsche_matrix(copy_data.cell_matrix,
                     fe_face_values,
                     boundary_penalty(cell, face_no, fe_face_values));
    };

    const auto face_worker = [&](const Iterator               &cell,
                                 const unsigned int            f,
                                 const unsigned int            sf,
                                 const Iterator               &ncell,
                                 const unsigned int            nf,
                                 const unsigned int            nsf,
                                 MeshWorker::ScratchData<dim> &scratch_data,
                                 CopyData                     &copy_data) {
      const FEInterfaceValues<dim> &fe_interface_values =
        scratch_data.reinit(cell, f, sf, ncell, nf, nsf);
      const FEFaceValuesBase<dim> &fe1 =
        fe_interface_values.get_fe_face_values(0);
      const FEFaceValuesBase<dim> &fe2 =
        fe_interface_values.get_fe_face_values(1);

      const unsigned int n_dofs = fe1.dofs_per_cell;
      FaceCopyData      &face   = copy_data.face_data.emplace_back();
      face.matrix_11.reinit(n_dofs, n_dofs);
      face.matrix_12.reinit(n_dofs, n_dofs);
      face.matrix_21.reinit(n_dofs, n_dofs);
      face.matrix_22.reinit(n_dofs, n_dofs);
      face.dof_indices_1.resize(n_dofs);
      face.dof_indices_2.resize(n_dofs);
      cell->get_dof_indices(face.dof_indices_1);
      ncell->get_dof_indices(face.dof_indices_2);
      ip_matrix(face.matrix_11,
                face.matrix_12,
                face.matrix_21,
                face.matrix_22,
                fe1,
                fe2,
                face_penalty(cell, f, ncell, nf, fe1, fe2));
    };

    // Add the local matrices entry by entry (which works for all matrix
    // types) and skip entries below 1e-12, like the MeshWorker assemblers.
    const auto add = [&](const std::vector<types::global_dof_index> &rows,
                         const std::vector<types::global_dof_index> &columns,
                         const FullMatrix<double>                   &M) {
      for (unsigned int i = 0; i < rows.size(); ++i)
        for (unsigned int j = 0; j < columns.size(); ++j)
          if (std::fabs(M(i, j)) >= 1e-12)
            matrix.add(rows[i], columns[j], M(i, j));
    };

    const auto copier = [&](const CopyData &copy_data) {
      add(copy_data.dof_indices, copy_data.dof_indices, copy_data.cell_matrix);
      for (const FaceCopyData &face : copy_data.face_data)
        {
          add(face.dof_indices_1, face.dof_indices_1, face.matrix_11);
          add(face.dof_indices_1, face.dof_indices_2, face.matrix_12);
          add(face.dof_indices_2, face.dof_indices_1, face.matrix_21);
          add(face.dof_indices_2, face.dof_indices_2, face.matrix_22);
        }
    };

    MeshWorker::mesh_loop(dof.begin_active(),
                          dof.end(),
                          cell_worker,
                          copier,
                          sample_scratch_data,
                          CopyData(),
                          MeshWorker::assemble_own_cells |
                            MeshWorker::assemble_boundary_faces |
                            MeshWorker::assemble_own_interior_faces_once,
                          boundary_worker,
                          face_worker);
  }



  /**
   * Same as above with the penalty parameter of compute_penalty() and Gauss
   * quadrature with (degree + 1) points per direction.
   */
  template <int dim, typename MatrixType>
  void
  assemble_matrix(const Mapping<dim>    &mapping,
                  const DoFHandler<dim> &dof,
                  MatrixType            &matrix)
  {
    using Iterator           = typename DoFHandler<dim>::active_cell_iterator;
    const unsigned int deg   = dof.get_fe().degree;
    const unsigned int n_q1d = dof.get_fe().tensor_degree() + 1;
    assemble_matrix<dim, MatrixType>(
      mapping,
      dof,
      QGauss<dim>(n_q1d),
      QGauss<dim - 1>(n_q1d),
      update_default,
      [deg](const Iterator    &cell,
            const unsigned int face_no,
            const FEValuesBase<dim> &) {
        return compute_penalty(cell, face_no, cell, face_no, deg, deg);
      },
      [deg](const Iterator    &cell,
            const unsigned int face_no,
            const Iterator    &ncell,
            const unsigned int nface_no,
            const FEValuesBase<dim> &,
            const FEValuesBase<dim> &) {
        return compute_penalty(cell, face_no, ncell, nface_no, deg, deg);
      },
      matrix);
  }
} // namespace LaplaceInteriorPenalty

#endif
