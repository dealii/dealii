// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2017 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------


#ifndef dealii_portable_matrix_free_templates_h
#define dealii_portable_matrix_free_templates_h

#include <deal.II/base/config.h>

#include <deal.II/base/exception_macros.h>
#include <deal.II/base/exceptions.h>
#include <deal.II/base/graph_coloring.h>
#include <deal.II/base/memory_space.h>
#include <deal.II/base/work_stream.h>

#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/lac/block_vector_base.h>
#include <deal.II/lac/la_parallel_block_vector.h>

#include <deal.II/matrix_free/portable_hanging_nodes_internal.h>
#include <deal.II/matrix_free/portable_matrix_free.h>
#include <deal.II/matrix_free/shape_info.h>

#include <Kokkos_Core.hpp>

#include <cmath>
#include <functional>
#include <string>


DEAL_II_NAMESPACE_OPEN

namespace Portable
{
  namespace internal
  {
    /**
     * Helper class to (re)initialize MatrixFree object.
     */
    template <int dim, typename Number>
    class ReinitHelper
    {
    public:
      ReinitHelper(
        MatrixFree<dim, Number>       *data,
        const Mapping<dim>            &mapping,
        const FiniteElement<dim, dim> &fe,
        const Quadrature<1>           &quad,
        const ::dealii::internal::MatrixFreeFunctions::ShapeInfo<Number>
                                        &shape_info,
        const DoFHandler<dim>           &dof_handler,
        const AffineConstraints<Number> &constraints,
        const UpdateFlags               &update_flags,
        const unsigned int               dof_handler_index);

      void
      resize(const unsigned int n_colors);

      template <typename ExecutionSpace, typename CellFilter>
      void
      fill_data(
        ExecutionSpace                                           &exec_space,
        const unsigned int                                        color,
        const std::vector<CellFilter>                            &graph,
        const std::shared_ptr<const Utilities::MPI::Partitioner> &partitioner);

    private:
      MatrixFree<dim, Number>         *data;
      const AffineConstraints<Number> &constraints;
      const unsigned int               dof_handler_index;
      FEValues<dim>                    fe_values;
      // Convert the default dof numbering to a lexicographic one
      const std::vector<unsigned int> &lexicographic_inv;
      const unsigned int               fe_degree;
      const unsigned int               n_components;
      const unsigned int               scalar_dofs_per_cell;
      const unsigned int               dofs_per_cell;
      const unsigned int               q_points_per_cell;
      const UpdateFlags               &update_flags;
      const double                     jacobian_size;
      dealii::internal::MatrixFreeFunctions::HangingNodes<dim> hanging_nodes;
    };

    template <int dim>
    double
    get_jacobian_size(const dealii::Triangulation<dim> &tria)
    {
      if (tria.n_cells() == 0)
        return 1.;
      else
        return tria.begin()->diameter();
    }

    template <int dim>
    ::dealii::internal::MatrixFreeFunctions::GeometryType
    classify_cell_geometry(const FEValues<dim> &fe_values,
                           const unsigned int   q_points_per_cell,
                           const double         jacobian_size)
    {
      const DerivativeForm<1, dim, dim> jac_0 = fe_values.jacobian(0);

      // Check whether the Jacobian is constant across the quadrature
      // points.
      bool jacobian_constant = true;
      for (unsigned int q = 1; q < q_points_per_cell; ++q)
        {
          const DerivativeForm<1, dim, dim> jac = fe_values.jacobian(q);
          for (unsigned int d = 0; d < dim; ++d)
            for (unsigned int e = 0; e < dim; ++e)
              if (std::abs(jac_0[d][e] - jac[d][e]) > jacobian_size * 1e-12)
                jacobian_constant = false;
          if (jacobian_constant == false)
            break;
        }

      // Check whether the Jacobian is diagonal to machine accuracy. A
      // Cartesian cell additionally requires a constant Jacobian.
      bool cell_cartesian = jacobian_constant;
      for (unsigned int d = 0; d < dim && cell_cartesian; ++d)
        for (unsigned int e = 0; e < dim; ++e)
          if (d != e)
            if (std::abs(jac_0[d][e]) > jacobian_size * 1e-12)
              {
                cell_cartesian = false;
                break;
              }

      // With only a single quadrature point, a non-constant Jacobian
      // cannot be detected by comparing quadrature points. In that case
      // inspect the gradient of the Jacobian (second derivatives)
      // instead.
      if (cell_cartesian == false && q_points_per_cell == 1 &&
          (fe_values.get_update_flags() & update_jacobian_grads))
        {
          const DerivativeForm<2, dim, dim> jacobian_grad =
            fe_values.jacobian_grad(0);
          for (unsigned int d = 0; d < dim; ++d)
            for (unsigned int e = 0; e < dim; ++e)
              for (unsigned int f = 0; f < dim; ++f)
                {
                  double jac_grad_comp = jac_0[f][0] * jacobian_grad[d][e][0];
                  for (unsigned int g = 1; g < dim; ++g)
                    jac_grad_comp += jac_0[f][g] * jacobian_grad[d][e][g];
                  if (std::abs(jac_grad_comp) > jacobian_size * 1e-12)
                    jacobian_constant = false;
                }
        }

      // Return the cell type, defaulting to the more general classification.
      if (cell_cartesian == true)
        return dealii::internal::MatrixFreeFunctions::cartesian;
      else if (jacobian_constant == true)
        return dealii::internal::MatrixFreeFunctions::affine;
      else
        return dealii::internal::MatrixFreeFunctions::general;
    }

    template <int dim, typename Number>
    ReinitHelper<dim, Number>::ReinitHelper(
      MatrixFree<dim, Number>  *data,
      const Mapping<dim>       &mapping,
      const FiniteElement<dim> &fe,
      const Quadrature<1>      &quad,
      const ::dealii::internal::MatrixFreeFunctions::ShapeInfo<Number>
                                      &shape_info,
      const DoFHandler<dim>           &dof_handler,
      const AffineConstraints<Number> &constraints,
      const UpdateFlags               &update_flags,
      const unsigned int               dof_handler_index)
      : data(data)
      , constraints(constraints)
      , dof_handler_index(dof_handler_index)
      , fe_values(mapping,
                  fe,
                  Quadrature<dim>(quad),
                  update_inverse_jacobians | update_quadrature_points |
                    update_JxW_values)
      , lexicographic_inv(shape_info.lexicographic_numbering)
      , fe_degree(data->dof_handler_data[dof_handler_index].fe_degree)
      , n_components(data->dof_handler_data[dof_handler_index].n_components)
      , scalar_dofs_per_cell(
          data->dof_handler_data[dof_handler_index].scalar_dofs_per_cell)
      , dofs_per_cell(data->dof_handler_data[dof_handler_index].dofs_per_cell)
      , q_points_per_cell(data->q_points_per_cell)
      , update_flags(update_flags)
      , jacobian_size(get_jacobian_size(dof_handler.get_triangulation()))
      , hanging_nodes(dof_handler.get_triangulation())
    {
      fe_values.always_allow_check_for_cell_similarity(true);
    }



    template <int dim, typename Number>
    void
    ReinitHelper<dim, Number>::resize(const unsigned int n_colors)
    {
      typename MatrixFree<dim, Number>::DoFInfo &dof_data =
        data->dof_handler_data[dof_handler_index];

      dof_data.local_to_global.resize(n_colors);
      dof_data.general_affine_constraints.assign(n_colors, {});
      dof_data.constraint_mask.resize(n_colors);
    }



    template <int dim, typename Number>
    template <typename ExecutionSpace, typename CellFilter>
    void
    ReinitHelper<dim, Number>::fill_data(
      ExecutionSpace                                           &exec_space,
      const unsigned int                                        color,
      const std::vector<CellFilter>                            &graph,
      const std::shared_ptr<const Utilities::MPI::Partitioner> &partitioner)
    {
      const unsigned int n_cells = data->n_cells[color];

      typename MatrixFree<dim, Number>::DoFInfo &dof_data =
        data->dof_handler_data[dof_handler_index];
      typename MatrixFree<dim, Number>::MappingInfo &mapping_info =
        data->mapping_info[0];

      struct ScratchData
      {
        FEValues<dim>                        fe_values;
        std::vector<types::global_dof_index> local_dof_indices;
        std::vector<types::global_dof_index> lexicographic_dof_indices;

        explicit ScratchData(const FEValues<dim> &fe_values)
          : fe_values(fe_values.get_mapping(),
                      fe_values.get_fe(),
                      fe_values.get_quadrature(),
                      fe_values.get_update_flags())
          , local_dof_indices(fe_values.dofs_per_cell)
          , lexicographic_dof_indices(fe_values.dofs_per_cell)
        {}


        ScratchData(const ScratchData &scratch)
          : fe_values(scratch.fe_values.get_mapping(),
                      scratch.fe_values.get_fe(),
                      scratch.fe_values.get_quadrature(),
                      scratch.fe_values.get_update_flags())
          , local_dof_indices(scratch.local_dof_indices.size())
          , lexicographic_dof_indices(scratch.lexicographic_dof_indices.size())
        {}
      };

      // Classify the geometry of all cells. We need to know this before we
      // create the compressed JxW and inv_jacobian views.
      typename std::remove_reference_t<
        decltype(mapping_info.cell_type[color])>::host_mirror_type
        cell_type_host;
      typename std::remove_reference_t<
        decltype(mapping_info.data_index_offsets[color])>::host_mirror_type
                   data_index_offsets_host;
      unsigned int n_mapping_entries = 0;

      if (dof_handler_index == 0)
        {
          mapping_info.cell_type[color] = Kokkos::View<
            ::dealii::internal::MatrixFreeFunctions::GeometryType *,
            MemorySpace::Default::kokkos_space>(
            Kokkos::view_alloc("cell_type_" + std::to_string(color),
                               Kokkos::WithoutInitializing),
            n_cells);
          mapping_info.data_index_offsets[color] =
            Kokkos::View<unsigned int *, MemorySpace::Default::kokkos_space>(
              Kokkos::view_alloc("data_index_offsets_" + std::to_string(color),
                                 Kokkos::WithoutInitializing),
              n_cells);
#if DEAL_II_KOKKOS_VERSION_GTE(3, 6, 0)
          cell_type_host =
            Kokkos::create_mirror_view(Kokkos::WithoutInitializing,
                                       mapping_info.cell_type[color]);
          data_index_offsets_host =
            Kokkos::create_mirror_view(Kokkos::WithoutInitializing,
                                       mapping_info.data_index_offsets[color]);
#else
          cell_type_host =
            Kokkos::create_mirror_view(mapping_info.cell_type[color]);
          data_index_offsets_host =
            Kokkos::create_mirror_view(mapping_info.data_index_offsets[color]);
#endif

          auto classification_worker = [&](const unsigned int cell_id,
                                           ScratchData       &scratch_data,
                                           int & /*copy_data*/) {
            const auto &triacell = graph[cell_id];
            typename Triangulation<dim>::cell_iterator cell(
              &(dof_data.dof_handler->get_triangulation()),
              triacell->level(),
              triacell->index());

            scratch_data.fe_values.reinit(cell);
            cell_type_host(cell_id) =
              classify_cell_geometry(scratch_data.fe_values,
                                     q_points_per_cell,
                                     jacobian_size);
          };

          FEValues<dim> fe_values_classify(fe_values.get_mapping(),
                                           fe_values.get_fe(),
                                           fe_values.get_quadrature(),
                                           update_jacobians |
                                             (q_points_per_cell == 1 ?
                                                update_jacobian_grads :
                                                update_default));

          WorkStream::run(0,
                          graph.size(),
                          classification_worker,
                          std::function<void(const int)>(),
                          ScratchData(fe_values_classify),
                          0);

          for (unsigned int cell = 0; cell < n_cells; ++cell)
            {
              data_index_offsets_host(cell) = n_mapping_entries;
              n_mapping_entries +=
                (cell_type_host(cell) ==
                 dealii::internal::MatrixFreeFunctions::general) ?
                  q_points_per_cell :
                  1;
            }
        }


      // Create the Views
      dof_data.local_to_global[color] =
        Kokkos::View<types::global_dof_index **,
                     MemorySpace::Default::kokkos_space>(
          Kokkos::view_alloc("local_to_global_" + std::to_string(color),
                             Kokkos::WithoutInitializing),
          dofs_per_cell,
          n_cells);

      if ((update_flags & update_quadrature_points) && dof_handler_index == 0)
        mapping_info.q_points[color] =
          Kokkos::View<Point<dim, Number> **,
                       MemorySpace::Default::kokkos_space>(
            Kokkos::view_alloc("q_points_" + std::to_string(color),
                               Kokkos::WithoutInitializing),
            q_points_per_cell,
            n_cells);

      if ((update_flags & update_JxW_values) && dof_handler_index == 0)
        mapping_info.JxW[color] =
          Kokkos::View<Number *, MemorySpace::Default::kokkos_space>(
            Kokkos::view_alloc("JxW_" + std::to_string(color),
                               Kokkos::WithoutInitializing),
            n_mapping_entries);

      if ((update_flags & update_gradients) && dof_handler_index == 0)
        mapping_info.inv_jacobian[color] =
          Kokkos::View<Number *[dim][dim], MemorySpace::Default::kokkos_space>(
            Kokkos::view_alloc("inv_jacobian_" + std::to_string(color),
                               Kokkos::WithoutInitializing),
            n_mapping_entries);

      // Initialize to zero, i.e., unconstrained cell
      dof_data.constraint_mask[color] =
        Kokkos::View<dealii::internal::MatrixFreeFunctions::ConstraintKinds *,
                     MemorySpace::Default::kokkos_space>(
          "constraint_mask_" + std::to_string(color), n_cells * n_components);

      // Create the host mirrow Views and fill them
      auto constraint_mask_host =
        Kokkos::create_mirror_view(dof_data.constraint_mask[color]);

      typename std::remove_reference_t<
        decltype(mapping_info.q_points[color])>::host_mirror_type q_points_host;
      typename std::remove_reference_t<
        decltype(mapping_info.JxW[color])>::host_mirror_type JxW_host;
      typename std::remove_reference_t<
        decltype(mapping_info.inv_jacobian[color])>::host_mirror_type
        inv_jacobian_host;
#if DEAL_II_KOKKOS_VERSION_GTE(3, 6, 0)
      auto local_to_global_host =
        Kokkos::create_mirror_view(Kokkos::WithoutInitializing,
                                   dof_data.local_to_global[color]);
      if (update_flags & update_quadrature_points && dof_handler_index == 0)
        q_points_host =
          Kokkos::create_mirror_view(Kokkos::WithoutInitializing,
                                     mapping_info.q_points[color]);
      if ((update_flags & update_JxW_values) && dof_handler_index == 0)
        JxW_host = Kokkos::create_mirror_view(Kokkos::WithoutInitializing,
                                              mapping_info.JxW[color]);
      if ((update_flags & update_gradients) && dof_handler_index == 0)
        inv_jacobian_host =
          Kokkos::create_mirror_view(Kokkos::WithoutInitializing,
                                     mapping_info.inv_jacobian[color]);
#else
      auto local_to_global_host =
        Kokkos::create_mirror_view(dof_data.local_to_global[color]);
      if (update_flags & update_quadrature_points && dof_handler_index == 0)
        q_points_host =
          Kokkos::create_mirror_view(mapping_info.q_points[color]);
      if ((update_flags & update_JxW_values) && dof_handler_index == 0)
        JxW_host = Kokkos::create_mirror_view(mapping_info.JxW[color]);
      if ((update_flags & update_gradients) && dof_handler_index == 0)
        inv_jacobian_host =
          Kokkos::create_mirror_view(mapping_info.inv_jacobian[color]);
#endif
      const double first_q_weight = fe_values.get_quadrature().get_weights()[0];

      using Entry = typename MatrixFree<dim, Number>::ConstraintEntry;
      std::vector<std::vector<Entry>> rows(n_cells);
      auto                            worker = [&](const unsigned int cell_id,
                                                   ScratchData       &scratch_data,
                                                   int                            &/*copy_data*/) {
        std::vector<types::global_dof_index> &local_dof_indices =
          scratch_data.local_dof_indices;
        FEValues<dim> &fe_values = scratch_data.fe_values;
        std::vector<types::global_dof_index> &lexicographic_dof_indices =
          scratch_data.lexicographic_dof_indices;

        const auto &triacell = graph[cell_id];

        typename DoFHandler<dim>::cell_iterator cell(
          &(dof_data.dof_handler->get_triangulation()),
          triacell->level(),
          triacell->index(),
          dof_data.dof_handler);

        if (data->get_mg_level() == numbers::invalid_unsigned_int)
          cell->get_dof_indices(local_dof_indices);
        else
          cell->get_mg_dof_indices(local_dof_indices);

        // When using MPI, we need to transform the local_dof_indices, which
        // contain global numbers of dof indices in the MPI universe, to get
        // local (to the current MPI process) dof indices.
        if (partitioner)
          for (auto &index : local_dof_indices)
            index = partitioner->global_to_local(index);

        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          lexicographic_dof_indices[i] =
            local_dof_indices[lexicographic_inv[i]];

        const ArrayView<dealii::internal::MatrixFreeFunctions::ConstraintKinds>
          cell_id_view(&constraint_mask_host[cell_id * n_components],
                       n_components);

        // Local smoothing levels do not have hanging nodes
        if (data->get_mg_level() == numbers::invalid_unsigned_int)
          hanging_nodes.setup_constraints(cell,
                                          partitioner,
                                          {lexicographic_inv},
                                          lexicographic_dof_indices,
                                          cell_id_view);

        // DoFs with a constraint without entries (Dirichlet constraints)
        // are stored as numbers::invalid_dof_index:
        // FEEvaluation reads them as zero and does not write to them.
        // DoFs constrained to one other DoF with weight 1 (e.g. periodicity
        // constraints) are stored as that DoF.
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          {
            const types::global_dof_index index = lexicographic_dof_indices[i];
            const types::global_dof_index global_index =
              partitioner ? partitioner->local_to_global(index) : index;
            const auto *entries =
              constraints.can_store_line(global_index) ?
                constraints.get_constraint_entries(global_index) :
                nullptr;
            if (entries == nullptr)
              local_to_global_host(i, cell_id) = index;
            else if (entries->empty())
              local_to_global_host(i, cell_id) = numbers::invalid_dof_index;
            else if (entries->size() == 1 &&
                     std::abs((*entries)[0].second - 1.) <
                       100 * std::numeric_limits<double>::epsilon())
              local_to_global_host(i, cell_id) =
                partitioner ?
                  partitioner->global_to_local((*entries)[0].first) :
                  (*entries)[0].first;
            else
              {
                local_to_global_host(i, cell_id) = numbers::invalid_dof_index;
                for (const auto &[master, weight] : *entries)
                  rows[cell_id].push_back(
                    {i,
                     partitioner ? partitioner->global_to_local(master) :
                                   master,
                     weight});
              }
          }

        fe_values.reinit(cell);

        // Quadrature points
        if (update_flags & update_quadrature_points && dof_handler_index == 0)
          {
            for (unsigned int i = 0; i < q_points_per_cell; ++i)
              q_points_host(i, cell_id) = fe_values.quadrature_point(i);
          }

        if ((update_flags & update_JxW_values) && dof_handler_index == 0)
          {
            const unsigned int offset = data_index_offsets_host(cell_id);
            if (cell_type_host(cell_id) ==
                dealii::internal::MatrixFreeFunctions::general)
              for (unsigned int i = 0; i < q_points_per_cell; ++i)
                JxW_host(offset + i) = fe_values.JxW(i);
            else
              // For Cartesian and affine cells store the Jacobian
              // determinant; JxW is recovered by multiplying with the
              // quadrature weight of the respective quadrature point.
              JxW_host(offset) = fe_values.JxW(0) / first_q_weight;
          }

        if ((update_flags & update_gradients) && dof_handler_index == 0)
          {
            const unsigned int offset = data_index_offsets_host(cell_id);
            const unsigned int n_stored_q_points =
              (cell_type_host(cell_id) ==
               dealii::internal::MatrixFreeFunctions::general) ?
                q_points_per_cell :
                1;
            for (unsigned int i = 0; i < n_stored_q_points; ++i)
              for (unsigned int d = 0; d < dim; ++d)
                for (unsigned int e = 0; e < dim; ++e)
                  inv_jacobian_host(offset + i, d, e) =
                    fe_values.inverse_jacobian(i)[d][e];
          }
      };


      WorkStream::run(0,
                      graph.size(),
                      worker,
                      std::function<void(const int)>(),
                      ScratchData(fe_values),
                      0);

      // Pack the rows collected independently by the cell workers.
      unsigned int count = 0;
      for (const auto &row : rows)
        count += row.size();
      if (count > 0)
        {
          auto &affine_rows = dof_data.general_affine_constraints[color];
          affine_rows.offsets =
            decltype(affine_rows.offsets)("constraint_offsets", n_cells + 1);
          affine_rows.entries =
            decltype(affine_rows.entries)("constraint_entries", count);
          auto offsets = Kokkos::create_mirror_view(affine_rows.offsets);
          auto entries = Kokkos::create_mirror_view(affine_rows.entries);
          offsets(0)   = 0;
          for (unsigned int cell = 0; cell < n_cells; ++cell)
            {
              offsets(cell + 1) = offsets(cell) + rows[cell].size();
              std::copy(rows[cell].begin(),
                        rows[cell].end(),
                        entries.data() + offsets(cell));
            }
          Kokkos::deep_copy(exec_space, affine_rows.offsets, offsets);
          Kokkos::deep_copy(exec_space, affine_rows.entries, entries);
        }

      // Copy the data to the device
      Kokkos::deep_copy(exec_space,
                        dof_data.constraint_mask[color],
                        constraint_mask_host);
      Kokkos::deep_copy(exec_space,
                        dof_data.local_to_global[color],
                        local_to_global_host);
      if ((update_flags & update_quadrature_points) && dof_handler_index == 0)
        Kokkos::deep_copy(exec_space,
                          mapping_info.q_points[color],
                          q_points_host);
      if ((update_flags & update_JxW_values) && dof_handler_index == 0)
        Kokkos::deep_copy(exec_space, mapping_info.JxW[color], JxW_host);
      if ((update_flags & update_gradients) && dof_handler_index == 0)
        Kokkos::deep_copy(exec_space,
                          mapping_info.inv_jacobian[color],
                          inv_jacobian_host);
      if (dof_handler_index == 0)
        {
          Kokkos::deep_copy(exec_space,
                            mapping_info.cell_type[color],
                            cell_type_host);
          Kokkos::deep_copy(exec_space,
                            mapping_info.data_index_offsets[color],
                            data_index_offsets_host);
        }
    }



    template <int dim, typename number>
    std::vector<types::global_dof_index>
    get_conflict_indices(
      const FilteredIterator<typename DoFHandler<dim>::active_cell_iterator>
                                      &cell,
      const AffineConstraints<number> &constraints)
    {
      std::vector<types::global_dof_index> local_dof_indices(
        cell->get_fe().n_dofs_per_cell());
      cell->get_dof_indices(local_dof_indices);
      constraints.resolve_indices(local_dof_indices);

      return local_dof_indices;
    }



    template <int dim, typename number>
    std::vector<types::global_dof_index>
    get_conflict_indices(
      const FilteredIterator<typename DoFHandler<dim>::level_cell_iterator>
                                      &cell,
      const AffineConstraints<number> &constraints)
    {
      std::vector<types::global_dof_index> local_dof_indices(
        cell->get_fe().n_dofs_per_cell());
      cell->get_mg_dof_indices(local_dof_indices);
      constraints.resolve_indices(local_dof_indices);

      return local_dof_indices;
    }



    template <typename VectorType>
    struct VectorLocalSize
    {
      static unsigned int
      get(const VectorType &vec)
      {
        return vec.locally_owned_size();
      }
    };



    template <int dim, typename Number, typename Functor, bool IsBlock>
    struct ApplyKernel
    {
      using TeamHandle = Kokkos::TeamPolicy<
        MemorySpace::Default::kokkos_space::execution_space>::member_type;
      using SharedViewValues =
        Kokkos::View<Number **,
                     MemorySpace::Default::kokkos_space::execution_space::
                       scratch_memory_space,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
      using SharedViewGradients =
        Kokkos::View<Number ***,
                     MemorySpace::Default::kokkos_space::execution_space::
                       scratch_memory_space,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
      using SharedViewScratchPad =
        Kokkos::View<Number *,
                     MemorySpace::Default::kokkos_space::execution_space::
                       scratch_memory_space,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

      ApplyKernel(
        Functor                                 func,
        const unsigned int                      n_dof_handler,
        const Kokkos::Array<typename MatrixFree<dim, Number>::PrecomputedData,
                            n_max_dof_handlers> precomputed_data,
        const LinearAlgebra::distributed::Vector<Number, MemorySpace::Default>
                                                                         &src,
        LinearAlgebra::distributed::Vector<Number, MemorySpace::Default> &dst)
        : func(func)
        , n_dof_handler(n_dof_handler)
        , precomputed_data(precomputed_data)
        , src(DeviceVector<Number>(src.get_values(), src.locally_owned_size()))
        , dst(DeviceVector<Number>(dst.get_values(), dst.locally_owned_size()))
      {}

      ApplyKernel(
        Functor                                 func,
        const unsigned int                      n_dof_handler,
        const Kokkos::Array<typename MatrixFree<dim, Number>::PrecomputedData,
                            n_max_dof_handlers> precomputed_data,
        const LinearAlgebra::distributed::BlockVector<Number,
                                                      MemorySpace::Default>
          &src,
        LinearAlgebra::distributed::BlockVector<Number, MemorySpace::Default>
          &dst)
        : func(func)
        , n_dof_handler(n_dof_handler)
        , precomputed_data(precomputed_data)
        , src(src)
        , dst(dst)
      {}

      Functor            func;
      const unsigned int n_dof_handler;
      const Kokkos::Array<typename MatrixFree<dim, Number>::PrecomputedData,
                          n_max_dof_handlers>
        precomputed_data;

      const DeviceBlockVector<Number> src;
      DeviceBlockVector<Number>       dst;


      // Provide the shared memory capacity. This function takes the team_size
      // as an argument, which allows team_size dependent allocations.
      std::size_t
      team_shmem_size(int /*team_size*/) const
      {
        std::size_t result = 0;
        for (unsigned int d = 0; d < n_dof_handler; ++d)
          result +=
            SharedViewValues::shmem_size(Functor::n_q_points,
                                         precomputed_data[d].n_components) +
            SharedViewGradients::shmem_size(Functor::n_q_points,
                                            dim,
                                            precomputed_data[d].n_components) +
            SharedViewScratchPad::shmem_size(
              precomputed_data[d].scratch_pad_size);

        return result;
      }


      DEAL_II_HOST_DEVICE
      void
      operator()(const TeamHandle &team_member) const
      {
        // Allocate the scratch memory
        Kokkos::Array<SharedData<dim, Number>, n_max_dof_handlers> shared_data;
        for (unsigned int d = 0; d < n_dof_handler; ++d)
          shared_data[d].reinit(team_member,
                                Functor::n_q_points,
                                precomputed_data[d]);

        const int cell_index =
          precomputed_data[0].first_cell + team_member.league_rank();

        typename MatrixFree<dim, Number>::Data data{team_member,
                                                    Functor::n_q_points,
                                                    n_dof_handler,
                                                    cell_index,
                                                    precomputed_data,
                                                    shared_data};

        if constexpr (IsBlock)
          {
            DeviceBlockVector<Number> nonconstdst = dst;
            func(&data, src, nonconstdst);
          }
        else
          {
            DeviceVector<Number> nonconstdst = dst.block(0);
            func(&data, src.block(0), nonconstdst);
          }
      }
    };
  } // namespace internal



  template <int dim, typename Number>
  MatrixFree<dim, Number>::MatrixFree()
    : my_id(-1)
    , mg_level(numbers::invalid_unsigned_int)
  {}


  template <int dim, typename Number>
  template <typename IteratorFiltersType>
  void
  MatrixFree<dim, Number>::reinit(
    const Mapping<dim>                                   &mapping,
    const std::vector<const DoFHandler<dim> *>           &dof_handler,
    const std::vector<const AffineConstraints<Number> *> &constraints,
    const Quadrature<1>                                  &quad,
    const IteratorFiltersType                            &iterator_filter,
    const AdditionalData                                 &additional_data)
  {
#ifndef DEAL_II_MPI_WITH_DEVICE_SUPPORT
    AssertThrow(
      additional_data.overlap_communication_computation == false,
      ExcMessage(
        "Overlapping communication and computation requires device-aware MPI."));
#endif

    AssertThrow(
      additional_data.use_coloring == false ||
        additional_data.overlap_communication_computation == false,
      ExcMessage(
        "Overlapping communication and coloring are incompatible options. Only one of them can be enabled."));

    const auto &triangulation = dof_handler[0]->get_triangulation();

    if (const auto parallel_triangulation =
          dynamic_cast<const parallel::TriangulationBase<dim> *>(
            &triangulation))
      internal_reinit(mapping,
                      dof_handler,
                      constraints,
                      quad,
                      iterator_filter,
                      std::make_shared<const MPI_Comm>(
                        parallel_triangulation->get_mpi_communicator()),
                      additional_data);
    else
      internal_reinit(mapping,
                      dof_handler,
                      constraints,
                      quad,
                      iterator_filter,
                      nullptr,
                      additional_data);
  }

  template <int dim, typename Number>
  template <typename IteratorFiltersType>
  void
  MatrixFree<dim, Number>::reinit(const Mapping<dim>              &mapping,
                                  const DoFHandler<dim>           &dof_handler,
                                  const AffineConstraints<Number> &constraints,
                                  const Quadrature<1>             &quad,
                                  const IteratorFiltersType &iterator_filter,
                                  const AdditionalData      &additional_data)
  {
    const std::vector<const DoFHandler<dim> *> x_dof_handler = {&dof_handler};
    const std::vector<const AffineConstraints<Number> *> x_constraints = {
      &constraints};
    reinit(mapping,
           x_dof_handler,
           x_constraints,
           quad,
           iterator_filter,
           additional_data);
  }



  template <int dim, typename Number>
  void
  MatrixFree<dim, Number>::reinit(const Mapping<dim>              &mapping,
                                  const DoFHandler<dim>           &dof_handler,
                                  const AffineConstraints<Number> &constraints,
                                  const Quadrature<1>             &quad,
                                  const AdditionalData &additional_data)
  {
    IteratorFilters::LocallyOwnedCell locally_owned_cell_filter;
    reinit(mapping,
           dof_handler,
           constraints,
           quad,
           locally_owned_cell_filter,
           additional_data);
  }



  template <int dim, typename Number>
  void
  MatrixFree<dim, Number>::reinit(const DoFHandler<dim>           &dof_handler,
                                  const AffineConstraints<Number> &constraints,
                                  const Quadrature<1>             &quad,
                                  const AdditionalData &additional_data)
  {
    reinit(StaticMappingQ1<dim>::mapping,
           dof_handler,
           constraints,
           quad,
           additional_data);
  }



  template <int dim, typename Number>
  void
  MatrixFree<dim, Number>::reinit(
    const Mapping<dim>                                   &mapping,
    const std::vector<const DoFHandler<dim> *>           &dof_handler,
    const std::vector<const AffineConstraints<Number> *> &constraints,
    const Quadrature<1>                                  &quad,
    const AdditionalData                                 &additional_data)
  {
    IteratorFilters::LocallyOwnedCell locally_owned_cell_filter;
    reinit(mapping,
           dof_handler,
           constraints,
           quad,
           locally_owned_cell_filter,
           additional_data);
  }



  template <int dim, typename Number>
  typename MatrixFree<dim, Number>::PrecomputedData
  MatrixFree<dim, Number>::get_data(const unsigned int color,
                                    const unsigned int dof_handler_index) const
  {
    Assert(n_cells[color] > 0,
           ExcMessage(
             "Current MPI process does not own any cells of the given color."));

    AssertIndexRange(dof_handler_index, dof_handler_data.size());
    const DoFInfo &data = dof_handler_data[dof_handler_index];

    const unsigned int mapping_index = 0;

    PrecomputedData data_copy;
    if (mapping_info[mapping_index].q_points.size() > 0)
      data_copy.q_points = mapping_info[mapping_index].q_points[color];
    if (mapping_info[mapping_index].inv_jacobian.size() > 0)
      data_copy.inv_jacobian = mapping_info[mapping_index].inv_jacobian[color];
    if (mapping_info[mapping_index].JxW.size() > 0)
      data_copy.JxW = mapping_info[mapping_index].JxW[color];
    if (mapping_info[mapping_index].cell_type.size() > 0)
      data_copy.cell_type = mapping_info[mapping_index].cell_type[color];
    if (mapping_info[mapping_index].data_index_offsets.size() > 0)
      data_copy.data_index_offsets =
        mapping_info[mapping_index].data_index_offsets[color];
    data_copy.q_weights = mapping_info[mapping_index].q_weights;

    data_copy.general_affine_constraints =
      data.general_affine_constraints[color];
    data_copy.local_to_global    = data.local_to_global[color];
    data_copy.constraint_mask    = data.constraint_mask[color];
    data_copy.shape_values       = data.shape_values;
    data_copy.shape_gradients    = data.shape_gradients;
    data_copy.co_shape_gradients = data.co_shape_gradients;
    data_copy.constraint_weights = data.constraint_weights;
    data_copy.n_cells            = n_cells[color];
    data_copy.n_components       = data.n_components;
    data_copy.first_cell         = first_cell[color];
    data_copy.use_coloring       = use_coloring;
    data_copy.element_type       = data.element_type;
    data_copy.scratch_pad_size   = data.scratch_pad_size;

    return data_copy;
  }



  template <int dim, typename Number>
  template <typename VectorType>
  void
  MatrixFree<dim, Number>::copy_constrained_values(
    const VectorType  &src,
    VectorType        &dst,
    const unsigned int dof_handler_index) const
  {
    static_assert(
      std::is_same_v<Number, typename VectorType::value_type>,
      "VectorType::value_type and Number should be of the same type.");

    AssertIndexRange(dof_handler_index, dof_handler_data.size());

    Assert(src.size() == dof_handler_data[dof_handler_index].n_dofs,
           ExcMessage("src vector has the wrong size."));
    Assert(dst.size() == dof_handler_data[dof_handler_index].n_dofs,
           ExcMessage("dst vector has the wrong size."));

    // FIXME When using C++17, we can use KOKKOS_CLASS_LAMBDA and this
    // work-around can be removed.

    auto constr_dofs = dof_handler_data[dof_handler_index].constrained_dofs;
    const unsigned int size = internal::VectorLocalSize<VectorType>::get(dst);
    const Number      *src_ptr = src.get_values();
    Number            *dst_ptr = dst.get_values();

    MemorySpace::Default::kokkos_space::execution_space exec;

    Kokkos::parallel_for(
      "dealii::copy_constrained_values",
      Kokkos::RangePolicy<
        typename MemorySpace::Default::kokkos_space::execution_space>(
        exec, 0, dof_handler_data[dof_handler_index].n_constrained_dofs),
      KOKKOS_LAMBDA(int dof) {
        // When working with distributed vectors, the constrained dofs are
        // computed for ghosted vectors but we want to copy the values of the
        // constrained dofs of non-ghosted vectors.
        const auto constrained_dof = constr_dofs[dof];
        if (constrained_dof < size)
          dst_ptr[constrained_dof] = src_ptr[constrained_dof];
      });
    exec.fence();
  }



  template <int dim, typename Number>
  void
  MatrixFree<dim, Number>::copy_constrained_values(
    const LinearAlgebra::distributed::BlockVector<Number, MemorySpace::Default>
                                                                          &src,
    LinearAlgebra::distributed::BlockVector<Number, MemorySpace::Default> &dst)
    const
  {
    Assert(src.size() == dst.size(),
           ExcMessage("src and dst vectors have different size."));

    Assert(src.n_blocks() == dof_handler_data.size(),
           ExcMessage("src vector does not have one block per DoFHandler."));
    Assert(dst.n_blocks() == dof_handler_data.size(),
           ExcMessage("dst vector does not have one block per DoFHandler."));

    for (unsigned int i = 0; i < dof_handler_data.size(); ++i)
      copy_constrained_values(src.block(i), dst.block(i), i);
  }



  template <int dim, typename Number>
  template <typename VectorType>
  void
  MatrixFree<dim, Number>::set_constrained_values(
    Number             value,
    VectorType        &dst,
    const unsigned int dof_handler_index) const
  {
    static_assert(
      std::is_same_v<Number, typename VectorType::value_type>,
      "VectorType::value_type and Number should be of the same type.");

    AssertIndexRange(dof_handler_index, dof_handler_data.size());
    Assert(dst.size() == dof_handler_data[dof_handler_index].n_dofs,
           ExcMessage("dst vector has the wrong size."));

    Number *dst_ptr = dst.get_values();
    // FIXME When using C++17, we can use KOKKOS_CLASS_LAMBDA and this
    // work-around can be removed.

    auto constr_dofs = dof_handler_data[dof_handler_index].constrained_dofs;
    // When working with distributed vectors, the constrained dofs are
    // computed for ghosted vectors but we want to set the values of the
    // constrained dofs of non-ghosted vectors.
    const unsigned int size = dof_handler_data[dof_handler_index].partitioner ?
                                dst.locally_owned_size() :
                                dst.size();

    MemorySpace::Default::kokkos_space::execution_space exec;

    Kokkos::parallel_for(
      "dealii::set_constrained_values",
      Kokkos::RangePolicy<
        typename MemorySpace::Default::kokkos_space::execution_space>(
        exec, 0, dof_handler_data[dof_handler_index].n_constrained_dofs),
      KOKKOS_LAMBDA(int dof) {
        if (constr_dofs[dof] < size)
          dst_ptr[constr_dofs[dof]] = value;
      });
    exec.fence();
  }



  template <int dim, typename Number>
  template <typename MemorySpaceType>
  void
  MatrixFree<dim, Number>::initialize_dof_vector(
    LinearAlgebra::distributed::Vector<Number, MemorySpaceType> &vec,
    const unsigned int dof_handler_index) const
  {
    AssertIndexRange(dof_handler_index, dof_handler_data.size());

    if (dof_handler_data[dof_handler_index].partitioner)
      vec.reinit(dof_handler_data[dof_handler_index].partitioner);
    else
      vec.reinit(dof_handler_data[dof_handler_index].n_dofs);
  }



  template <int dim, typename Number>
  template <typename MemorySpaceType>
  void
  MatrixFree<dim, Number>::initialize_dof_vector(
    LinearAlgebra::distributed::BlockVector<Number, MemorySpaceType> &vec) const
  {
    vec.reinit(dof_handler_data.size());

    for (unsigned int i = 0; i < dof_handler_data.size(); ++i)
      this->initialize_dof_vector(vec.block(i), i);

    vec.collect_sizes();
  }



  template <int dim, typename Number>
  template <typename Functor, typename VectorType>
  void
  MatrixFree<dim, Number>::cell_loop(const Functor    &func,
                                     const VectorType &src,
                                     VectorType       &dst) const
  {
    if (dof_handler_data[0].partitioner)
      distributed_cell_loop(func, src, dst);
    else
      serial_cell_loop(func, src, dst);
  }



  template <int dim, typename Number>
  template <typename Functor>
  void
  MatrixFree<dim, Number>::evaluate_coefficients(Functor func) const
  {
    const unsigned int n_q_points = Functor::n_q_points;
    Kokkos::Array<PrecomputedData, n_max_dof_handlers> colored_data;
    const unsigned int n_dof_handler = dof_handler_data.size();

    for (unsigned int color = 0; color < n_colors; ++color)
      if (n_cells[color] > 0)
        {
          for (unsigned int di = 0; di < n_dof_handler; ++di)
            colored_data[di] = get_data(color, di);

          MemorySpace::Default::kokkos_space::execution_space exec;

          using TeamPolicy = Kokkos::TeamPolicy<
            MemorySpace::Default::kokkos_space::execution_space>;
          auto team_policy =
            (this->team_size == numbers::invalid_unsigned_int) ?
              TeamPolicy(exec, n_cells[color], Kokkos::AUTO) :
              TeamPolicy(exec, n_cells[color], this->team_size);

          Kokkos::parallel_for(
            "dealii::MatrixFree::evaluate_coeff_cell_loop color " +
              std::to_string(color),
            team_policy,
            KOKKOS_LAMBDA(const Kokkos::TeamPolicy<
                          MemorySpace::Default::kokkos_space::execution_space>::
                            member_type &team_member) {
              Kokkos::parallel_for(
                Kokkos::TeamVectorRange(team_member, n_q_points),
                [&](const int q_point) {
                  const int cell_index =
                    colored_data[0].first_cell + team_member.league_rank();

                  Kokkos::Array<SharedData<dim, Number>, n_max_dof_handlers>
                    shared_data;

                  Data data{team_member,
                            n_q_points,
                            n_dof_handler,
                            cell_index,
                            colored_data,
                            shared_data};

                  func(&data, cell_index, q_point);
                });
            });
          exec.fence();
        }
  }



  template <int dim, typename Number>
  std::size_t
  MatrixFree<dim, Number>::memory_consumption() const
  {
    // TODO: move this into MemoryConsumption namespace:
    auto mem = [](const auto &kokkos_view) -> std::size_t {
      return kokkos_view.span() * sizeof(typename std::remove_reference_t<
                                         decltype(kokkos_view)>::value_type);
    };

    std::size_t bytes = sizeof(*this) +
                        MemoryConsumption::memory_consumption(first_cell) +
                        MemoryConsumption::memory_consumption(graph) +
                        MemoryConsumption::memory_consumption(level_graph);

    for (const auto &mapping_info : mapping_info)
      {
        // The per-color vectors are only resized when the corresponding
        // update flag was requested; guard against indexing empty vectors.
        for (unsigned int color = 0; color < n_colors; ++color)
          {
            if (mapping_info.q_points.size() > 0)
              bytes += mem(mapping_info.q_points[color]);
            if (mapping_info.inv_jacobian.size() > 0)
              bytes += mem(mapping_info.inv_jacobian[color]);
            if (mapping_info.JxW.size() > 0)
              bytes += mem(mapping_info.JxW[color]);
            bytes += mem(mapping_info.cell_type[color]) +
                     mem(mapping_info.data_index_offsets[color]);
          }
        bytes += mem(mapping_info.q_weights);
      }

    for (const DoFInfo &pdhd : dof_handler_data)
      {
        bytes += sizeof(DoFInfo) + mem(pdhd.shape_values) +
                 mem(pdhd.shape_gradients) + mem(pdhd.co_shape_gradients) +
                 mem(pdhd.constraint_weights) + mem(pdhd.constrained_dofs);

        if (pdhd.partitioner)
          bytes += pdhd.partitioner->memory_consumption();

        for (unsigned int color = 0; color < n_colors; ++color)
          bytes += mem(pdhd.general_affine_constraints[color].entries) +
                   mem(pdhd.general_affine_constraints[color].offsets) +
                   mem(pdhd.local_to_global[color]) +
                   mem(pdhd.constraint_mask[color]);
      }

    return bytes;
  }



  namespace internal
  {
    /**
     * Helper function for determining the scratch pad size.
     */
    inline unsigned int
    compute_scratch_pad_size(
      const ::dealii::internal::MatrixFreeFunctions::ElementType element_type,
      const int                                                  dim,
      const int                                                  fe_degree,
      const int                                                  n_q_points_1d)
    {
      using ElementType = ::dealii::internal::MatrixFreeFunctions::ElementType;

      if (fe_degree >= 0 && element_type <= ElementType::tensor_symmetric)
        {
          // evaluate/integrate with FEEvaluationImplCollocation or
          // FEEvaluationImplTransformToCollocation
          return Utilities::pow(n_q_points_1d, dim);
        }
      else if (fe_degree >= 0 &&
               element_type <= ElementType::tensor_symmetric_no_collocation)
        {
          // evaluate/integrate with FEEvaluationImpl
          if (dim == 1)
            return n_q_points_1d;
          else if (dim == 2)
            return (fe_degree + 1) * n_q_points_1d;
          else if (dim == 3)
            return (fe_degree + 1) * n_q_points_1d *
                   (fe_degree + 1 + n_q_points_1d);
          else
            AssertThrow(false, ExcNotImplemented());
        }
      else
        AssertThrow(false, ExcNotImplemented());

      return numbers::invalid_unsigned_int;
    }
  } // namespace internal



  template <int dim, typename Number>
  template <typename IteratorFiltersType>
  void
  MatrixFree<dim, Number>::internal_reinit(
    const Mapping<dim>                                   &mapping,
    const std::vector<const DoFHandler<dim> *>           &dof_handler_,
    const std::vector<const AffineConstraints<Number> *> &constraints_,
    const Quadrature<1>                                  &quad,
    const IteratorFiltersType                            &iterator_filter,
    const std::shared_ptr<const MPI_Comm>                &comm,
    const AdditionalData                                  additional_data)
  {
    Assert(
      dof_handler_.size() == constraints_.size(),
      ExcMessage(
        "Please supply the same number of constraint objects and DoFHandler."));
    Assert(dof_handler_.size() > 0,
           ExcMessage("Please supply at least one DoFHandler."));

    // For now, we only support exactly one quadrature rule / mapping:
    mapping_info.clear();
    mapping_info.emplace_back();


    UpdateFlags update_flags = additional_data.mapping_update_flags;
    if (update_flags & update_gradients)
      update_flags |= update_JxW_values;

    this->use_coloring = additional_data.use_coloring;
    this->team_size    = additional_data.team_size;
    this->overlap_communication_computation =
      additional_data.overlap_communication_computation;
    this->mg_level = additional_data.mg_level;

    const unsigned int n_q_points_1d = quad.size();
    q_points_per_cell = Utilities::fixed_power<dim>(n_q_points_1d);


    // Perform Graph coloring
    {
      graph.clear();
      level_graph.clear();

      if (mg_level == numbers::invalid_unsigned_int)
        {
          CellFilter begin(iterator_filter, dof_handler_[0]->begin_active());
          CellFilter end(iterator_filter, dof_handler_[0]->end());

          if (begin != end)
            {
              if (additional_data.use_coloring)
                {
                  // TODO: we would need to handle constraints[c] for all c here
                  Assert(dof_handler_.size() == 1, ExcNotImplemented());
                  const AffineConstraints<Number> *constraints =
                    constraints_[0];

                  const auto fun = [&](const CellFilter &filter) {
                    return internal::get_conflict_indices<dim, Number>(
                      filter, *constraints);
                  };
                  graph = GraphColoring::make_graph_coloring(begin, end, fun);
                }
              else
                {
                  if (additional_data.overlap_communication_computation)
                    {
                      // We create one color (1) with the cells on the boundary
                      // of the local domain and two colors (0 and 2) with the
                      // interior cells.
                      graph.resize(3, std::vector<CellFilter>());

                      std::vector<
                        dealii::FilteredIterator<dealii::TriaActiveIterator<
                          dealii::DoFCellAccessor<dim, dim, false>>>>
                        inner_cells;

                      // a cell is at the boundary if it accesses a DoF of
                      // another process, either directly or through a
                      // constraint (e.g. hanging nodes or periodicity)
                      std::vector<types::global_dof_index> dof_indices;
                      const auto has_ghost_dof = [&](const CellFilter &cell) {
                        for (unsigned int c = 0; c < dof_handler_.size(); ++c)
                          {
                            const auto dof_cell =
                              cell->as_dof_handler_iterator(*dof_handler_[c]);
                            const IndexSet &owned_dofs =
                              dof_handler_[c]->locally_owned_dofs();
                            dof_indices.resize(
                              dof_cell->get_fe().n_dofs_per_cell());
                            dof_cell->get_dof_indices(dof_indices);
                            for (const auto index : dof_indices)
                              {
                                if (!owned_dofs.is_element(index))
                                  return true;

                                const auto *entries =
                                  constraints_[c]->get_constraint_entries(
                                    index);
                                if (entries != nullptr)
                                  for (const auto &entry : *entries)
                                    if (!owned_dofs.is_element(entry.first))
                                      return true;
                              }
                          }
                        return false;
                      };

                      for (auto cell = begin; cell != end; ++cell)
                        {
                          if (has_ghost_dof(cell))
                            graph[1].emplace_back(cell);
                          else
                            inner_cells.emplace_back(cell);
                        }
                      for (unsigned i = 0; i < inner_cells.size(); ++i)
                        if (i < inner_cells.size() / 2)
                          graph[0].emplace_back(inner_cells[i]);
                        else
                          graph[2].emplace_back(inner_cells[i]);
                    }
                  else
                    {
                      // If we are not using coloring, all the cells belong to
                      // the same color.
                      graph.resize(1, std::vector<CellFilter>());
                      for (auto cell = begin; cell != end; ++cell)
                        graph[0].emplace_back(cell);
                    }
                }
            }
          n_colors = graph.size();
        }
      else
        {
          // Use level cells - use LocallyOwnedLevelCell filter for level cells
          IteratorFilters::LocallyOwnedLevelCell
                          locally_owned_level_cell_filter;
          LevelCellFilter begin(locally_owned_level_cell_filter,
                                dof_handler_[0]->begin_mg(mg_level));
          LevelCellFilter end(locally_owned_level_cell_filter,
                              dof_handler_[0]->end_mg(mg_level));

          Assert(additional_data.overlap_communication_computation == false,
                 ExcNotImplemented());

          if (begin != end)
            {
              if (additional_data.use_coloring)
                {
                  // TODO: we would need to handle constraints[c] for all c here
                  Assert(dof_handler_.size() == 1, ExcNotImplemented());
                  const AffineConstraints<Number> *constraints =
                    constraints_[0];

                  const auto fun = [&](const LevelCellFilter &filter) {
                    return internal::get_conflict_indices<dim, Number>(
                      filter, *constraints);
                  };
                  level_graph =
                    GraphColoring::make_graph_coloring(begin, end, fun);
                }
              else
                {
                  // If we are not using coloring, all the cells belong to the
                  // same color
                  level_graph.resize(1, std::vector<LevelCellFilter>());
                  for (auto cell = begin; cell != end; ++cell)
                    level_graph[0].emplace_back(cell);
                }
            }
          n_colors = level_graph.size();
        }

      // We need at least three colors when we are using device-aware MPI and
      // overlapping the communication
      n_cells.resize(std::max(n_colors, 3U), 0);

      for (unsigned int color = 0; color < n_colors; ++color)
        {
          if (mg_level == numbers::invalid_unsigned_int)
            n_cells[color] = graph[color].size();
          else
            n_cells[color] = level_graph[color].size();
        }

      if (update_flags & update_quadrature_points)
        mapping_info[0].q_points.resize(n_colors);
      if (update_flags & update_JxW_values)
        mapping_info[0].JxW.resize(n_colors);
      if (update_flags & update_gradients)
        mapping_info[0].inv_jacobian.resize(n_colors);
      mapping_info[0].cell_type.resize(n_colors);
      mapping_info[0].data_index_offsets.resize(n_colors);

      // Quadrature weights of the reference cell, needed on the device to
      // compute JxW from the Jacobian determinant stored for Cartesian and
      // affine cells.
      {
        const Quadrature<dim>      quad_dim(quad);
        const std::vector<double> &weights = quad_dim.get_weights();
        mapping_info[0].q_weights =
          Kokkos::View<Number *, MemorySpace::Default::kokkos_space>(
            Kokkos::view_alloc("q_weights", Kokkos::WithoutInitializing),
            weights.size());
        auto q_weights_host =
          Kokkos::create_mirror_view(mapping_info[0].q_weights);
        for (unsigned int q = 0; q < weights.size(); ++q)
          q_weights_host(q) = weights[q];
        Kokkos::deep_copy(mapping_info[0].q_weights, q_weights_host);
      }
    }


    { // Setup the global index of the first cell of each color

      first_cell.resize(n_colors);

      if (n_colors > 0)
        first_cell[0] = 0;
      for (unsigned int color = 1; color < n_colors; ++color)
        first_cell[color] = first_cell[color - 1] + n_cells[color - 1];
    }


    // Fill PerDoFHandlerData

    const unsigned int n_dof_handler = dof_handler_.size();
    dof_handler_data.resize(n_dof_handler);

    ::dealii::MemorySpace::Default::kokkos_space::execution_space exec_space;

    for (unsigned int c = 0; c < n_dof_handler; ++c)
      {
        DoFInfo &data    = dof_handler_data[c];
        data.dof_handler = dof_handler_[c];

        data.n_dofs = (mg_level == numbers::invalid_unsigned_int) ?
                        data.dof_handler->n_dofs() :
                        data.dof_handler->n_dofs(mg_level);

        const FiniteElement<dim> &fe = data.dof_handler->get_fe();

        data.fe_degree = fe.degree;
        // TODO this should be a templated parameter
        const unsigned int n_dofs_1d = data.fe_degree + 1;

        // TODO remove the limitation in the future
        AssertThrow(n_dofs_1d <= n_q_points_1d,
                    ExcMessage("n_q_points_1d must be greater than or equal to "
                               "fe_degree + 1."));

        data.dofs_per_cell        = fe.n_dofs_per_cell();
        data.n_components         = fe.n_components();
        data.scalar_dofs_per_cell = data.dofs_per_cell / data.n_components;

        ::dealii::internal::MatrixFreeFunctions::ShapeInfo<Number> shape_info(
          quad, fe);

        data.element_type     = shape_info.element_type;
        data.scratch_pad_size = internal::compute_scratch_pad_size(
          shape_info.element_type, dim, fe.degree, n_q_points_1d);

        unsigned int size_shape_values = n_dofs_1d * n_q_points_1d;

        data.shape_values =
          Kokkos::View<Number *, MemorySpace::Default::kokkos_space>(
            Kokkos::view_alloc("shape_values", Kokkos::WithoutInitializing),
            size_shape_values);
        Kokkos::deep_copy(exec_space,
                          data.shape_values,
                          Kokkos::View<Number *, Kokkos::HostSpace>(
                            shape_info.data.front().shape_values.data(),
                            size_shape_values));

        if (update_flags & update_gradients)
          {
            data.shape_gradients =
              Kokkos::View<Number *, MemorySpace::Default::kokkos_space>(
                Kokkos::view_alloc("shape_gradients",
                                   Kokkos::WithoutInitializing),
                size_shape_values);
            Kokkos::deep_copy(exec_space,
                              data.shape_gradients,
                              Kokkos::View<Number *, Kokkos::HostSpace>(
                                shape_info.data.front().shape_gradients.data(),
                                size_shape_values));


            data.co_shape_gradients =
              Kokkos::View<Number *, MemorySpace::Default::kokkos_space>(
                Kokkos::view_alloc("co_shape_gradients",
                                   Kokkos::WithoutInitializing),
                n_q_points_1d * n_q_points_1d);
            Kokkos::deep_copy(
              exec_space,
              data.co_shape_gradients,
              Kokkos::View<Number *, Kokkos::HostSpace>(
                shape_info.data.front().shape_gradients_collocation.data(),
                n_q_points_1d * n_q_points_1d));
          }

        internal::ReinitHelper<dim, Number> helper(this,
                                                   mapping,
                                                   fe,
                                                   quad,
                                                   shape_info,
                                                   *data.dof_handler,
                                                   *constraints_[c],
                                                   update_flags,
                                                   c);

        const unsigned int constraint_weights_size =
          shape_info.data.front().subface_interpolation_matrices[0].size();
        data.constraint_weights =
          Kokkos::View<Number *, MemorySpace::Default::kokkos_space>(
            Kokkos::view_alloc("constraint_weights",
                               Kokkos::WithoutInitializing),
            constraint_weights_size);
        auto constraint_weights_host =
          Kokkos::create_mirror_view(data.constraint_weights);
        for (unsigned int i = 0; i < constraint_weights_size; ++i)
          {
            constraint_weights_host[i] =
              shape_info.data.front().subface_interpolation_matrices[0][i];
          }
        Kokkos::deep_copy(exec_space,
                          data.constraint_weights,
                          constraint_weights_host);

        helper.resize(n_colors);

        IndexSet locally_relevant_dofs;
        if (comm)
          {
            if (mg_level == numbers::invalid_unsigned_int)
              locally_relevant_dofs =
                DoFTools::extract_locally_relevant_dofs(*data.dof_handler);
            else
              locally_relevant_dofs =
                DoFTools::extract_locally_relevant_level_dofs(*data.dof_handler,
                                                              mg_level);

            // A constraint can reference masters outside the ghost layer.
            IndexSet masters(locally_relevant_dofs.size());
            for (const auto &line : constraints_[c]->get_lines())
              if (locally_relevant_dofs.is_element(line.index))
                for (const auto &entry : line.entries)
                  masters.add_index(entry.first);
            locally_relevant_dofs.add_indices(masters);

            data.partitioner = std::make_shared<Utilities::MPI::Partitioner>(
              (mg_level == numbers::invalid_unsigned_int) ?
                data.dof_handler->locally_owned_dofs() :
                data.dof_handler->locally_owned_mg_dofs(mg_level),
              locally_relevant_dofs,
              *comm);
          }

        if (mg_level == numbers::invalid_unsigned_int)
          {
            for (unsigned int color = 0; color < n_colors; ++color)
              {
                helper.fill_data(exec_space,
                                 color,
                                 graph[color],
                                 data.partitioner);
              }
          }
        else
          {
            for (unsigned int color = 0; color < n_colors; ++color)
              {
                helper.fill_data(exec_space,
                                 color,
                                 level_graph[color],
                                 data.partitioner);
              }
          }

        // Constrained indices
        const AffineConstraints<Number> &constraints = *constraints_[c];
        data.n_constrained_dofs = constraints.n_constraints();

        if (data.n_constrained_dofs > 0)
          {
            std::vector<types::global_dof_index> constrained_dofs_host;
            constrained_dofs_host.reserve(data.n_constrained_dofs);
            for (const auto &line : constraints.get_lines())
              if (!data.partitioner ||
                  locally_relevant_dofs.is_element(line.index))
                constrained_dofs_host.push_back(
                  data.partitioner ?
                    data.partitioner->global_to_local(line.index) :
                    line.index);
            data.n_constrained_dofs = constrained_dofs_host.size();

            data.constrained_dofs =
              Kokkos::View<types::global_dof_index *,
                           MemorySpace::Default::kokkos_space>(
                Kokkos::view_alloc("constrained_dofs",
                                   Kokkos::WithoutInitializing),
                data.n_constrained_dofs);

            Kokkos::View<types::global_dof_index *,
                         MemorySpace::Default::kokkos_space,
                         Kokkos::MemoryTraits<Kokkos::Unmanaged>>
              constrained_dofs_host_view(constrained_dofs_host.data(),
                                         constrained_dofs_host.size());
            Kokkos::deep_copy(exec_space,
                              data.constrained_dofs,
                              constrained_dofs_host_view);
          }
      }

#if DEAL_II_KOKKOS_VERSION_GTE(3, 6, 0)
    exec_space.fence("MatrixFree::internal_reinit(): end");
#else
    exec_space.fence();
#endif
  }



  template <int dim, typename Number>
  template <typename Functor, typename VectorType>
  void
  MatrixFree<dim, Number>::serial_cell_loop(const Functor    &func,
                                            const VectorType &src,
                                            VectorType       &dst) const
  {
    Kokkos::Array<PrecomputedData, n_max_dof_handlers> colored_data;

    for (unsigned int color = 0; color < n_colors; ++color)
      if (n_cells[color] > 0)
        {
          MemorySpace::Default::kokkos_space::execution_space exec;

          using TeamPolicy = Kokkos::TeamPolicy<
            MemorySpace::Default::kokkos_space::execution_space>;
          auto team_policy =
            (this->team_size == numbers::invalid_unsigned_int) ?
              TeamPolicy(exec, n_cells[color], Kokkos::AUTO) :
              TeamPolicy(exec, n_cells[color], this->team_size);

          for (unsigned int di = 0; di < dof_handler_data.size(); ++di)
            colored_data[di] = get_data(color, di);

          internal::
            ApplyKernel<dim, Number, Functor, IsBlockVector<VectorType>::value>
              apply_kernel(
                func, dof_handler_data.size(), colored_data, src, dst);

          Kokkos::parallel_for("dealii::MatrixFree::serial_cell_loop color " +
                                 std::to_string(color),
                               team_policy,
                               apply_kernel);
        }
    Kokkos::fence();
  }



  template <int dim, typename Number>
  template <typename Functor>
  void
  MatrixFree<dim, Number>::distributed_cell_loop(
    const Functor &func,
    const LinearAlgebra::distributed::BlockVector<Number, MemorySpace::Default>
                                                                          &src,
    LinearAlgebra::distributed::BlockVector<Number, MemorySpace::Default> &dst)
    const
  {
    MemorySpace::Default::kokkos_space::execution_space exec;

    Kokkos::Array<PrecomputedData, n_max_dof_handlers> colored_data;

    // helper to process one color
    auto do_color = [&](const unsigned int color) {
      using TeamPolicy =
        Kokkos::TeamPolicy<MemorySpace::Default::kokkos_space::execution_space>;
      auto team_policy = (this->team_size == numbers::invalid_unsigned_int) ?
                           TeamPolicy(exec, n_cells[color], Kokkos::AUTO) :
                           TeamPolicy(exec, n_cells[color], this->team_size);

      for (unsigned int di = 0; di < dof_handler_data.size(); ++di)
        colored_data[di] = get_data(color, di);

      internal::ApplyKernel<dim, Number, Functor, true> apply_kernel(
        func, dof_handler_data.size(), colored_data, src, dst);

      Kokkos::parallel_for("dealii::MatrixFree::distributed_cell_loop color " +
                             std::to_string(color),
                           team_policy,
                           apply_kernel);
    };

    if (overlap_communication_computation)
      {
        src.update_ghost_values_start();

        // In parallel, it's possible that some processors do not own any
        // cells.
        if (n_cells[0] > 0)
          {
            do_color(0);
            // No fence() is necessary here.
          }

        src.update_ghost_values_finish();

        // In serial this color does not exist because there are no ghost
        // cells
        if (n_cells[1] > 0)
          {
            do_color(1);

            // We need a synchronization point because we don't want
            // device-aware MPI to start the MPI communication until the
            // kernel is done.
            Kokkos::fence();
          }

        for (unsigned int block = 0; block < dst.n_blocks(); ++block)
          dst.block(block).compress_start(block + 100, VectorOperation::add);

        // When the mesh is coarse it is possible that some processors do
        // not own any cells
        if (n_cells[2] > 0)
          do_color(2);

        for (unsigned int block = 0; block < dst.n_blocks(); ++block)
          dst.block(block).compress_finish(VectorOperation::add);
      }
    else
      {
        src.update_ghost_values();

        for (unsigned int color = 0; color < n_colors; ++color)
          if (n_cells[color] > 0)
            do_color(color);

        exec.fence();
        dst.compress(VectorOperation::add);
      }

    src.zero_out_ghost_values();
  }



  template <int dim, typename Number>
  template <typename Functor>
  void
  MatrixFree<dim, Number>::distributed_cell_loop(
    const Functor &func,
    const LinearAlgebra::distributed::Vector<Number, MemorySpace::Default> &src,
    LinearAlgebra::distributed::Vector<Number, MemorySpace::Default> &dst) const
  {
    MemorySpace::Default::kokkos_space::execution_space exec;

    // Find the correct DoFHandler based on the partitioner of the dst vector.
    unsigned int dof_handler_index = numbers::invalid_unsigned_int;
    {
      for (unsigned int i = 0; i < dof_handler_data.size(); ++i)
        {
          if (dst.get_partitioner().get() ==
              dof_handler_data[i].partitioner.get())
            {
              dof_handler_index = i;
              break;
            }
        }
    }

    AssertThrow(
      dof_handler_index != numbers::invalid_unsigned_int,
      ExcMessage(
        "Could not identify a matching DoFHandler for the vector partitioner in distributed_cell_loop()."));
    AssertThrow(
      (src.size() == 0) ||
        (src.get_partitioner().get() == dst.get_partitioner().get()),
      ExcMessage(
        "distributed_cell_loop() requires partitioners of src and dst vectors to be equal or src to be empty."));

    {
      Kokkos::Array<PrecomputedData, n_max_dof_handlers> colored_data;

      // This code is inspired to the code in TaskInfo::loop.
      if (overlap_communication_computation)
        {
          // helper to process one color
          auto do_color = [&](const unsigned int color) {
            using TeamPolicy = Kokkos::TeamPolicy<
              MemorySpace::Default::kokkos_space::execution_space>;
            auto team_policy =
              (this->team_size == numbers::invalid_unsigned_int) ?
                TeamPolicy(exec, n_cells[color], Kokkos::AUTO) :
                TeamPolicy(exec, n_cells[color], this->team_size);

            for (unsigned int di = 0; di < dof_handler_data.size(); ++di)
              colored_data[di] = get_data(color, di);

            internal::ApplyKernel<dim, Number, Functor, false> apply_kernel(
              func, dof_handler_data.size(), colored_data, src, dst);

            Kokkos::parallel_for(
              "dealii::MatrixFree::distributed_cell_loop color " +
                std::to_string(color),
              team_policy,
              apply_kernel);
          };

          src.update_ghost_values_start(0);

          // In parallel, it's possible that some processors do not own any
          // cells.
          if (n_cells[0] > 0)
            {
              do_color(0);
              // No fence() is necessary here.
            }

          src.update_ghost_values_finish();

          // In serial this color does not exist because there are no ghost
          // cells
          if (n_cells[1] > 0)
            {
              do_color(1);

              // We need a synchronization point because we don't want
              // device-aware MPI to start the MPI communication until the
              // kernel is done.
              Kokkos::fence();
            }

          dst.compress_start(0, VectorOperation::add);
          // When the mesh is coarse it is possible that some processors do
          // not own any cells
          if (n_cells[2] > 0)
            do_color(2);
          dst.compress_finish(VectorOperation::add);
        }
      else
        {
          src.update_ghost_values();

          // Execute the loop on the cells
          for (unsigned int color = 0; color < n_colors; ++color)
            if (n_cells[color] > 0)
              {
                using TeamPolicy = Kokkos::TeamPolicy<
                  MemorySpace::Default::kokkos_space::execution_space>;
                auto team_policy =
                  (this->team_size == numbers::invalid_unsigned_int) ?
                    TeamPolicy(exec, n_cells[color], Kokkos::AUTO) :
                    TeamPolicy(exec, n_cells[color], this->team_size);

                for (unsigned int di = 0; di < dof_handler_data.size(); ++di)
                  colored_data[di] = get_data(color, di);

                internal::ApplyKernel<dim, Number, Functor, false> apply_kernel(
                  func, dof_handler_data.size(), colored_data, src, dst);

                Kokkos::parallel_for(
                  "dealii::MatrixFree::distributed_cell_loop color " +
                    std::to_string(color),
                  team_policy,
                  apply_kernel);
              }

          exec.fence();
          dst.compress(VectorOperation::add);
        }

      src.zero_out_ghost_values();
    }
  }

} // namespace Portable

DEAL_II_NAMESPACE_CLOSE

#endif
