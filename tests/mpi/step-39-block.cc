// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2010 - 2023 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

/*
 * Test RelaxationBlockJacobi in parallel
 */

#include <deal.II/base/function_lib.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/distributed/grid_refinement.h>

#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_dgp.h>
#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/filtered_iterator.h>
#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/block_vector.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/relaxation_block.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/lac/trilinos_sparse_matrix.h>

#include <deal.II/meshworker/mesh_loop.h>

#include <deal.II/multigrid/mg_coarse.h>
#include <deal.II/multigrid/mg_matrix.h>
#include <deal.II/multigrid/mg_smoother.h>
#include <deal.II/multigrid/mg_tools.h>
#include <deal.II/multigrid/mg_transfer.h>
#include <deal.II/multigrid/multigrid.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools.h>

#include <iostream>

#include "../tests.h"

#include "../laplace_interior_penalty.h"

namespace Step39
{
  Functions::SlitSingularityFunction<2> exact_solution;



  // FEValues objects on cells, boundary faces, and both sides of interior
  // faces (possibly subfaces) for MeshWorker::mesh_loop() on active cells and
  // on multigrid levels.
  template <int dim>
  struct ScratchData
  {
    ScratchData(const Mapping<dim>        &mapping,
                const FiniteElement<dim>  &fe,
                const Quadrature<dim>     &cell_quadrature,
                const Quadrature<dim - 1> &boundary_quadrature,
                const Quadrature<dim - 1> &face_quadrature,
                const UpdateFlags          cell_flags,
                const UpdateFlags          boundary_flags,
                const UpdateFlags          face_flags)
      : fe_values(mapping, fe, cell_quadrature, cell_flags)
      , boundary_values(mapping, fe, boundary_quadrature, boundary_flags)
      , face_values(mapping, fe, face_quadrature, face_flags)
      , subface_values(mapping, fe, face_quadrature, face_flags)
      , neighbor_face_values(mapping, fe, face_quadrature, face_flags)
      , neighbor_subface_values(mapping, fe, face_quadrature, face_flags)
    {}

    ScratchData(const ScratchData<dim> &other)
      : ScratchData(other.fe_values.get_mapping(),
                    other.fe_values.get_fe(),
                    other.fe_values.get_quadrature(),
                    other.boundary_values.get_quadrature(),
                    other.face_values.get_quadrature(),
                    other.fe_values.get_update_flags(),
                    other.boundary_values.get_update_flags(),
                    other.face_values.get_update_flags())
    {}

    // Reinitialize the face values on both sides of the face between face f
    // (subface sf) of cell and face nf (subface nsf) of neighbor, with the
    // arguments of a MeshWorker::mesh_loop() face worker.
    template <typename Iterator>
    std::pair<const FEFaceValuesBase<dim> &, const FEFaceValuesBase<dim> &>
    reinit(const Iterator    &cell,
           const unsigned int f,
           const unsigned int sf,
           const Iterator    &neighbor,
           const unsigned int nf,
           const unsigned int nsf)
    {
      const FEFaceValuesBase<dim> *fe1 = &face_values;
      if (sf == numbers::invalid_unsigned_int)
        face_values.reinit(cell, f);
      else
        {
          subface_values.reinit(cell, f, sf);
          fe1 = &subface_values;
        }
      const FEFaceValuesBase<dim> *fe2 = &neighbor_face_values;
      if (nsf == numbers::invalid_unsigned_int)
        neighbor_face_values.reinit(neighbor, nf);
      else
        {
          neighbor_subface_values.reinit(neighbor, nf, nsf);
          fe2 = &neighbor_subface_values;
        }
      return {*fe1, *fe2};
    }

    FEValues<dim>        fe_values;
    FEFaceValues<dim>    boundary_values;
    FEFaceValues<dim>    face_values;
    FESubfaceValues<dim> subface_values;
    FEFaceValues<dim>    neighbor_face_values;
    FESubfaceValues<dim> neighbor_subface_values;
  };



  // The DoF indices of an active cell, or the level DoF indices of a level
  // cell.
  template <typename Iterator>
  std::vector<types::global_dof_index>
  get_indices(const Iterator &cell)
  {
    std::vector<types::global_dof_index> indices(
      cell->get_fe().n_dofs_per_cell());
    if (cell->is_level_cell())
      cell->get_mg_dof_indices(indices);
    else
      cell->get_dof_indices(indices);
    return indices;
  }



  struct MatrixCopyData
  {
    struct FaceData
    {
      unsigned int                         level_1;
      unsigned int                         level_2;
      FullMatrix<double>                   matrix_11;
      FullMatrix<double>                   matrix_12;
      FullMatrix<double>                   matrix_21;
      FullMatrix<double>                   matrix_22;
      std::vector<types::global_dof_index> dof_indices_1;
      std::vector<types::global_dof_index> dof_indices_2;
    };

    unsigned int                         level;
    FullMatrix<double>                   cell_matrix;
    std::vector<types::global_dof_index> dof_indices;
    std::vector<FaceData>                face_data;
  };



  // The local matrices of the interior penalty method, see
  // tests/laplace_interior_penalty.h.
  template <int dim, typename Iterator>
  void
  matrix_cell_worker(const Iterator   &cell,
                     ScratchData<dim> &scratch_data,
                     MatrixCopyData   &copy)
  {
    const unsigned int n_dofs = cell->get_fe().n_dofs_per_cell();
    scratch_data.fe_values.reinit(cell);
    copy.level = cell->level();
    copy.cell_matrix.reinit(n_dofs, n_dofs);
    copy.dof_indices = get_indices(cell);
    copy.face_data.clear();
    LaplaceInteriorPenalty::cell_matrix(copy.cell_matrix,
                                        scratch_data.fe_values);
  }



  template <int dim, typename Iterator>
  void
  matrix_boundary_worker(const Iterator    &cell,
                         const unsigned int face_no,
                         ScratchData<dim>  &scratch_data,
                         MatrixCopyData    &copy)
  {
    const unsigned int deg = cell->get_fe().tensor_degree();
    scratch_data.boundary_values.reinit(cell, face_no);
    LaplaceInteriorPenalty::nitsche_matrix(
      copy.cell_matrix,
      scratch_data.boundary_values,
      LaplaceInteriorPenalty::compute_penalty(
        cell, face_no, cell, face_no, deg, deg));
  }



  template <int dim, typename Iterator>
  void
  matrix_face_worker(const Iterator    &cell,
                     const unsigned int f,
                     const unsigned int sf,
                     const Iterator    &neighbor,
                     const unsigned int nf,
                     const unsigned int nsf,
                     ScratchData<dim>  &scratch_data,
                     MatrixCopyData    &copy)
  {
    const unsigned int deg    = cell->get_fe().tensor_degree();
    const unsigned int n_dofs = cell->get_fe().n_dofs_per_cell();
    const auto [fe1, fe2] = scratch_data.reinit(cell, f, sf, neighbor, nf, nsf);

    MatrixCopyData::FaceData &face = copy.face_data.emplace_back();
    face.level_1                   = cell->level();
    face.level_2                   = neighbor->level();
    face.matrix_11.reinit(n_dofs, n_dofs);
    face.matrix_12.reinit(n_dofs, n_dofs);
    face.matrix_21.reinit(n_dofs, n_dofs);
    face.matrix_22.reinit(n_dofs, n_dofs);
    face.dof_indices_1 = get_indices(cell);
    face.dof_indices_2 = get_indices(neighbor);
    LaplaceInteriorPenalty::ip_matrix(
      face.matrix_11,
      face.matrix_12,
      face.matrix_21,
      face.matrix_22,
      fe1,
      fe2,
      LaplaceInteriorPenalty::compute_penalty(cell, f, neighbor, nf, deg, deg));
  }



  struct VectorCopyData
  {
    Vector<double>                       cell_vector;
    std::vector<types::global_dof_index> dof_indices;
  };



  // A cell indicator with the index of the cell in the vector of all active
  // cells (stored as the user index).
  struct EstimatorCopyData
  {
    std::vector<std::pair<unsigned int, double>> indicators;
  };



  template <int dim>
  class InteriorPenaltyProblem
  {
  public:
    InteriorPenaltyProblem(const FiniteElement<dim> &fe);

    void
    run(unsigned int n_steps);

  private:
    void
    setup_system();
    void
    assemble_matrix();
    void
    assemble_mg_matrix();
    void
    assemble_right_hand_side();
    double
    estimate();
    void
    solve();

    parallel::distributed::Triangulation<dim> triangulation;
    const MappingQ<dim>                       mapping;
    const FiniteElement<dim>                 &fe;
    DoFHandler<dim>                           dof_handler;

    IndexSet locally_relevant_set;

    TrilinosWrappers::SparseMatrix matrix;
    TrilinosWrappers::MPI::Vector  solution;
    TrilinosWrappers::MPI::Vector  right_hand_side;
    BlockVector<double>            estimates;

    MGLevelObject<TrilinosWrappers::SparseMatrix> mg_matrix;

    MGLevelObject<TrilinosWrappers::SparseMatrix> mg_matrix_dg_down;
    MGLevelObject<TrilinosWrappers::SparseMatrix> mg_matrix_dg_up;
  };


  template <int dim>
  InteriorPenaltyProblem<dim>::InteriorPenaltyProblem(
    const FiniteElement<dim> &fe)
    : triangulation(MPI_COMM_WORLD,
                    Triangulation<dim>::limit_level_difference_at_vertices,
                    parallel::distributed::Triangulation<
                      dim>::construct_multigrid_hierarchy)
    , mapping(1)
    , fe(fe)
    , dof_handler(triangulation)
    , estimates(1)
  {
    GridGenerator::hyper_L(triangulation, -1, 1);
  }


  template <int dim>
  void
  InteriorPenaltyProblem<dim>::setup_system()
  {
    dof_handler.distribute_dofs(fe);
    dof_handler.distribute_mg_dofs();

    locally_relevant_set = DoFTools::extract_locally_relevant_dofs(dof_handler);
    solution.reinit(dof_handler.locally_owned_dofs(), MPI_COMM_WORLD);
    right_hand_side.reinit(dof_handler.locally_owned_dofs(), MPI_COMM_WORLD);

    DynamicSparsityPattern c_sparsity(dof_handler.n_dofs(),
                                      dof_handler.n_dofs(),
                                      locally_relevant_set);
    DoFTools::make_flux_sparsity_pattern(dof_handler, c_sparsity);
    SparsityTools::distribute_sparsity_pattern(c_sparsity,
                                               dof_handler.locally_owned_dofs(),
                                               MPI_COMM_WORLD,
                                               locally_relevant_set);
    matrix.reinit(dof_handler.locally_owned_dofs(), c_sparsity, MPI_COMM_WORLD);

    const unsigned int n_levels = triangulation.n_global_levels();
    mg_matrix.resize(0, n_levels - 1);
    mg_matrix.clear_elements();
    mg_matrix_dg_up.resize(0, n_levels - 1);
    mg_matrix_dg_up.clear_elements();
    mg_matrix_dg_down.resize(0, n_levels - 1);
    mg_matrix_dg_down.clear_elements();

    for (unsigned int level = mg_matrix.min_level();
         level <= mg_matrix.max_level();
         ++level)
      {
        const IndexSet relevant_dofs =
          DoFTools::extract_locally_relevant_level_dofs(dof_handler, level);
        DynamicSparsityPattern c_sparsity(dof_handler.n_dofs(level),
                                          dof_handler.n_dofs(level),
                                          relevant_dofs);
        MGTools::make_flux_sparsity_pattern(dof_handler, c_sparsity, level);
        SparsityTools::distribute_sparsity_pattern(
          c_sparsity,
          dof_handler.locally_owned_mg_dofs(level),
          MPI_COMM_WORLD,
          relevant_dofs);
        mg_matrix[level].reinit(dof_handler.locally_owned_mg_dofs(level),
                                dof_handler.locally_owned_mg_dofs(level),
                                c_sparsity,
                                MPI_COMM_WORLD);

        if (level > 0)
          {
            // The rows belong to coarser neighbors of our cells, so store
            // all rows:
            const IndexSet all_rows =
              complete_index_set(dof_handler.n_dofs(level - 1));
            DynamicSparsityPattern ci_sparsity(dof_handler.n_dofs(level - 1),
                                               dof_handler.n_dofs(level),
                                               all_rows);
            MGTools::make_flux_sparsity_pattern_edge(dof_handler,
                                                     ci_sparsity,
                                                     level);
            SparsityTools::distribute_sparsity_pattern(
              ci_sparsity,
              dof_handler.locally_owned_mg_dofs(level - 1),
              MPI_COMM_WORLD,
              all_rows);

            mg_matrix_dg_up[level].reinit(
              dof_handler.locally_owned_mg_dofs(level - 1),
              dof_handler.locally_owned_mg_dofs(level),
              ci_sparsity,
              MPI_COMM_WORLD);
            mg_matrix_dg_down[level].reinit(
              dof_handler.locally_owned_mg_dofs(level - 1),
              dof_handler.locally_owned_mg_dofs(level),
              ci_sparsity,
              MPI_COMM_WORLD);
          }
      }
  }


  template <int dim>
  void
  InteriorPenaltyProblem<dim>::assemble_matrix()
  {
    using Iterator = typename DoFHandler<dim>::active_cell_iterator;
    const unsigned int     n_gauss = fe.tensor_degree() + 1;
    const UpdateFlags      flags   = update_values | update_gradients |
                                     update_JxW_values | update_normal_vectors;
    const ScratchData<dim> scratch_data(mapping,
                                        fe,
                                        QGauss<dim>(n_gauss),
                                        QGauss<dim - 1>(n_gauss),
                                        QGauss<dim - 1>(n_gauss),
                                        update_values | update_gradients |
                                          update_JxW_values,
                                        flags,
                                        flags);

    MeshWorker::mesh_loop(
      filter_iterators(dof_handler.active_cell_iterators(),
                       IteratorFilters::LocallyOwnedCell()),
      matrix_cell_worker<dim, Iterator>,
      [&](const MatrixCopyData &copy) {
        matrix.add(copy.dof_indices, copy.dof_indices, copy.cell_matrix);
        for (const auto &face : copy.face_data)
          {
            matrix.add(face.dof_indices_1, face.dof_indices_1, face.matrix_11);
            matrix.add(face.dof_indices_1, face.dof_indices_2, face.matrix_12);
            matrix.add(face.dof_indices_2, face.dof_indices_1, face.matrix_21);
            matrix.add(face.dof_indices_2, face.dof_indices_2, face.matrix_22);
          }
      },
      scratch_data,
      MatrixCopyData(),
      MeshWorker::assemble_own_cells | MeshWorker::assemble_boundary_faces |
        MeshWorker::assemble_own_interior_faces_once |
        MeshWorker::assemble_ghost_faces_once,
      matrix_boundary_worker<dim, Iterator>,
      matrix_face_worker<dim, Iterator>);

    matrix.compress(VectorOperation::add);
  }


  template <int dim>
  void
  InteriorPenaltyProblem<dim>::assemble_mg_matrix()
  {
    using Iterator = typename DoFHandler<dim>::level_cell_iterator;
    const unsigned int     n_gauss = fe.tensor_degree() + 1;
    const UpdateFlags      flags   = update_values | update_gradients |
                                     update_JxW_values | update_normal_vectors;
    const ScratchData<dim> scratch_data(mapping,
                                        fe,
                                        QGauss<dim>(n_gauss),
                                        QGauss<dim - 1>(n_gauss),
                                        QGauss<dim - 1>(n_gauss),
                                        update_values | update_gradients |
                                          update_JxW_values,
                                        flags,
                                        flags);

    // Faces between levels go into the level matrix of the fine cell and
    // into the edge flux matrices.
    MeshWorker::mesh_loop(
      filter_iterators(dof_handler.mg_cell_iterators(),
                       IteratorFilters::LocallyOwnedLevelCell()),
      matrix_cell_worker<dim, Iterator>,
      [&](const MatrixCopyData &copy) {
        mg_matrix[copy.level].add(copy.dof_indices,
                                  copy.dof_indices,
                                  copy.cell_matrix);
        for (const auto &face : copy.face_data)
          if (face.level_1 == face.level_2)
            {
              mg_matrix[face.level_1].add(face.dof_indices_1,
                                          face.dof_indices_1,
                                          face.matrix_11);
              mg_matrix[face.level_1].add(face.dof_indices_1,
                                          face.dof_indices_2,
                                          face.matrix_12);
              mg_matrix[face.level_1].add(face.dof_indices_2,
                                          face.dof_indices_1,
                                          face.matrix_21);
              mg_matrix[face.level_1].add(face.dof_indices_2,
                                          face.dof_indices_2,
                                          face.matrix_22);
            }
          else
            {
              Assert(face.level_1 > face.level_2, ExcInternalError());
              mg_matrix[face.level_1].add(face.dof_indices_1,
                                          face.dof_indices_1,
                                          face.matrix_11);
              for (unsigned int j = 0; j < face.dof_indices_2.size(); ++j)
                for (unsigned int k = 0; k < face.dof_indices_1.size(); ++k)
                  {
                    mg_matrix_dg_up[face.level_1].add(face.dof_indices_2[j],
                                                      face.dof_indices_1[k],
                                                      face.matrix_12(k, j));
                    mg_matrix_dg_down[face.level_1].add(face.dof_indices_2[j],
                                                        face.dof_indices_1[k],
                                                        face.matrix_21(j, k));
                  }
            }
      },
      scratch_data,
      MatrixCopyData(),
      MeshWorker::assemble_own_cells | MeshWorker::assemble_boundary_faces |
        MeshWorker::assemble_own_interior_faces_once |
        MeshWorker::assemble_ghost_faces_once,
      matrix_boundary_worker<dim, Iterator>,
      matrix_face_worker<dim, Iterator>);

    for (unsigned int level = mg_matrix.min_level();
         level <= mg_matrix.max_level();
         ++level)
      {
        mg_matrix[level].compress(VectorOperation::add);
        if (level > mg_matrix.min_level())
          {
            mg_matrix_dg_up[level].compress(VectorOperation::add);
            mg_matrix_dg_down[level].compress(VectorOperation::add);
          }
      }
  }


  template <int dim>
  void
  InteriorPenaltyProblem<dim>::assemble_right_hand_side()
  {
    using Iterator = typename DoFHandler<dim>::active_cell_iterator;
    const unsigned int     n_gauss = fe.tensor_degree() + 1;
    const UpdateFlags      flags   = update_quadrature_points | update_values |
                                     update_gradients | update_JxW_values |
                                     update_normal_vectors;
    const ScratchData<dim> scratch_data(mapping,
                                        fe,
                                        QGauss<dim>(n_gauss),
                                        QGauss<dim - 1>(n_gauss),
                                        QGauss<dim - 1>(n_gauss),
                                        update_quadrature_points |
                                          update_values | update_gradients |
                                          update_JxW_values,
                                        flags,
                                        flags);

    // Only the boundary terms of Nitsche's method contribute.
    MeshWorker::mesh_loop(
      filter_iterators(dof_handler.active_cell_iterators(),
                       IteratorFilters::LocallyOwnedCell()),
      [](const Iterator &cell, ScratchData<dim> &, VectorCopyData &copy) {
        copy.cell_vector.reinit(cell->get_fe().n_dofs_per_cell());
        copy.dof_indices = get_indices(cell);
      },
      [&](const VectorCopyData &copy) {
        right_hand_side.add(copy.dof_indices, copy.cell_vector);
      },
      scratch_data,
      VectorCopyData(),
      MeshWorker::assemble_own_cells | MeshWorker::assemble_boundary_faces,
      [](const Iterator    &cell,
         const unsigned int face_no,
         ScratchData<dim>  &scratch_data,
         VectorCopyData    &copy) {
        FEFaceValues<dim> &fe = scratch_data.boundary_values;
        fe.reinit(cell, face_no);
        std::vector<double> boundary_values(fe.n_quadrature_points);
        exact_solution.value_list(fe.get_quadrature_points(), boundary_values);

        const unsigned int deg = fe.get_fe().tensor_degree();
        const double penalty = 2. * deg * (deg + 1) *
                               cell->face(face_no)->measure() / cell->measure();

        for (unsigned k = 0; k < fe.n_quadrature_points; ++k)
          for (unsigned int i = 0; i < fe.dofs_per_cell; ++i)
            copy.cell_vector(i) +=
              (-fe.shape_value(i, k) * penalty * boundary_values[k] +
               (fe.normal_vector(k) * fe.shape_grad(i, k)) *
                 boundary_values[k]) *
              fe.JxW(k);
      });

    right_hand_side.compress(VectorOperation::add);
    right_hand_side *= -1.;
  }


  template <int dim>
  void
  InteriorPenaltyProblem<dim>::solve()
  {
    SolverControl                           control(1000, 1.e-12);
    SolverCG<TrilinosWrappers::MPI::Vector> solver(control);

    MGTransferPrebuilt<TrilinosWrappers::MPI::Vector> mg_transfer;
    mg_transfer.build(dof_handler);

    SolverControl coarse_solver_control(1000, 1e-10, false, false);
    SolverCG<TrilinosWrappers::MPI::Vector> coarse_solver(
      coarse_solver_control);
    PreconditionIdentity            identity;
    TrilinosWrappers::SparseMatrix &coarse_matrix = mg_matrix[0];
    MGCoarseGridIterativeSolver<TrilinosWrappers::MPI::Vector,
                                SolverCG<TrilinosWrappers::MPI::Vector>,
                                TrilinosWrappers::SparseMatrix,
                                PreconditionIdentity>
      coarse_grid_solver(coarse_solver, coarse_matrix, identity);

    using Smoother = RelaxationBlockJacobi<TrilinosWrappers::SparseMatrix,
                                           double,
                                           TrilinosWrappers::MPI::Vector>;

    MGLevelObject<typename Smoother::AdditionalData> smoother_data;
    smoother_data.resize(0, triangulation.n_levels() - 1);
    mg::SmootherRelaxation<Smoother, TrilinosWrappers::MPI::Vector> mg_smoother;

    MGLevelObject<TrilinosWrappers::MPI::Vector> temp_vectors(
      0, triangulation.n_levels() - 1);


    for (unsigned int l = smoother_data.min_level() + 1;
         l <= smoother_data.max_level();
         ++l)
      {
        DoFTools::make_cell_patches(smoother_data[l].block_list,
                                    this->dof_handler,
                                    l);
        if (smoother_data[l].block_list.n_rows() > 0)
          smoother_data[l].block_list.compress();
        smoother_data[l].relaxation = 0.7;
        smoother_data[l].inversion  = PreconditionBlockBase<double>::svd;
        TrilinosWrappers::MPI::Vector *ghost = &(temp_vectors[l]);
        const IndexSet                 relevant_dofs =
          DoFTools::extract_locally_relevant_level_dofs(dof_handler, l);
        ghost->reinit(dof_handler.locally_owned_mg_dofs(l),
                      relevant_dofs,
                      MPI_COMM_WORLD);
        smoother_data[l].temp_ghost_vector = ghost;
      }

    mg_smoother.initialize(mg_matrix, smoother_data);
    mg_smoother.set_steps(2);
    mg_smoother.set_variable(false);

    mg::Matrix<TrilinosWrappers::MPI::Vector> mgmatrix(mg_matrix);
    mg::Matrix<TrilinosWrappers::MPI::Vector> mgdown(mg_matrix_dg_down);
    mg::Matrix<TrilinosWrappers::MPI::Vector> mgup(mg_matrix_dg_up);

    Multigrid<TrilinosWrappers::MPI::Vector> mg(
      mgmatrix, coarse_grid_solver, mg_transfer, mg_smoother, mg_smoother);
    mg.set_edge_flux_matrices(mgdown, mgup);

    PreconditionMG<dim,
                   TrilinosWrappers::MPI::Vector,
                   MGTransferPrebuilt<TrilinosWrappers::MPI::Vector>>
      preconditioner(dof_handler, mg, mg_transfer);
    solver.solve(matrix, solution, right_hand_side, preconditioner);
  }


  template <int dim>
  double
  InteriorPenaltyProblem<dim>::estimate()
  {
    using Iterator = typename DoFHandler<dim>::active_cell_iterator;

    TrilinosWrappers::MPI::Vector ghost;
    ghost.reinit(locally_relevant_set, MPI_COMM_WORLD);
    ghost = solution;

    std::vector<unsigned int> old_user_indices;
    triangulation.save_user_indices(old_user_indices);

    estimates.block(0).reinit(triangulation.n_active_cells());
    unsigned int i = 0;
    for (typename Triangulation<dim>::active_cell_iterator cell =
           triangulation.begin_active();
         cell != triangulation.end();
         ++cell, ++i)
      cell->set_user_index(i);

    const unsigned int     n_gauss = fe.tensor_degree() + 1;
    const ScratchData<dim> scratch_data(mapping,
                                        fe,
                                        QGauss<dim>(n_gauss),
                                        QGauss<dim - 1>(n_gauss + 1),
                                        QGauss<dim - 1>(n_gauss),
                                        update_hessians | update_JxW_values,
                                        update_quadrature_points |
                                          update_values | update_gradients |
                                          update_JxW_values |
                                          update_normal_vectors,
                                        update_values | update_gradients |
                                          update_JxW_values |
                                          update_normal_vectors);

    // The indicator of a cell is the sum of the square roots of the cell
    // and boundary face integrals and half the square roots of the interior
    // face integrals. Faces to ghost cells are integrated on
    // both processes so that each one has the full information for its own
    // cells without communication.
    MeshWorker::mesh_loop(
      dof_handler.active_cell_iterators(),
      [&](const Iterator    &cell,
          ScratchData<dim>  &scratch_data,
          EstimatorCopyData &copy) {
        FEValues<dim> &fe = scratch_data.fe_values;
        fe.reinit(cell);
        std::vector<Tensor<2, dim>> DDuh(fe.n_quadrature_points);
        fe.get_function_hessians(ghost, DDuh);

        double value = 0.;
        for (unsigned k = 0; k < fe.n_quadrature_points; ++k)
          {
            const double t = cell->diameter() * trace(DDuh[k]);
            value += t * t * fe.JxW(k);
          }
        copy.indicators.clear();
        copy.indicators.emplace_back(cell->user_index(), std::sqrt(value));
      },
      [&](const EstimatorCopyData &copy) {
        for (const auto &[index, value] : copy.indicators)
          estimates.block(0)(index) += value;
      },
      scratch_data,
      EstimatorCopyData(),
      MeshWorker::assemble_own_cells | MeshWorker::assemble_boundary_faces |
        MeshWorker::assemble_own_interior_faces_once |
        MeshWorker::assemble_ghost_faces_both,
      [&](const Iterator    &cell,
          const unsigned int face_no,
          ScratchData<dim>  &scratch_data,
          EstimatorCopyData &copy) {
        FEFaceValues<dim> &fe = scratch_data.boundary_values;
        fe.reinit(cell, face_no);
        std::vector<double> boundary_values(fe.n_quadrature_points);
        exact_solution.value_list(fe.get_quadrature_points(), boundary_values);
        std::vector<double> uh(fe.n_quadrature_points);
        fe.get_function_values(ghost, uh);

        const unsigned int deg = fe.get_fe().tensor_degree();
        const double penalty = 2. * deg * (deg + 1) *
                               cell->face(face_no)->measure() / cell->measure();
        double       value   = 0.;
        for (unsigned k = 0; k < fe.n_quadrature_points; ++k)
          value += penalty * (boundary_values[k] - uh[k]) *
                   (boundary_values[k] - uh[k]) * fe.JxW(k);
        copy.indicators.emplace_back(cell->user_index(), std::sqrt(value));
      },
      [&](const Iterator    &cell,
          const unsigned int f,
          const unsigned int sf,
          const Iterator    &neighbor,
          const unsigned int nf,
          const unsigned int nsf,
          ScratchData<dim>  &scratch_data,
          EstimatorCopyData &copy) {
        const auto [fe, fe2] =
          scratch_data.reinit(cell, f, sf, neighbor, nf, nsf);
        std::vector<double>         uh1(fe.n_quadrature_points);
        std::vector<double>         uh2(fe.n_quadrature_points);
        std::vector<Tensor<1, dim>> Duh1(fe.n_quadrature_points);
        std::vector<Tensor<1, dim>> Duh2(fe.n_quadrature_points);
        fe.get_function_values(ghost, uh1);
        fe2.get_function_values(ghost, uh2);
        fe.get_function_gradients(ghost, Duh1);
        fe2.get_function_gradients(ghost, Duh2);

        const unsigned int deg = fe.get_fe().tensor_degree();
        const double       penalty1 =
          deg * (deg + 1) * cell->face(f)->measure() / cell->measure();
        const double penalty2 =
          deg * (deg + 1) * neighbor->face(nf)->measure() / neighbor->measure();
        const double penalty = penalty1 + penalty2;
        const double h       = cell->face(f)->measure();
        double       value   = 0.;
        for (unsigned k = 0; k < fe.n_quadrature_points; ++k)
          {
            const double diff1 = uh1[k] - uh2[k];
            const double diff2 =
              fe.normal_vector(k) * Duh1[k] - fe.normal_vector(k) * Duh2[k];
            value += (penalty * diff1 * diff1 + h * diff2 * diff2) * fe.JxW(k);
          }
        value = std::sqrt(value);

        // Each of the two cells gets half of the value. Do not fill values
        // if cells are ghost cells because we don't communicate.
        if (cell->is_locally_owned())
          copy.indicators.emplace_back(cell->user_index(), .5 * value);
        if (neighbor->is_locally_owned())
          copy.indicators.emplace_back(neighbor->user_index(), .5 * value);
      });

    triangulation.load_user_indices(old_user_indices);
    // estimates is a BlockVector<double> (so serial) on each processor
    // with one entry per active cell. Note that only the locally owned
    // cells are !=0, so summing the contributions of l2_norm() over all
    // processors is the right way to do this.
    double local_norm = estimates.block(0).l2_norm();
    local_norm *= local_norm;
    return std::sqrt(Utilities::MPI::sum(local_norm, MPI_COMM_WORLD));
  }

  template <int dim>
  void
  InteriorPenaltyProblem<dim>::run(unsigned int n_steps)
  {
    deallog << "Element: " << fe.get_name() << std::endl;
    for (unsigned int s = 0; s < n_steps; ++s)
      {
        deallog << "Step " << s << std::endl;
        if (estimates.block(0).size() == 0)
          triangulation.refine_global(1);
        else
          {
            parallel::distributed::GridRefinement::
              refine_and_coarsen_fixed_fraction(triangulation,
                                                estimates.block(0),
                                                0.5,
                                                0.0);
            triangulation.execute_coarsening_and_refinement();
          }

        deallog << "Triangulation " << triangulation.n_global_active_cells()
                << " cells, " << triangulation.n_global_levels() << " levels"
                << std::endl;

        setup_system();
        deallog << "DoFHandler " << dof_handler.n_dofs() << " dofs, level dofs";
        for (unsigned int l = 0; l < triangulation.n_global_levels(); ++l)
          deallog << ' ' << dof_handler.n_dofs(l);
        deallog << std::endl;

        deallog << "Assemble matrix" << std::endl;
        assemble_matrix();
        deallog << "Assemble multilevel matrix" << std::endl;
        assemble_mg_matrix();
        deallog << "Assemble right hand side" << std::endl;
        assemble_right_hand_side();
        deallog << "Solve" << std::endl;
        solve();
        // error();
        deallog << "Estimate " << estimate() << std::endl;
        // output_results(s);
      }
  }
} // namespace Step39



int
main(int argc, char *argv[])
{
  using namespace Step39;

  Utilities::MPI::MPI_InitFinalize mpi_initialization(
    argc, argv, testing_max_num_threads());
  MPILogInitAll log;

  FE_DGQ<2>                 fe1(2);
  InteriorPenaltyProblem<2> test1(fe1);
  test1.run(6);
  return 0;
}
