// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2024 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#ifndef dealii_trilinos_tpetra_sparse_matrix_templates_h
#define dealii_trilinos_tpetra_sparse_matrix_templates_h

#include <deal.II/base/config.h>

#include <deal.II/base/types.h>

#include <deal.II/lac/trilinos_tpetra_types.h>

#ifdef DEAL_II_TRILINOS_WITH_TPETRA

#  include <deal.II/lac/dynamic_sparsity_pattern.h>
#  include <deal.II/lac/full_matrix.h>
#  include <deal.II/lac/la_parallel_vector.h>
#  include <deal.II/lac/trilinos_tpetra_sparse_matrix.h>
#  include <deal.II/lac/trilinos_tpetra_sparsity_pattern.h>

#  include <boost/container/small_vector.hpp>

#  include <Tpetra_computeRowAndColumnOneNorms.hpp>

#endif // DEAL_II_TRILINOS_WITH_TPETRA

DEAL_II_NAMESPACE_OPEN

#ifdef DEAL_II_TRILINOS_WITH_TPETRA
namespace LinearAlgebra
{

  namespace TpetraWrappers
  {
    namespace internal
    {
      template <typename Number, typename MemorySpace>
      void
      apply(const SparseMatrix<Number, MemorySpace> &M,
            const Vector<Number, MemorySpace>       &src,
            Vector<Number, MemorySpace>             &dst,
            Teuchos::ETransp                         mode = Teuchos::NO_TRANS,
            Number alpha = Teuchos::ScalarTraits<Number>::one(),
            Number beta  = Teuchos::ScalarTraits<Number>::zero())
      {
        Assert(
          &src != &dst,
          (typename SparseMatrix<double,
                                 MemorySpace>::ExcSourceEqualsDestination()));
        Assert(M.trilinos_matrix().isFillComplete(),
               (typename SparseMatrix<double,
                                      MemorySpace>::ExcMatrixNotCompressed()));

        if (mode == Teuchos::NO_TRANS)
          {
            Assert(src.trilinos_vector().getMap()->isSameAs(
                     *M.trilinos_matrix().getDomainMap()),
                   (typename SparseMatrix<double,
                                          MemorySpace>::ExcColMapMismatch()));
            Assert(
              dst.trilinos_vector().getMap()->isSameAs(
                *M.trilinos_matrix().getRangeMap()),
              (typename SparseMatrix<double,
                                     MemorySpace>::ExcDomainMapMismatch()));
          }
        else
          {
            Assert(dst.trilinos_vector().getMap()->isSameAs(
                     *M.trilinos_matrix().getDomainMap()),
                   (typename SparseMatrix<double,
                                          MemorySpace>::ExcColMapMismatch()));
            Assert(
              src.trilinos_vector().getMap()->isSameAs(
                *M.trilinos_matrix().getRangeMap()),
              (typename SparseMatrix<double,
                                     MemorySpace>::ExcDomainMapMismatch()));
          }

        M.trilinos_matrix().apply(
          src.trilinos_vector(), dst.trilinos_vector(), mode, alpha, beta);
      }



      template <typename Number, typename MemorySpace>
      void
      apply(const SparseMatrix<Number, MemorySpace> &M,
            const dealii::Vector<Number>            &src,
            dealii::Vector<Number>                  &dst,
            Teuchos::ETransp                         mode = Teuchos::NO_TRANS,
            Number alpha = Teuchos::ScalarTraits<Number>::one(),
            Number beta  = Teuchos::ScalarTraits<Number>::zero())
      {
        Assert(
          &src != &dst,
          (typename SparseMatrix<double,
                                 MemorySpace>::ExcSourceEqualsDestination()));
        Assert(M.trilinos_matrix().isFillComplete(),
               (typename SparseMatrix<double,
                                      MemorySpace>::ExcMatrixNotCompressed()));

        // get the size of the input vectors:
        const size_type dst_local_size = dst.end() - dst.begin();
        const size_type src_local_size = src.end() - src.begin();

        // For the dst vector:
        Kokkos::View<Number **, Kokkos::LayoutLeft, Kokkos::HostSpace>
          kokkos_view_dst(dst.begin(), dst_local_size, 1);

        // get a Kokkos::DualView
        auto mirror_view_dst = Kokkos::create_mirror_view_and_copy(
          typename MemorySpace::kokkos_space{}, kokkos_view_dst);
        typename TpetraTypes::VectorType<Number, MemorySpace>::dual_view_type
          kokkos_dual_view_dst(mirror_view_dst, kokkos_view_dst);

        // create the Tpetra::Vector
        typename TpetraTypes::VectorType<Number, MemorySpace> tpetra_dst(
          mode == Teuchos::TRANS ? M.trilinos_matrix().getDomainMap() :
                                   M.trilinos_matrix().getRangeMap(),
          kokkos_dual_view_dst);

        // For the src vector:
        // create a Kokkos::View from the src vector
        Kokkos::View<Number **, Kokkos::LayoutLeft, Kokkos::HostSpace>
          kokkos_view_src(const_cast<Number *>(src.begin()), src_local_size, 1);

        // get a Kokkos::DualView
        auto mirror_view_src = Kokkos::create_mirror_view_and_copy(
          typename MemorySpace::kokkos_space{}, kokkos_view_src);
        typename TpetraTypes::VectorType<Number, MemorySpace>::dual_view_type
          kokkos_dual_view_src(mirror_view_src, kokkos_view_src);

        // create the Tpetra::Vector
        typename TpetraTypes::VectorType<Number, MemorySpace> tpetra_src(
          mode == Teuchos::TRANS ? M.trilinos_matrix().getRangeMap() :
                                   M.trilinos_matrix().getDomainMap(),
          kokkos_dual_view_src);

        M.trilinos_matrix().apply(tpetra_src, tpetra_dst, mode, alpha, beta);
        Kokkos::deep_copy(kokkos_view_dst, mirror_view_dst);
      }



      template <typename Number, typename MemorySpace>
      void
      apply(const SparseMatrix<Number, MemorySpace>        &M,
            const distributed::Vector<Number, MemorySpace> &src,
            distributed::Vector<Number, MemorySpace>       &dst,
            Teuchos::ETransp mode  = Teuchos::NO_TRANS,
            Number           alpha = Teuchos::ScalarTraits<Number>::one(),
            Number           beta  = Teuchos::ScalarTraits<Number>::zero())
      {
        using MatrixType = SparseMatrix<Number, MemorySpace>;
        Assert(&src != &dst,
               (typename MatrixType::ExcSourceEqualsDestination()));
        Assert(M.trilinos_matrix().isFillComplete(),
               (typename MatrixType::ExcMatrixNotCompressed()));

        const bool transpose = mode != Teuchos::NO_TRANS;
        const auto src_map   = transpose ? M.trilinos_matrix().getRangeMap() :
                                           M.trilinos_matrix().getDomainMap();
        const auto dst_map   = transpose ? M.trilinos_matrix().getDomainMap() :
                                           M.trilinos_matrix().getRangeMap();
        AssertDimension(src.size(), src_map->getGlobalNumElements());
        AssertDimension(dst.size(), dst_map->getGlobalNumElements());
#  if DEAL_II_TRILINOS_VERSION_GTE(14, 0, 0)
        AssertDimension(src.locally_owned_size(),
                        src_map->getLocalNumElements());
        AssertDimension(dst.locally_owned_size(),
                        dst_map->getLocalNumElements());
#  else
        AssertDimension(src.locally_owned_size(),
                        src_map->getNodeNumElements());
        AssertDimension(dst.locally_owned_size(),
                        dst_map->getNodeNumElements());
#  endif
        // Empty maps have invalid minimum and maximum global indices, so do
        // not construct an IndexSet from them.
        Assert(src.locally_owned_size() == 0 ||
                 src.locally_owned_elements() == IndexSet(src_map),
               (typename MatrixType::ExcColMapMismatch()));
        Assert(dst.locally_owned_size() == 0 ||
                 dst.locally_owned_elements() == IndexSet(dst_map),
               (typename MatrixType::ExcDomainMapMismatch()));

        // Expose only locally owned entries. Tpetra imports the off-process
        // entries needed by the matrix, independently of the vectors' ghosts.
        using DualView   = TpetraTypes::DualViewType<Number, MemorySpace>;
        using VectorView = typename DualView::t_dev;
        using value_type = typename VectorView::value_type;
        // Tpetra represents std::complex values with Kokkos::complex.
        static_assert((numbers::NumberTraits<Number>::is_complex &&
                       sizeof(value_type) == sizeof(Number)) ||
                      (!numbers::NumberTraits<Number>::is_complex &&
                       std::is_same_v<value_type, Number>));

        VectorView view_src(reinterpret_cast<value_type *>(
                              const_cast<Number *>(src.begin())),
                            src.locally_owned_size(),
                            1);
        VectorView view_dst(reinterpret_cast<value_type *>(dst.begin()),
                            dst.locally_owned_size(),
                            1);

        // Tpetra views the vector data directly in the shared memory space.
        // Host mirrors are required by its DualView interface and are only
        // synchronized if Tpetra needs host access.
        DualView dual_src(view_src, Kokkos::create_mirror_view(view_src));
        DualView dual_dst(view_dst, Kokkos::create_mirror_view(view_dst));
        dual_src.modify_device();
        dual_dst.modify_device();
        TpetraTypes::VectorType<Number, MemorySpace> tpetra_src(src_map,
                                                                dual_src);
        TpetraTypes::VectorType<Number, MemorySpace> tpetra_dst(dst_map,
                                                                dual_dst);

        M.trilinos_matrix().apply(tpetra_src, tpetra_dst, mode, alpha, beta);
        // Ensure the result is available in the vector's memory space before
        // returning, including when Tpetra used the host mirror internally.
        tpetra_dst.template getLocalView<typename MemorySpace::kokkos_space>(
          Tpetra::Access::ReadOnly);
      }



      template <typename Number, typename MemorySpace, typename VectorType>
      void
      apply(SparseMatrix<Number, MemorySpace> &,
            const VectorType &,
            VectorType &,
            Teuchos::ETransp,
            Number,
            Number)
      {
        DEAL_II_NOT_IMPLEMENTED();
      }
    } // namespace internal



    // reinit_matrix():
    namespace SparseMatrixImpl
    {
      using size_type = dealii::types::signed_global_dof_index;

      template <typename Number,
                typename MemorySpace,
                typename SparsityPatternType>
      void
      reinit_matrix(
        const IndexSet            &row_parallel_partitioning,
        const IndexSet            &column_parallel_partitioning,
        const SparsityPatternType &sparsity_pattern,
        const bool                 exchange_data,
        const MPI_Comm             communicator,
        Teuchos::RCP<TpetraTypes::MapType<MemorySpace>> &column_space_map,
        Teuchos::RCP<TpetraTypes::MatrixType<Number, MemorySpace>> &matrix)
      {
        // release memory before reallocation
        matrix.reset();

        // Get the Tpetra::Maps
        Teuchos::RCP<TpetraTypes::MapType<MemorySpace>> row_space_map =
          row_parallel_partitioning
            .template make_tpetra_map_rcp<TpetraTypes::NodeType<MemorySpace>>(
              communicator, false);

        column_space_map =
          column_parallel_partitioning
            .template make_tpetra_map_rcp<TpetraTypes::NodeType<MemorySpace>>(
              communicator, false);

        if (column_space_map->getComm()->getRank() == 0)
          {
            AssertDimension(sparsity_pattern.n_rows(),
                            row_parallel_partitioning.size());
            AssertDimension(sparsity_pattern.n_cols(),
                            column_parallel_partitioning.size());
          }

        Assert(
          exchange_data == false,
          ExcMessage(
            "The Tpetra wrappers do not support the exchange_data argument. "
            "Each process has to provide the complete set of entries of the "
            "rows it owns. Call SparsityTools::distribute_sparsity_pattern() "
            "on the sparsity pattern before you call this function."));

        // compute the number of entries per row
        const size_type first_row = row_space_map->getMinGlobalIndex();
        const size_type last_row  = row_space_map->getMaxGlobalIndex() + 1;

        const auto row_global_indices = row_space_map->getMyGlobalIndices();
        Teuchos::Array<size_t> n_entries_per_row(row_global_indices.size());
        for (size_type row = 0; row < n_entries_per_row.size(); ++row)
          n_entries_per_row[row] =
            sparsity_pattern.row_length(row_global_indices[row]);

        // The deal.II notion of a 'sparsity pattern' corresponds to the
        // Tpetra concept of a 'graph'. Hence, we generate a graph by copying
        // the sparsity pattern into it, and then build up the matrix from the
        // graph. This is considerable faster than directly filling elements
        // into the matrix. Moreover, it consumes less memory, since the
        // internal reordering is done on ints only, and we can leave the
        // doubles aside.
        Teuchos::RCP<TpetraTypes::GraphType<MemorySpace>> graph =
          Utilities::Trilinos::internal::make_rcp<
            TpetraTypes::GraphType<MemorySpace>>(row_space_map,
                                                 n_entries_per_row);

        // This functions assumes that the sparsity pattern sits on all
        // processors (completely). The parallel version uses a Tpetra graph
        // that is already distributed.

        // now insert the indices
        Teuchos::Array<TrilinosWrappers::types::int_type> row_indices;

        for (size_type global_row = first_row; global_row < last_row;
             ++global_row)
          {
            const int row_length = sparsity_pattern.row_length(global_row);
            if (row_length == 0)
              continue;

            row_indices.resize(row_length, -1);
            for (size_type col = 0; col < row_length; ++col)
              row_indices[col] =
                sparsity_pattern.column_number(global_row, col);

            AssertIndexRange(global_row, row_space_map->getGlobalNumElements());
            graph->insertGlobalIndices(global_row, row_indices);
          }

        // Eventually, optimize the graph structure (sort indices, make memory
        // contiguous, etc.). note that the documentation of the function indeed
        // states that we first need to provide the column (domain) map and then
        // the row (range) map
        graph->fillComplete(column_space_map, row_space_map);

        // check whether we got the number of columns right.
        AssertDimension(sparsity_pattern.n_cols(), graph->getGlobalNumCols());

        // And now finally generate the matrix.
        matrix = Utilities::Trilinos::internal::make_rcp<
          TpetraTypes::MatrixType<Number, MemorySpace>>(graph);
      }



      template <typename Number, typename MemorySpace>
      void
      reinit_matrix(
        const IndexSet               &row_parallel_partitioning,
        const IndexSet               &column_parallel_partitioning,
        const DynamicSparsityPattern &sparsity_pattern,
        const bool                    exchange_data,
        const MPI_Comm                communicator,
        Teuchos::RCP<TpetraTypes::MapType<MemorySpace>> &column_space_map,
        Teuchos::RCP<TpetraTypes::MatrixType<Number, MemorySpace>> &matrix)
      {
        // release memory before reallocation
        matrix.reset();

        // Get the Tpetra::Maps
        Teuchos::RCP<TpetraTypes::MapType<MemorySpace>> row_space_map =
          row_parallel_partitioning
            .template make_tpetra_map_rcp<TpetraTypes::NodeType<MemorySpace>>(
              communicator, false);

        column_space_map =
          column_parallel_partitioning
            .template make_tpetra_map_rcp<TpetraTypes::NodeType<MemorySpace>>(
              communicator, false);

        if (column_space_map->getComm()->getRank() == 0)
          {
            AssertDimension(sparsity_pattern.n_rows(),
                            row_parallel_partitioning.size());
            AssertDimension(sparsity_pattern.n_cols(),
                            column_parallel_partitioning.size());
          }

        Assert(
          exchange_data == false,
          ExcMessage(
            "The Tpetra wrappers do not support the exchange_data argument. "
            "Each process has to provide the complete set of entries of the "
            "rows it owns. Call SparsityTools::distribute_sparsity_pattern() "
            "on the sparsity pattern before you call this function."));

        IndexSet relevant_rows(sparsity_pattern.row_index_set());
        // serial case
        if (relevant_rows.size() == 0)
          {
            relevant_rows.set_size(row_space_map->getGlobalNumElements());
            relevant_rows.add_range(0, row_space_map->getGlobalNumElements());
          }
        relevant_rows.compress();


        std::vector<TrilinosWrappers::types::int_type> ghost_rows;
        Teuchos::Array<size_t>                         n_entries_per_row(
#  if DEAL_II_TRILINOS_VERSION_GTE(14, 0, 0)
          row_space_map->getLocalNumElements());
#  else
          row_space_map->getNodeNumElements());
#  endif
        {
          size_type own = 0;
          for (const auto global_row : relevant_rows)
            {
              if (row_space_map->isNodeGlobalElement(global_row))
                n_entries_per_row[own++] =
                  sparsity_pattern.row_length(global_row);
            }
        }

        // The deal.II notation of a Sparsity pattern corresponds to the Tpetra
        // concept of a Graph. Hence, we generate a graph by copying the
        // sparsity pattern into it, and then build up the matrix from the
        // graph. This is considerable faster than directly filling elements
        // into the matrix. Moreover, it consumes less memory, since the
        // internal reordering is done on ints only, and we can leave the
        // doubles aside.
        Teuchos::RCP<TpetraTypes::GraphType<MemorySpace>> graph =
          Utilities::Trilinos::internal::make_rcp<
            TpetraTypes::GraphType<MemorySpace>>(row_space_map,
                                                 n_entries_per_row);

        // This functions assumes that the sparsity pattern sits on all
        // processors (completely). The parallel version uses a Tpetra graph
        // that is already distributed.

        // now insert the indices
        Teuchos::Array<TrilinosWrappers::types::int_type> row_indices;

        for (const auto global_row : relevant_rows)
          {
            const int row_length = sparsity_pattern.row_length(global_row);
            if (row_length == 0)
              continue;

            row_indices.resize(row_length, -1);
            for (size_type col = 0; col < row_length; ++col)
              row_indices[col] =
                sparsity_pattern.column_number(global_row, col);

            AssertIndexRange(global_row, row_space_map->getGlobalNumElements());
            graph->insertGlobalIndices(global_row, row_indices);
          }

        // Eventually, optimize the graph structure (sort indices, make memory
        // contiguous, etc.). note that the documentation of the function indeed
        // states that we first need to provide the column (domain) map and then
        // the row (range) map
        graph->fillComplete(column_space_map, row_space_map);

        // check whether we got the number of columns right.
        AssertDimension(sparsity_pattern.n_cols(), graph->getGlobalNumCols());

        // And now finally generate the matrix.
        matrix = Utilities::Trilinos::internal::make_rcp<
          TpetraTypes::MatrixType<Number, MemorySpace>>(graph);
      }
    } // namespace SparseMatrixImpl



    // Constructors and initialization:

    // The constructor is actually the only point where we have to check
    // whether we build a serial or a parallel Trilinos matrix.
    // Actually, it does not even matter how many threads there are, but
    // only if we use an MPI compiler or a standard compiler. So, even one
    // thread on a configuration with MPI will still get a parallel interface.
    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix()
      : column_space_map(Utilities::Trilinos::internal::make_rcp<
                         TpetraTypes::MapType<MemorySpace>>(
          0,
          0,
          Utilities::Trilinos::tpetra_comm_self()))
    {
      // Prepare the graph
      Teuchos::RCP<TpetraTypes::GraphType<MemorySpace>> graph =
        Utilities::Trilinos::internal::make_rcp<
          TpetraTypes::GraphType<MemorySpace>>(column_space_map,
                                               column_space_map,
                                               0);
      graph->fillComplete();

      // Create the matrix from the graph
      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(graph);

      compressed = false;
    }



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      const SparsityPattern<MemorySpace> &sparsity_pattern)
      : matrix(Utilities::Trilinos::internal::make_rcp<
               TpetraTypes::MatrixType<Number, MemorySpace>>(
          sparsity_pattern.trilinos_sparsity_pattern()))
    {
      column_space_map =
        Teuchos::rcp_const_cast<TpetraTypes::MapType<MemorySpace>>(
          sparsity_pattern.domain_partitioner());
      compressed = false;
      compress(VectorOperation::add);
    }



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      const size_type    m,
      const size_type    n,
      const unsigned int n_max_entries_per_row)
      : column_space_map(Utilities::Trilinos::internal::make_rcp<
                         TpetraTypes::MapType<MemorySpace>>(
          static_cast<dealii::types::signed_global_dof_index>(n),
          0,
          Utilities::Trilinos::tpetra_comm_self()))
      , matrix(Utilities::Trilinos::internal::make_rcp<
               TpetraTypes::MatrixType<Number, MemorySpace>>(
          Utilities::Trilinos::internal::make_rcp<
            TpetraTypes::MapType<MemorySpace>>(
            static_cast<dealii::types::signed_global_dof_index>(m),
            0,
            Utilities::Trilinos::tpetra_comm_self()),
          column_space_map,
          n_max_entries_per_row))
      , compressed(false)
    {}



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      const size_type                  m,
      const size_type                  n,
      const std::vector<unsigned int> &n_entries_per_row)
      : column_space_map(Utilities::Trilinos::internal::make_rcp<
                         TpetraTypes::MapType<MemorySpace>>(
          n,
          0,
          Utilities::Trilinos::tpetra_comm_self()))
      , compressed(false)
    {
      std::vector<size_t> entries_per_row_size_type(n_entries_per_row.begin(),
                                                    n_entries_per_row.end());
      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(
        Utilities::Trilinos::internal::make_rcp<
          TpetraTypes::MapType<MemorySpace>>(
          m, 0, Utilities::Trilinos::tpetra_comm_self()),
        column_space_map,
        Teuchos::ArrayView<size_t>{entries_per_row_size_type});
    }



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      SparseMatrix<Number, MemorySpace> &&other) noexcept
      : column_space_map(std::move(other.column_space_map))
      , matrix(std::move(other.matrix))
      , compressed(other.compressed)
    {
      other.compressed = false;
    }



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace> &
    SparseMatrix<Number, MemorySpace>::operator=(
      SparseMatrix<Number, MemorySpace> &&other) noexcept
    {
      column_space_map = std::move(other.column_space_map);
      matrix           = std::move(other.matrix);
      compressed       = other.compressed;

      return *this;
    }



    template <typename Number, typename MemorySpace>
    template <typename SparsityPatternType>
    void
    SparseMatrix<Number, MemorySpace>::reinit(
      const SparsityPatternType &sparsity_pattern)
    {
      SparseMatrixImpl::reinit_matrix<Number, MemorySpace, SparsityPatternType>(
        complete_index_set(sparsity_pattern.n_rows()),
        complete_index_set(sparsity_pattern.n_cols()),
        sparsity_pattern,
        false,
        MPI_COMM_SELF,
        column_space_map,
        matrix);

      compressed = false;
      compress(VectorOperation::add);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::reinit(
      const SparsityPattern<MemorySpace> &sparsity_pattern)
    {
      column_space_map.reset();
      matrix.reset();

      // reinit with a (distributed) Trilinos sparsity pattern.
      column_space_map =
        Teuchos::rcp_const_cast<TpetraTypes::MapType<MemorySpace>>(
          sparsity_pattern.domain_partitioner());
      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(
        sparsity_pattern.trilinos_sparsity_pattern());

      compressed = false;
      compress(VectorOperation::add);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::reinit(
      const SparseMatrix<Number, MemorySpace> &sparse_matrix)
    {
      if (this == &sparse_matrix)
        return;

      Assert(sparse_matrix.is_compressed(),
             ExcMessage(
               "This matrix can only be reinitialized to the structure of "
               "another matrix, if the other matrix is compressed. Call "
               "SparseMatrix::compress() before calling reinit()."));

      // Create a new matrix of the correct size
      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(
        sparse_matrix.matrix->getCrsGraph());

      column_space_map = sparse_matrix.column_space_map;
      compress(VectorOperation::insert);
    }



    // Constructors and initialization using an IndexSet description:

    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      const IndexSet    &parallel_partitioning,
      const MPI_Comm     communicator,
      const unsigned int n_max_entries_per_row)
      : column_space_map(
          parallel_partitioning.template make_tpetra_map_rcp<
            TpetraTypes::NodeType<MemorySpace>>(communicator, false))
      , matrix(Utilities::Trilinos::internal::make_rcp<
               TpetraTypes::MatrixType<Number, MemorySpace>>(
          column_space_map,
          n_max_entries_per_row))
      , compressed(false)
    {}



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      const IndexSet                  &parallel_partitioning,
      const MPI_Comm                   communicator,
      const std::vector<unsigned int> &n_entries_per_row)
      : column_space_map(
          parallel_partitioning.template make_tpetra_map_rcp<
            TpetraTypes::NodeType<MemorySpace>>(communicator, false))
      , compressed(false)
    {
      Teuchos::Array<size_t> n_entries_per_row_array(n_entries_per_row.begin(),
                                                     n_entries_per_row.end());
      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(column_space_map,
                                                      n_entries_per_row_array);
    }



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      const IndexSet &row_parallel_partitioning,
      const IndexSet &col_parallel_partitioning,
      const MPI_Comm  communicator,
      const size_type n_max_entries_per_row)
      : column_space_map(
          col_parallel_partitioning.template make_tpetra_map_rcp<
            TpetraTypes::NodeType<MemorySpace>>(communicator, false))
      , matrix(Utilities::Trilinos::internal::make_rcp<
               TpetraTypes::MatrixType<Number, MemorySpace>>(
          row_parallel_partitioning.template make_tpetra_map_rcp<
            TpetraTypes::NodeType<MemorySpace>>(communicator, false),
          n_max_entries_per_row))
      , compressed(false)
    {}



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace>::SparseMatrix(
      const IndexSet                  &row_parallel_partitioning,
      const IndexSet                  &col_parallel_partitioning,
      const MPI_Comm                   communicator,
      const std::vector<unsigned int> &n_entries_per_row)
      : column_space_map(
          col_parallel_partitioning.template make_tpetra_map_rcp<
            TpetraTypes::NodeType<MemorySpace>>(communicator, false))
      , compressed(false)
    {
      Teuchos::Array<size_t> n_entries_per_row_array(n_entries_per_row.begin(),
                                                     n_entries_per_row.end());

      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(
        row_parallel_partitioning
          .template make_tpetra_map_rcp<TpetraTypes::NodeType<MemorySpace>>(
            communicator, false),
        n_entries_per_row_array);
    }



    template <typename Number, typename MemorySpace>
    template <typename SparsityPatternType>
    std::enable_if_t<
      !std::is_same_v<SparsityPatternType, dealii::SparseMatrix<double>>>
    SparseMatrix<Number, MemorySpace>::reinit(
      const IndexSet            &parallel_partitioning,
      const SparsityPatternType &sparsity_pattern,
      const MPI_Comm             communicator,
      const bool                 exchange_data)
    {
      reinit(parallel_partitioning,
             parallel_partitioning,
             sparsity_pattern,
             communicator,
             exchange_data);
    }



    template <typename Number, typename MemorySpace>
    template <typename SparsityPatternType>
    std::enable_if_t<
      !std::is_same_v<SparsityPatternType, dealii::SparseMatrix<double>>>
    SparseMatrix<Number, MemorySpace>::reinit(
      const IndexSet            &row_parallel_partitioning,
      const IndexSet            &col_parallel_partitioning,
      const SparsityPatternType &sparsity_pattern,
      const MPI_Comm             communicator,
      const bool                 exchange_data)
    {
      SparseMatrixImpl::reinit_matrix<Number, MemorySpace, SparsityPatternType>(
        row_parallel_partitioning,
        col_parallel_partitioning,
        sparsity_pattern,
        exchange_data,
        communicator,
        column_space_map,
        matrix);

      compressed = false;
      compress(VectorOperation::add);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::reinit(
      const dealii::SparseMatrix<Number> &dealii_sparse_matrix,
      const double                        drop_tolerance,
      const bool                          copy_values,
      const dealii::SparsityPattern      *use_this_sparsity)
    {
      reinit(complete_index_set(dealii_sparse_matrix.m()),
             complete_index_set(dealii_sparse_matrix.n()),
             dealii_sparse_matrix,
             MPI_COMM_SELF,
             drop_tolerance,
             copy_values,
             use_this_sparsity);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::reinit(
      const IndexSet                     &row_parallel_partitioning,
      const IndexSet                     &col_parallel_partitioning,
      const dealii::SparseMatrix<Number> &dealii_sparse_matrix,
      const MPI_Comm                      communicator,
      const double                        drop_tolerance,
      const bool                          copy_values,
      const dealii::SparsityPattern      *use_this_sparsity)
    {
      const size_type n_rows = dealii_sparse_matrix.m();
      AssertDimension(row_parallel_partitioning.size(), n_rows);
      AssertDimension(col_parallel_partitioning.size(),
                      dealii_sparse_matrix.n());

      const dealii::SparsityPattern &sparsity_pattern =
        (use_this_sparsity != nullptr) ?
          *use_this_sparsity :
          dealii_sparse_matrix.get_sparsity_pattern();

      if (matrix.is_null() || m() != n_rows ||
          n_nonzero_elements() != sparsity_pattern.n_nonzero_elements() ||
          copy_values)
        if (use_this_sparsity == nullptr)
          reinit(row_parallel_partitioning,
                 col_parallel_partitioning,
                 sparsity_pattern,
                 communicator,
                 false);

      // in case we do not copy values, we are done
      if (copy_values == false)
        return;

      // fill the values: go through all rows of the
      // matrix, and then all columns. since the sparsity patterns of the
      // input matrix and the specified sparsity pattern might be different,
      // need to go through the row for both these sparsity structures
      // simultaneously in order to really set the correct values.
#  if DEAL_II_TRILINOS_VERSION_GTE(14, 0, 0)
      size_type maximum_row_length = matrix->getLocalMaxNumRowEntries();
#  else
      size_type maximum_row_length = matrix->getNodeMaxNumRowEntries();
#  endif
      std::vector<size_type> row_indices(maximum_row_length);
      std::vector<Number>    values(maximum_row_length);

      for (size_type row = 0; row < n_rows; ++row)
        // see if the row is locally stored on this processor
        if (row_parallel_partitioning.is_element(row) == true)
          {
            dealii::SparsityPattern::iterator select_index =
              sparsity_pattern.begin(row);
            typename dealii::SparseMatrix<Number>::const_iterator it =
              dealii_sparse_matrix.begin(row);
            size_type col = 0;
            if (sparsity_pattern.n_rows() == sparsity_pattern.n_cols())
              {
                // optimized diagonal
                AssertDimension(it->column(), row);
                if (std::fabs(it->value()) > drop_tolerance)
                  {
                    values[col]        = it->value();
                    row_indices[col++] = it->column();
                  }
                ++select_index;
                ++it;
              }

            while (it != dealii_sparse_matrix.end(row) &&
                   select_index != sparsity_pattern.end(row))
              {
                while (select_index->column() < it->column() &&
                       select_index != sparsity_pattern.end(row))
                  ++select_index;
                while (it->column() < select_index->column() &&
                       it != dealii_sparse_matrix.end(row))
                  ++it;

                if (it == dealii_sparse_matrix.end(row))
                  break;
                if (std::fabs(it->value()) > drop_tolerance)
                  {
                    values[col]        = it->value();
                    row_indices[col++] = it->column();
                  }
                ++select_index;
                ++it;
              }
            set(row,
                col,
                reinterpret_cast<size_type *>(row_indices.data()),
                values.data(),
                false);
          }

      compress(VectorOperation::insert);
    }



    // Information on the matrix

    template <typename Number, typename MemorySpace>
    inline unsigned int
    SparseMatrix<Number, MemorySpace>::local_size() const
    {
#  if DEAL_II_TRILINOS_VERSION_GTE(14, 0, 0)
      return matrix->getLocalNumRows();
#  else
      return matrix->getNodeNumRows();
#  endif
    }



    template <typename Number, typename MemorySpace>
    inline std::pair<typename SparseMatrix<Number, MemorySpace>::size_type,
                     typename SparseMatrix<Number, MemorySpace>::size_type>
    SparseMatrix<Number, MemorySpace>::local_range() const
    {
      size_type begin, end;
      begin = matrix->getRowMap()->getMinLocalIndex();
      end   = matrix->getRowMap()->getMaxLocalIndex() + 1;

      return std::make_pair(begin, end);
    }



    template <typename Number, typename MemorySpace>
    inline size_t
    SparseMatrix<Number, MemorySpace>::n_nonzero_elements() const
    {
      return matrix->getGlobalNumEntries();
    }



    template <typename Number, typename MemorySpace>
    MPI_Comm
    SparseMatrix<Number, MemorySpace>::get_mpi_communicator() const
    {
      return Utilities::Trilinos::teuchos_comm_to_mpi_comm(matrix->getComm());
    }



    // Modifying entries

    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace> &
    SparseMatrix<Number, MemorySpace>::operator=(const double d)
    {
      Assert(d == 0, ExcScalarAssignmentOnlyForZeroValue());

      if (this->is_compressed())
        {
          matrix->resumeFill();
          compressed = false;
        }

      // As checked above, we are only allowed to use d==0.0, so pass
      // a constant zero (instead of a run-time value 'd' that *happens* to
      // have a zero value) to the underlying class in hopes that the compiler
      // can optimize this somehow.
      matrix->setAllToScalar(/*d=*/0.0);

      return *this;
    }



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace> &
    SparseMatrix<Number, MemorySpace>::operator*=(const Number a)
    {
      if (this->is_compressed())
        {
          matrix->resumeFill();
          compressed = false;
        }

      matrix->scale(a);

      matrix->fillComplete();
      compressed = true;

      return *this;
    }



    template <typename Number, typename MemorySpace>
    SparseMatrix<Number, MemorySpace> &
    SparseMatrix<Number, MemorySpace>::operator/=(const Number a)
    {
      Assert(a != 0, ExcDivideByZero());

      if (this->is_compressed())
        {
          matrix->resumeFill();
          compressed = false;
        }

      const Number factor = 1.0 / a;
      matrix->scale(factor);

      matrix->fillComplete();
      compressed = true;

      return *this;
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::matrix_norm_square(
      const Vector<Number, MemorySpace> &v) const
    {
      AssertDimension(m(), v.size());
      Assert(matrix->isFillComplete(), ExcMatrixNotCompressed());
      Assert(matrix->getRowMap()->isSameAs(*matrix->getDomainMap()),
             ExcNotQuadratic());

      Vector<Number, MemorySpace> temp_vector;
      temp_vector.reinit(v, true);

      vmult(temp_vector, v);
      return temp_vector * v;
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::matrix_scalar_product(
      const Vector<Number, MemorySpace> &u,
      const Vector<Number, MemorySpace> &v) const
    {
      AssertDimension(m(), u.size());
      AssertDimension(m(), v.size());
      Assert(matrix->isFillComplete(), ExcMatrixNotCompressed());
      Assert(matrix->getRowMap()->isSameAs(*matrix->getDomainMap()),
             ExcNotQuadratic());

      Vector<Number, MemorySpace> temp_vector;
      temp_vector.reinit(v, true);

      vmult(temp_vector, v);
      return u * temp_vector;
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::frobenius_norm() const
    {
      Assert(matrix->isFillComplete(), ExcMatrixNotCompressed());
      return matrix->getFrobeniusNorm();
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::l1_norm() const
    {
      Assert(matrix->isFillComplete(), ExcMatrixNotCompressed());
      // Trilinos 16.2.0 implements getNorm1() but is buggy. The
      // implementation below is copied from there after fixing the bug.
#  if DEAL_II_TRILINOS_VERSION_GTE(17, 0, 0)
      return matrix->getNorm1();
#  else
      auto   equalInfo = Tpetra::computeRowAndColumnOneNorms(*matrix, false);
      Number myMax;
      using range_type =
        Kokkos::RangePolicy<typename MemorySpace::kokkos_space::execution_space,
                            int>;
      Kokkos::parallel_reduce(
        "getNorm1",
        range_type(0, equalInfo.colNorms.extent(0)),
        KOKKOS_LAMBDA(int i, Number &max) {
          auto column_norm = equalInfo.colNorms(i);
          if (column_norm > max)
            max = column_norm;
        },
        Kokkos::Max<Number>(myMax));
      Number totalMax = 0;
      Teuchos::reduceAll<int, Number>(*(matrix->getComm()),
                                      Teuchos::REDUCE_MAX,
                                      myMax,
                                      Teuchos::outArg(totalMax));
      return totalMax;
#  endif
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::linfty_norm() const
    {
      Assert(matrix->isFillComplete(), ExcMatrixNotCompressed());
      // Trilinos 16.2.0 implements getNormInf() but is buggy. The
      // implementation below is copied from there after fixing the bug.
#  if DEAL_II_TRILINOS_VERSION_GTE(17, 0, 0)
      return matrix->getNormInf();
#  else
      auto   equalInfo = Tpetra::computeRowOneNorms(*matrix);
      Number myMax;
      using range_type =
        Kokkos::RangePolicy<typename MemorySpace::kokkos_space::execution_space,
                            int>;
      Kokkos::parallel_reduce(
        "getNormInf",
        range_type(0, equalInfo.rowNorms.extent(0)),
        KOKKOS_LAMBDA(int i, Number &max) {
          auto row_norm = equalInfo.rowNorms(i);
          if (row_norm > max)
            max = row_norm;
        },
        Kokkos::Max<Number>(myMax));
      Number totalMax = 0;
      Teuchos::reduceAll<int, Number>(*(matrix->getComm()),
                                      Teuchos::REDUCE_MAX,
                                      myMax,
                                      Teuchos::outArg(totalMax));
      return totalMax;
#  endif
    }


    template <typename Number, typename MemorySpace>
    template <typename OtherNumber>
    void
    SparseMatrix<Number, MemorySpace>::set(const size_type    row,
                                           const size_type    n_cols,
                                           const size_type   *col_indices,
                                           const OtherNumber *values,
                                           const bool         elide_zero_values)
    {
      if constexpr (!std::is_same_v<Number, OtherNumber>)
        {
          std::vector<Number> values_vector(n_cols);
          std::copy(values, values + n_cols, values_vector.data());
          std::vector<size_type> col_indices_vector(n_cols);
          std::copy(col_indices,
                    col_indices + n_cols,
                    col_indices_vector.data());
          set(row, col_indices_vector, values_vector, elide_zero_values);
        }
      else
        {
          AssertIndexRange(row, this->m());
          const types::signed_global_dof_index *col_index_ptr;
          const Number                         *col_value_ptr;
          const types::signed_global_dof_index  trilinos_row = row;
          types::signed_global_dof_index        n_columns;

          boost::container::small_vector<Number, 200> local_value_array(
            elide_zero_values ? n_cols : 0);
          boost::container::small_vector<types::signed_global_dof_index, 200>
            local_index_array(elide_zero_values ? n_cols : 0);

          // If we don't elide zeros, the pointers are already available... need
          // to cast to non-const pointers as that is the format taken by
          // Trilinos (but we will not modify const data)
          if (elide_zero_values == false)
            {
              col_index_ptr = reinterpret_cast<
                const dealii::types::signed_global_dof_index *>(col_indices);
              col_value_ptr = values;
              n_columns     = n_cols;
            }
          else
            {
              // Otherwise, extract nonzero values in each row and get the
              // respective indices.
              col_index_ptr = local_index_array.data();
              col_value_ptr = local_value_array.data();

              n_columns = 0;
              for (size_type j = 0; j < n_cols; ++j)
                {
                  const double value = values[j];
                  AssertIsFinite(value);
                  if (value != 0)
                    {
                      local_index_array[n_columns] = col_indices[j];
                      local_value_array[n_columns] = value;
                      ++n_columns;
                    }
                }

              AssertIndexRange(n_columns, n_cols + 1);
            }

          // We distinguish between two cases: the first one is when the matrix
          // is not filled (i.e., it is possible to add new elements to the
          // sparsity pattern), and the second one is when the pattern is
          // already fixed. In the former case, we add the possibility to insert
          // new values, and in the second we just replace data.

          // If the matrix is marked as compressed, we need to
          // call resumeFill() first.
          if (compressed || matrix->isFillComplete())
            {
              matrix->resumeFill();
              compressed = false;
            }

          if (!matrix->isStaticGraph())
            matrix->insertGlobalValues(trilinos_row,
                                       n_columns,
                                       col_value_ptr,
                                       col_index_ptr);
          else
            {
              // Tpetra silently ignores values set in rows that are not
              // stored on this process.
              Assert(matrix->getRowMap()->isNodeGlobalElement(trilinos_row),
                     ExcMessage("You are trying to set entries in row " +
                                std::to_string(row) +
                                " of a matrix with a fixed sparsity "
                                "pattern, but this row is not stored on the "
                                "current MPI process. Only set entries in "
                                "locally owned rows."));
              matrix->replaceGlobalValues(trilinos_row,
                                          n_columns,
                                          col_value_ptr,
                                          col_index_ptr);
            }
        }
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::set(
      const std::vector<size_type> &indices,
      const FullMatrix<Number>     &values,
      const bool                    elide_zero_values)
    {
      Assert(indices.size() == values.m(),
             ExcDimensionMismatch(indices.size(), values.m()));
      Assert(values.m() == values.n(), ExcNotQuadratic());

      for (size_type i = 0; i < indices.size(); ++i)
        set(indices[i],
            indices.size(),
            indices.data(),
            &values(i, 0),
            elide_zero_values);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::set(
      const std::vector<size_type> &row_indices,
      const std::vector<size_type> &col_indices,
      const FullMatrix<Number>     &full_matrix,
      const bool                    elide_zero_values)
    {
      Assert(row_indices.size() == full_matrix.m(),
             ExcDimensionMismatch(row_indices.size(), full_matrix.m()));
      Assert(col_indices.size() == full_matrix.n(),
             ExcDimensionMismatch(col_indices.size(), full_matrix.n()));

      for (size_type i = 0; i < row_indices.size(); ++i)
        set(row_indices[i],
            col_indices.size(),
            col_indices.data(),
            &full_matrix(i, 0),
            elide_zero_values);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::set(
      const size_type               row,
      const std::vector<size_type> &col_indices,
      const std::vector<Number>    &values,
      const bool                    elide_zero_values)
    {
      Assert(col_indices.size() == values.size(),
             ExcDimensionMismatch(col_indices.size(), values.size()));

      set(row,
          col_indices.size(),
          col_indices.data(),
          &values[0],
          elide_zero_values);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::add(
      const std::vector<size_type> &indices,
      const FullMatrix<Number>     &full_matrix,
      const bool                    elide_zero_values)
    {
      Assert(full_matrix.m() == full_matrix.n(), ExcNotQuadratic());

      add(indices, indices, full_matrix, elide_zero_values);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::add(
      const std::vector<size_type> &row_indices,
      const std::vector<size_type> &col_indices,
      const FullMatrix<Number>     &full_matrix,
      const bool                    elide_zero_values)
    {
      Assert(row_indices.size() == full_matrix.m(),
             ExcDimensionMismatch(row_indices.size(), full_matrix.m()));
      Assert(col_indices.size() == full_matrix.n(),
             ExcDimensionMismatch(col_indices.size(), full_matrix.n()));

      for (size_type i = 0; i < row_indices.size(); ++i)
        add(row_indices[i],
            col_indices.size(),
            col_indices.data(),
            &full_matrix(i, 0),
            elide_zero_values);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::add(
      const size_type               row,
      const std::vector<size_type> &col_indices,
      const std::vector<Number>    &values,
      const bool                    elide_zero_values)
    {
      Assert(col_indices.size() == values.size(),
             ExcDimensionMismatch(col_indices.size(), values.size()));

      add(row,
          col_indices.size(),
          col_indices.data(),
          values.data(),
          elide_zero_values);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::add(
      const size_type  row,
      const size_type  n_cols,
      const size_type *col_indices,
      const Number    *values,
      const bool       elide_zero_values,
      const bool /*col_indices_are_sorted*/)
    {
      AssertIndexRange(row, this->m());
      for (size_t n = 0; n < n_cols; ++n)
        AssertIndexRange(col_indices[n], this->n());

      // If the matrix is marked as compressed, we need to
      // call resumeFill() first.
      if (this->is_compressed() || matrix->isFillComplete())
        {
          matrix->resumeFill();
          compressed = false;
        }

      //
      // Tpetra uses signed global indices. They have the same size as our
      // unsigned ones, so the column indices can be passed on without a copy
      // if we do not need to elide zeros.
      //
      static_assert(sizeof(size_type) ==
                    sizeof(types::signed_global_dof_index));

      if (elide_zero_values == false)
        {
          if constexpr (running_in_debug_mode())
            {
              for (size_type i = 0; i < n_cols; ++i)
                AssertIsFinite(values[i]);
            }

          // Exit early if there is nothing to do
          if (n_cols == 0)
            return;

          matrix->sumIntoGlobalValues(
            row,
            static_cast<int>(n_cols),
            values,
            reinterpret_cast<const types::signed_global_dof_index *>(
              col_indices));
          return;
        }

      //
      // Otherwise, collect the nonzero entries. The buffers live on the stack
      // for up to 100 entries, which covers the rows of typical cell matrices.
      //
      boost::container::small_vector<types::signed_global_dof_index, 100>
                                                  local_indices(n_cols);
      boost::container::small_vector<Number, 100> local_values(n_cols);

      int n_columns = 0;
      for (size_type i = 0; i < n_cols; ++i)
        if (values[i] != Number(0))
          {
            AssertIsFinite(values[i]);
            local_indices[n_columns] = col_indices[i];
            local_values[n_columns]  = values[i];
            ++n_columns;
          }

      // Exit early if there is nothing to do
      if (n_columns == 0)
        return;

      matrix->sumIntoGlobalValues(row,
                                  n_columns,
                                  local_values.data(),
                                  local_indices.data());
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::add(
      const Number                             factor,
      const SparseMatrix<Number, MemorySpace> &source)
    {
      AssertDimension(source.m(), m());
      AssertDimension(source.n(), n());
      AssertDimension(source.local_range().first, local_range().first);
      AssertDimension(source.local_range().second, local_range().second);
      Assert(matrix->getRowMap()->isSameAs(*source.matrix->getRowMap()),
             ExcMessage(
               "Can only add matrices with same distribution of rows."));
      Assert(matrix->isFillComplete() && source.matrix->isFillComplete(),
             ExcMessage("Addition of matrices is only allowed if the matrices "
                        "are filled, i.e., if compress() has been called."));

      // Tpetra does not have a function that adds a matrix in-place to the
      // we're currently storing. But it (inefficiently) has one that returns a
      // new matrix with the result. As a consequence, replace the current one
      // by the one that is returned.
      //
      // Inconveniently, however, the Tpetra::CrsMatrix::add() function returns
      // a RCP<Tpetra::RowMatrix>, though it guarantees that the stored object
      // is actually a Tpetra::CrsMatrix for our combination of arguments. So,
      // we have to do some casting around to assign things back to 'matrix':
      auto result = matrix->add(factor,
                                *source.matrix,
                                1.0,
                                matrix->getDomainMap(),
                                matrix->getRangeMap(),
                                Teuchos::null);
      // needs a local typedef or Assert thinks it gets more arguments than it
      // does...
      using MatrixType = TpetraTypes::MatrixType<Number, MemorySpace>;
      Assert(dynamic_cast<MatrixType *>(result.get()), ExcInternalError());
      matrix.reset(dynamic_cast<TpetraTypes::MatrixType<Number, MemorySpace> *>(
        result.release().get()));
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::clear_row(const size_type row,
                                                 const Number    new_diag_value)
    {
      clear_rows(ArrayView<const size_type>(row), new_diag_value);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::clear_rows(
      const ArrayView<const size_type> &rows,
      const Number                      new_diag_value)
    {
      // If the matrix is marked as compressed, we need to
      // call resumeFill() first.
      if (this->is_compressed() || matrix->isFillComplete())
        {
          matrix->resumeFill();
          compressed = false;
        }

      std::vector<int>    col_indices_vector;
      std::vector<Number> values_vector;

      for (size_type row : rows)
        {
          // Only do this on the rows owned locally on this processor.
          int local_row = matrix->getRowMap()->getLocalElement(row);
          if (local_row != Teuchos::OrdinalTraits<int>::invalid())
            {
              size_t nnz = matrix->getNumEntriesInLocalRow(local_row);
              col_indices_vector.resize(nnz);
              values_vector.resize(nnz);

              typename TpetraTypes::MatrixType<Number, MemorySpace>::
                nonconst_local_inds_host_view_type col_indices(
                  col_indices_vector.data(), nnz);
              typename TpetraTypes::MatrixType<Number, MemorySpace>::
                nonconst_values_host_view_type values(values_vector.data(),
                                                      nnz);

              matrix->getLocalRowCopy(local_row, col_indices, values, nnz);

              const size_t diag_index = std::find(col_indices_vector.begin(),
                                                  col_indices_vector.end(),
                                                  local_row) -
                                        col_indices_vector.begin();

              for (size_t j = 0; j < nnz; ++j)
                if (diag_index != j || new_diag_value == 0)
                  values[j] = 0.;

              if (diag_index != nnz)
                values[diag_index] = new_diag_value;

              int n_replacements =
                matrix->replaceLocalValues(local_row, col_indices, values);
              AssertDimension(n_replacements, nnz);
            }
        }
      compress(VectorOperation::insert);
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::copy_from(
      const SparseMatrix<Number, MemorySpace> &source)
    {
      if (this == &source)
        return;

      // release memory before reallocation
      matrix.reset();
      column_space_map.reset();

      // TODO:
      // If the source and the target matrix have the same structure, we do
      // not need to perform a deep copy.

      // Perform a deep copy
      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(*source.matrix,
                                                      Teuchos::Copy);

      column_space_map = source.column_space_map;
      compressed       = source.compressed;
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::clear()
    {
      // When we clear the matrix, reset
      // the pointer and generate an
      // empty matrix.
      column_space_map = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MapType<MemorySpace>>(
        0, 0, Utilities::Trilinos::tpetra_comm_self());

      // Prepare the graph
      Teuchos::RCP<TpetraTypes::GraphType<MemorySpace>> graph =
        Utilities::Trilinos::internal::make_rcp<
          TpetraTypes::GraphType<MemorySpace>>(column_space_map,
                                               column_space_map,
                                               0);
      graph->fillComplete();

      // Create the matrix from the graph
      matrix = Utilities::Trilinos::internal::make_rcp<
        TpetraTypes::MatrixType<Number, MemorySpace>>(graph);

      compressed = true;
    }



    // Multiplications
    template <typename Number, typename MemorySpace>
    template <typename InputVectorType>
    void
    SparseMatrix<Number, MemorySpace>::vmult(InputVectorType       &dst,
                                             const InputVectorType &src) const
    {
      internal::apply(*this, src, dst);
    }



    template <typename Number, typename MemorySpace>
    template <typename InputVectorType>
    void
    SparseMatrix<Number, MemorySpace>::Tvmult(InputVectorType       &dst,
                                              const InputVectorType &src) const
    {
      internal::apply(*this, src, dst, Teuchos::TRANS);
    }



    template <typename Number, typename MemorySpace>
    template <typename InputVectorType>
    void
    SparseMatrix<Number, MemorySpace>::vmult_add(
      InputVectorType       &dst,
      const InputVectorType &src) const
    {
      internal::apply(*this,
                      src,
                      dst,
                      Teuchos::NO_TRANS,
                      Teuchos::ScalarTraits<Number>::one(),
                      Teuchos::ScalarTraits<Number>::one());
    }



    template <typename Number, typename MemorySpace>
    template <typename InputVectorType>
    void
    SparseMatrix<Number, MemorySpace>::Tvmult_add(
      InputVectorType       &dst,
      const InputVectorType &src) const
    {
      internal::apply(*this,
                      src,
                      dst,
                      Teuchos::TRANS,
                      Teuchos::ScalarTraits<Number>::one(),
                      Teuchos::ScalarTraits<Number>::one());
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::print(
      std::ostream &out,
      const bool    print_detailed_trilinos_information) const
    {
      if (print_detailed_trilinos_information)
        {
          auto teuchos_out = Teuchos::getFancyOStream(Teuchos::rcpFromRef(out));
          matrix->describe(*teuchos_out, Teuchos::VERB_EXTREME);
        }
      else
        {
          typename TpetraTypes::MatrixType<Number,
                                           MemorySpace>::values_host_view_type
            values;
          typename TpetraTypes::MatrixType<Number, MemorySpace>::
            local_inds_host_view_type indices;

#  if DEAL_II_TRILINOS_VERSION_GTE(14, 0, 0)
          for (size_t i = 0; i < matrix->getLocalNumRows(); ++i)
#  else
          for (size_t i = 0; i < matrix->getNodeNumRows(); ++i)
#  endif
            {
              matrix->getLocalRowView(i, indices, values);

              for (size_type j = 0; j < static_cast<size_type>(indices.size());
                   ++j)
                out << "(" << matrix->getRowMap()->getGlobalElement(i) << ","
                    << matrix->getColMap()->getGlobalElement(indices[j]) << ") "
                    << values[j] << std::endl;
            }
        }

      AssertThrow(out.fail() == false, ExcIO());
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::compress(VectorOperation::values)
    {
      // fillComplete() has to be called by all processes if at least one
      // process needs to compress. However, it cannot be called if there are
      // processes which have not called resumeFill() first. So first check if
      // any process has changed matrix entries, if so, first call resumeFill(),
      // then fillComplete() on all processes.
      if (!dealii::Utilities::MPI::logical_and(compressed,
                                               this->get_mpi_communicator()))
        {
          matrix->resumeFill();
          matrix->fillComplete(column_space_map, matrix->getRowMap());
          compressed = true;
        }
    }



    template <typename Number, typename MemorySpace>
    void
    SparseMatrix<Number, MemorySpace>::resume_fill()
    {
      if (this->is_compressed())
        {
          matrix->resumeFill();
          compressed = false;
        }
    }


    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::element(const size_type i,
                                               const size_type j,
                                               const bool      no_error) const
    {
      // Extract local indices in the matrix.
      const int trilinos_i = matrix->getRowMap()->getLocalElement(i);
      const int trilinos_j = matrix->getColMap()->getLocalElement(j);
      Number    value      = 0.;

      if (trilinos_i == Teuchos::OrdinalTraits<int>::invalid() ||
          trilinos_j == Teuchos::OrdinalTraits<int>::invalid())
        {
          if (no_error)
            return {};
          Assert(false,
                 ExcAccessToNonLocalElement(
                   i, j, local_range().first, local_range().second - 1));
        }
      else
        {
          Assert(matrix->isFillComplete(), ExcMatrixNotCompressed());

          // Prepare pointers for extraction of a view of the row.
          size_t nnz_present = matrix->getNumEntriesInLocalRow(trilinos_i);

          typename TpetraTypes::MatrixType<Number, MemorySpace>::
            nonconst_local_inds_host_view_type col_indices("indices",
                                                           nnz_present);
          typename TpetraTypes::MatrixType<Number, MemorySpace>::
            nonconst_values_host_view_type values("values", nnz_present);

          matrix->getLocalRowCopy(trilinos_i, col_indices, values, nnz_present);

          // Search the index where we look for the value, and then finally get
          // it.
          int local_col_index = 0;
          for (; local_col_index < static_cast<int>(nnz_present);
               ++local_col_index)
            {
              if (col_indices[local_col_index] == trilinos_j)
                break;
            }

          if (local_col_index == static_cast<int>(nnz_present))
            {
              if (no_error)
                return {};
              Assert(false, ExcInvalidIndex(i, j));
            }
          else
            value = values[local_col_index];
        }

      return value;
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::operator()(const size_type i,
                                                  const size_type j) const
    {
      return element(i, j, /* no_error */ false);
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::el(const size_type i,
                                          const size_type j) const
    {
      return element(i, j, /* no_error */ true);
    }



    template <typename Number, typename MemorySpace>
    Number
    SparseMatrix<Number, MemorySpace>::diag_element(const size_type i) const
    {
      Assert(m() == n(), ExcNotQuadratic());

      if constexpr (running_in_debug_mode())
        {
          // use operator() in debug mode because it checks if this is a valid
          // element (in parallel)
          return operator()(i, i);
        }
      else
        {
          // Trilinos doesn't seem to have a more efficient way to access the
          // diagonal than by just using the standard el(i,j) function.
          return el(i, i);
        }
    }
  } // namespace TpetraWrappers

} // namespace LinearAlgebra

#endif // DEAL_II_TRILINOS_WITH_TPETRA

DEAL_II_NAMESPACE_CLOSE

#endif // dealii_trilinos_tpetra_sparse_matrix_templates_h
