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


#ifndef dealii_portable_matrix_free_h
#define dealii_portable_matrix_free_h

#include <deal.II/base/config.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/memory_space.h>
#include <deal.II/base/mpi_stub.h>
#include <deal.II/base/partitioner.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_update_flags.h>
#include <deal.II/fe/mapping.h>

#include <deal.II/grid/filtered_iterator.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/la_parallel_vector.h>

#include <deal.II/matrix_free/mapping_info_storage.h>
#include <deal.II/matrix_free/shape_info.h>

#include <Kokkos_Array.hpp>
#include <Kokkos_Core.hpp>



DEAL_II_NAMESPACE_OPEN

// Forward declaration
namespace internal
{
  namespace MatrixFreeFunctions
  {
    enum class ConstraintKinds : std::uint16_t;
  }
} // namespace internal

namespace Portable
{
  // forward declaration
#ifndef DOXYGEN
  namespace internal
  {
    template <int dim, typename Number>
    class ReinitHelper;
  }
  template <int dim, typename Number>
  struct SharedData;
#endif

  /**
   * Maximum number of DofHandler supported at the same time in
   * Portable::MatrixFree computations. This limit also applies for the number
   * of blocks in a BlockVector and the number of FEEvaluation objects that can
   * be active in a single cell_loop().
   */
  inline constexpr unsigned int n_max_dof_handlers = 5;

  /**
   * Type for source and destination vectors in device functions like
   * MatrixFree::cell_loop().
   *
   * This is a type alias to a Kokkos::View to a chunk of memory, typically
   * pointing to the local elements in the LinearAlgebra::distributed::Vector.
   */
  template <typename Number>
  using DeviceVector =
    Kokkos::View<Number *, MemorySpace::Default::kokkos_space>;

  /**
   * A block vector used for source and destination vectors in device functions
   * like MatrixFree::cell_loop().
   *
   * The maximum number of block is limited by the constant @p n_max_dof_handlers.
   */
  template <typename Number>
  class DeviceBlockVector
  {
  public:
    /**
     * Constructor.
     */
    DeviceBlockVector()
      : n_blocks(0)
    {}

    /**
     * Constructor.
     */
    DeviceBlockVector(const DeviceBlockVector &other) = default;

    /**
     * Constructor from a DeviceVector. Creates a DeviceBlockVector
     * with a single block.
     */
    explicit DeviceBlockVector(const DeviceVector<Number> &src)
      : n_blocks(1)
      , blocks{src}
    {}

    /**
     * Constructor from a LinearAlgebra::distributed::BlockVector. Creates
     * a DeviceVector from each block and stores it.
     */
    template <typename MemorySpace>
    DeviceBlockVector(
      const LinearAlgebra::distributed::BlockVector<Number, MemorySpace> &src)
      : n_blocks(src.n_blocks())
    {
      Assert(src.n_blocks() <= n_max_dof_handlers,
             ExcMessage("Portable::MatrixFree is configured with " +
                        Utilities::to_string(n_max_dof_handlers) +
                        " but you are passing a BlockVector with " +
                        Utilities::to_string(src.n_blocks()) + " blocks."));

      for (int b = 0; b < src.n_blocks(); ++b)
        blocks[b] = DeviceVector<Number>(src.block(b).get_values(),
                                         src.block(b).locally_owned_size());
    }

    /**
     * Access block @p index.
     */
    DEAL_II_HOST_DEVICE
    DeviceVector<Number> &
    block(unsigned int index)
    {
      AssertIndexRange(index, n_blocks);
      return blocks[index];
    }

    /**
     * Access block @p index.
     */
    DEAL_II_HOST_DEVICE const DeviceVector<Number>                           &
    block(unsigned int index) const
    {
      AssertIndexRange(index, n_blocks);
      return blocks[index];
    }

  private:
    /**
     * The number of components / blocks
     */
    unsigned int n_blocks;

    /**
     * Storage for the blocks
     */
    Kokkos::Array<DeviceVector<Number>, n_max_dof_handlers> blocks;
  };

  /**
   * This class collects all the data that is stored for the matrix free
   * implementation. The storage scheme is tailored towards several loops
   * performed with the same data, i.e., typically doing many matrix-vector
   * products or residual computations on the same mesh.
   *
   * This class does not implement any operations involving finite element basis
   * functions, i.e., regarding the operation performed on the cells. For these
   * operations, the class FEEvaluation is designed to use the data collected in
   * this class.
   *
   * This class implements a loop over all cells (cell_loop()). This loop is
   * scheduled in such a way that cells that share degrees of freedom
   * are not worked on simultaneously, which implies that it is possible to
   * write to vectors in parallel without having to explicitly synchronize
   * access to these vectors and matrices. This class does not implement any
   * shape values, all it does is to cache the respective data. To implement
   * finite element operations, use the class Portable::FEEvaluation.
   *
   * This class traverse the cells in a different order than the usual
   * Triangulation class in deal.II.
   *
   * @note Only float and double are supported.
   */
  template <int dim, typename Number = double>
  class MatrixFree : public EnableObserverPointer
  {
  public:
    using jacobian_type = Tensor<2, dim, Tensor<1, dim, Number>>;
    using point_type    = Point<dim, Number>;
    using CellFilter =
      FilteredIterator<typename DoFHandler<dim>::active_cell_iterator>;
    using LevelCellFilter =
      FilteredIterator<typename DoFHandler<dim>::level_cell_iterator>;

    /**
     * Standardized data struct to pipe additional data to MatrixFree.
     */
    struct AdditionalData
    {
      /**
       * Constructor.
       */
      AdditionalData(
        const UpdateFlags  mapping_update_flags = update_gradients |
                                                  update_JxW_values |
                                                  update_quadrature_points,
        const bool         use_coloring         = false,
        const bool         overlap_communication_computation = false,
        const unsigned int mg_level  = numbers::invalid_unsigned_int,
        const unsigned int team_size = numbers::invalid_unsigned_int)
        : mapping_update_flags(mapping_update_flags)
        , use_coloring(use_coloring)
        , overlap_communication_computation(overlap_communication_computation)
        , mg_level(mg_level)
        , team_size(team_size)
      {}

      /**
       * This flag is used to determine which quantities should be cached. This
       * class can cache data needed for gradient computations (inverse
       * Jacobians), Jacobian determinants (JxW), quadrature points as well as
       * data for Hessians (derivative of Jacobians). By default, only data for
       * gradients and Jacobian determinants times quadrature weights, JxW, are
       * cached. If quadrature points of second derivatives are needed, they
       * must be specified by this field.
       */
      UpdateFlags mapping_update_flags;

      /**
       * If true, use graph coloring. Otherwise, use atomic operations. Graph
       * coloring ensures bitwise reproducibility but is slower on Pascal and
       * newer architectures.
       */
      bool use_coloring;

      /**
       * Overlap MPI communications with computation. This requires device-aware
       * MPI and use_coloring must be false.
       */
      bool overlap_communication_computation;

      /**
       * This parameter specifies the level in the triangulation from which the
       * indices are to be used. If the level is set to
       * numbers::invalid_unsigned_int (default value), the active cells are
       * gone through, otherwise the cells in the given local smoothing level.
       */
      unsigned int mg_level;

      /**
       * The team size used by the underlying kokkos team policy. If -1 is
       * provided then Kokkos::AUTO will be used.
       */
      unsigned int team_size;
    };



    /**
     * One entry of a general affine constraint, after hanging-node
     * substitutions.
     */
    struct ConstraintEntry
    {
      unsigned int            local_dof;
      types::global_dof_index vector_index;
      Number                  weight;
    };

    /**
     * General affine constraint entries grouped by cell. Both views are empty
     * if all constraints can be handled by the index map and hanging-node
     * masks.
     */
    struct GeneralAffineConstraints
    {
      Kokkos::View<unsigned int *, MemorySpace::Default::kokkos_space> offsets;
      Kokkos::View<ConstraintEntry *, MemorySpace::Default::kokkos_space>
        entries;

      DEAL_II_HOST_DEVICE unsigned int
      begin(const unsigned int cell) const
      {
        return offsets.size() == 0 ? 0 : offsets(cell);
      }

      DEAL_II_HOST_DEVICE unsigned int
      end(const unsigned int cell) const
      {
        return offsets.size() == 0 ? 0 : offsets(cell + 1);
      }
    };

    /**
     * Structure which is passed to the kernel for a single DoFHandler. It is
     * used to pass all the necessary information from the CPU to the GPU and is
     * precomputed on the CPU. This data is read-only once we run on the GPU.
     */
    struct PrecomputedData
    {
      /**
       * Kokkos::View of the quadrature points.
       */
      Kokkos::View<point_type **, MemorySpace::Default::kokkos_space> q_points;

      /**
       * Map the position in the local vector to the position in the global
       * vector. Degrees of freedom with Dirichlet constraints (constraints
       * without entries) are stored as numbers::invalid_dof_index.
       */
      Kokkos::View<types::global_dof_index **,
                   MemorySpace::Default::kokkos_space>
        local_to_global;

      /** General affine constraint rows omitted from local_to_global. */
      GeneralAffineConstraints general_affine_constraints;

      /**
       * Kokkos::View of the inverse Jacobian, stored in compressed form: for
       * a cell classified as Cartesian or affine only a single inverse
       * Jacobian is stored (at index data_index_offsets(cell)), while for a
       * general cell one inverse Jacobian per quadrature point is stored
       * (starting at index data_index_offsets(cell)).
       */
      Kokkos::View<Number *[dim][dim], MemorySpace::Default::kokkos_space>
        inv_jacobian;

      /**
       * Kokkos::View of the determinant of the mapping Jacobian times
       * quadrature weights, stored in compressed form: for a cell classified as
       * Cartesian or affine only the (constant) Jacobian determinant is stored
       * (at index data_index_offsets(cell)), which must be multiplied by the
       * quadrature weight of the respective quadrature point to obtain JxW,
       * while for a general cell the JxW values of all quadrature points are
       * stored (starting at index data_index_offsets(cell)). Use JxW_value() to
       * access the data.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space> JxW;

      /**
       * Geometric classification (Cartesian, affine, or general) of each cell.
       */
      Kokkos::View<::dealii::internal::MatrixFreeFunctions::GeometryType *,
                   MemorySpace::Default::kokkos_space>
        cell_type;

      /**
       * Index of the first entry of each cell within the compressed
       * inv_jacobian and JxW storage.
       */
      Kokkos::View<unsigned int *, MemorySpace::Default::kokkos_space>
        data_index_offsets;

      /**
       * Quadrature weights of the reference cell, used to compute JxW on
       * Cartesian and affine cells from the stored Jacobian determinant.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space> q_weights;

      /**
       * Mask deciding where constraints are set on a given cell.
       */
      Kokkos::View<dealii::internal::MatrixFreeFunctions::ConstraintKinds *,
                   MemorySpace::Default::kokkos_space>
        constraint_mask;

      /**
       * Values of the shape functions.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space> shape_values;

      /**
       * Gradients of the shape functions.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space>
        shape_gradients;

      /**
       * Gradients of the shape functions for collocation methods.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space>
        co_shape_gradients;

      /**
       * Weights used when resolving hanging nodes.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space>
        constraint_weights;

      /**
       * Number of cells.
       */
      unsigned int n_cells;

      /**
       * Number of components.
       */
      unsigned int n_components;

      /**
       * Global index of the first cell of the current color.
       * Here, the term 'global' indicates an aggregated number
       * across all colors in a parallel task setup, but still local
       * with respect to the current MPI process in an MPI-parallel
       * context.
       */
      unsigned int first_cell;

      /**
       * If true, use graph coloring has been used and we can simply add into
       * the destingation vector. Otherwise, use atomic operations.
       */
      bool use_coloring;

      /**
       * Encodes the type of element detected at construction. FEEvaluation
       * will select the most efficient algorithm based on the given element
       * type.
       */
      ::dealii::internal::MatrixFreeFunctions::ElementType element_type;

      /**
       * Size of the scratch pad for temporary storage in shared memory.
       */
      unsigned int scratch_pad_size;

      /**
       * Return the index into the compressed inv_jacobian storage for the
       * given cell and quadrature point.
       */
      DEAL_II_HOST_DEVICE unsigned int
      inv_jacobian_index(const int cell, const int q_point) const
      {
        return data_index_offsets(cell) +
               ((cell_type(cell) ==
                 ::dealii::internal::MatrixFreeFunctions::general) ?
                  q_point :
                  0);
      }

      /**
       * Return the mapped JxW for the given cell and
       * quadrature point, taking the compressed storage into account.
       */
      DEAL_II_HOST_DEVICE Number
      JxW_value(const int cell, const int q_point) const
      {
        const unsigned int offset = data_index_offsets(cell);
        return (cell_type(cell) ==
                ::dealii::internal::MatrixFreeFunctions::general) ?
                 JxW(offset + q_point) :
                 JxW(offset) * q_weights(q_point);
      }
    };


    /**
     * A pointer to this data structure is passed to the user code in
     * device code that computes operations in quadrature points. It
     * can be used to construct Portable::FEEvaluation objects and contains
     * necessary precomputed data and scratch memory space to perform
     * matrix-free evaluations.
     */
    struct Data
    {
      using TeamHandle = Kokkos::TeamPolicy<
        MemorySpace::Default::kokkos_space::execution_space>::member_type;

      /**
       * TeamPolicy handle.
       */
      TeamHandle team_member;

      const unsigned int n_q_points;
      const unsigned int n_dof_handler;
      const int          cell_index;
      const Kokkos::Array<PrecomputedData, n_max_dof_handlers>
        &precomputed_data;
      Kokkos::Array<SharedData<dim, Number>, n_max_dof_handlers> &shared_data;

      /**
       * Return the quadrature point index of the given cell and @p q_point index.
       * The index returned is only unique for a given MPI process.
       */
      DEAL_II_HOST_DEVICE unsigned int
      local_q_point_id(const unsigned int cell,
                       const unsigned int q_point) const
      {
        Assert(cell >= precomputed_data[0].first_cell,
               ExcMessage(
                 "The cell index is smaller than the first cell of the "
                 "current color."));

        AssertIndexRange(cell - precomputed_data[0].first_cell,
                         precomputed_data[0].n_cells);

        AssertIndexRange(q_point, n_q_points);

        Assert(precomputed_data[0].n_cells ==
                 precomputed_data[0].q_points.extent(1),
               ExcInternalError("q_points array has wrong size"));
        Assert(n_q_points == precomputed_data[0].q_points.extent(0),
               ExcInternalError("q_points array has wrong size"));

        return cell * n_q_points + q_point;
      }



      /**
       * Return the quadrature point.
       */
      DEAL_II_HOST_DEVICE
      typename Portable::MatrixFree<dim, Number>::point_type &
      get_quadrature_point(const unsigned int cell,
                           const unsigned int q_point) const
      {
        Assert(cell >= precomputed_data[0].first_cell,
               ExcMessage(
                 "The cell index is smaller than the first cell of the "
                 "current color."));
        const unsigned int local_cell = cell - precomputed_data[0].first_cell;
        Assert(precomputed_data[0].n_cells ==
                 precomputed_data[0].q_points.extent(1),
               ExcInternalError());
        AssertIndexRange(local_cell, precomputed_data[0].n_cells);
        AssertIndexRange(q_point, n_q_points);
        Assert(n_q_points == precomputed_data[0].q_points.extent(0),
               ExcInternalError());
        return precomputed_data[0].q_points(q_point, local_cell);
      }

      /**
       * Apply the given functor to each quadrature point in parallel.
       *
       * @p func needs to define
       * \code
       * DEAL_II_HOST_DEVICE void operator()(const int &q_point) const;
       * \endcode
       */
      template <typename Functor>
      DEAL_II_HOST_DEVICE void
      for_each_quad_point(const Functor &func) const
      {
        Kokkos::parallel_for(Kokkos::TeamThreadRange(team_member, n_q_points),
                             [&](const int &q) { func(q); });
        team_member.team_barrier();
      }
    };

    /**
     * Default constructor.
     */
    MatrixFree();

    /**
     * Extracts the information needed to perform loops over cells. The
     * DoFHandler and AffineConstraints objects describe the layout of
     * degrees of freedom, the DoFHandler and the mapping describe the
     * transformation from unit to real cell, and the finite element
     * underlying the DoFHandler together with the quadrature formula
     * describe the local operations. This function takes an IteratorFilters
     * object (predicate) to loop over a subset of the active cells. When using
     * MPI, the predicate should filter out non locally owned cells.
     */
    template <typename IteratorFiltersType>
    void
    reinit(const Mapping<dim>              &mapping,
           const DoFHandler<dim>           &dof_handler,
           const AffineConstraints<Number> &constraints,
           const Quadrature<1>             &quad,
           const IteratorFiltersType       &iterator_filter,
           const AdditionalData            &additional_data = AdditionalData());

    /**
     * Same as above using Iterators::LocallyOwnedCell() as predicate.
     */
    void
    reinit(const Mapping<dim>              &mapping,
           const DoFHandler<dim>           &dof_handler,
           const AffineConstraints<Number> &constraints,
           const Quadrature<1>             &quad,
           const AdditionalData            &additional_data = AdditionalData());

    /**
     * Initializes the data structures. Same as above but using a Q1 mapping.
     */
    void
    reinit(const DoFHandler<dim>           &dof_handler,
           const AffineConstraints<Number> &constraints,
           const Quadrature<1>             &quad,
           const AdditionalData            &additional_data = AdditionalData());


    /**
     * Reinit with a list of DoFHandler objects.
     */
    template <typename IteratorFiltersType>
    void
    reinit(const Mapping<dim>                                   &mapping,
           const std::vector<const DoFHandler<dim> *>           &dof_handler,
           const std::vector<const AffineConstraints<Number> *> &constraints,
           const Quadrature<1>                                  &quad,
           const IteratorFiltersType &iterator_filter,
           const AdditionalData      &additional_data = AdditionalData());

    /**
     * Same as above using Iterators::LocallyOwnedCell() as predicate.
     */
    void
    reinit(const Mapping<dim>                                   &mapping,
           const std::vector<const DoFHandler<dim> *>           &dof_handler,
           const std::vector<const AffineConstraints<Number> *> &constraints,
           const Quadrature<1>                                  &quad,
           const AdditionalData &additional_data = AdditionalData());

    /**
     * Return the Data structure associated with @p color.
     */
    PrecomputedData
    get_data(const unsigned int color,
             const unsigned int dof_handler_index = 0) const;

    // clang-format off
    /**
     * This method performs a loop over all cells and applies the local operation on
     * each element in parallel. @p func is a functor which is applied for each color
     * and each cell.
     *
     * If VectorType is a LinearAlgebra::distributed::Vector, @p func needs to define
     * \code
     * DEAL_II_HOST_DEVICE void operator()(
     *   const typename Portable::MatrixFree<dim, Number>::Data *data,
     *   const DeviceVector<Number>                             &src,
     *   DeviceVector<Number>                                   &dst) const;
     *
     * static const unsigned int n_q_points;
     * \endcode
     * If VectorType is a LinearAlgebra::distributed::BlockVector, @p func uses
     * BlockDeviceVector instead of DeviceVector for the `src` and `dst` arguments.
     *
     * While @p src can be left empty, @p dst must be provided and allocated with
     * a partitioner of one of the DoFHandlers of this MatrixFree object (or a BlockVector
     * with one block for each DoFHandler). If @p src is provided, it must have
     * the same partitioner as @p dst.
     */
    // clang-format on
    template <typename Functor, typename VectorType>
    void
    cell_loop(const Functor    &func,
              const VectorType &src,
              VectorType       &dst) const;

    /**
     * This method runs the loop over all cells and apply the local operation on
     * each element in parallel. This function is very similar to cell_loop()
     * but it uses a simpler functor.
     *
     * A typical usage of this function is to fill a Kokkos::View or
     * LinearAlgebra::distributed::Vector with data for every cell or
     * quadrature point. See step-64 for an example.
     *
     * @p func needs to define
     * \code
     * DEAL_II_HOST_DEVICE void operator()(
     *   const typename Portable::MatrixFree<dim, Number>::Data *data);
     *
     * static const unsigned int n_q_points;
     * \endcode
     */
    template <typename Functor>
    void
    evaluate_coefficients(Functor func) const;

    /**
     * Copy the values of the constrained entries from @p src to @p dst. This is
     * used to impose zero Dirichlet boundary conditions.
     *
     * @p dof_handler_index is used to select the DoFHandler object.
     */
    template <typename VectorType>
    void
    copy_constrained_values(const VectorType  &src,
                            VectorType        &dst,
                            const unsigned int dof_handler_index = 0) const;

    /**
     * Copy the values of the constrained entries from @p src to @p dst. This is
     * used to impose zero Dirichlet boundary conditions.
     *
     * This is a specialization for BlockVector and will copy the constrained
     * values for all DoFHandlers. The number of blocks in @p src and @p dst must
     * be equal to the number of DoFHandlers of this MatrixFree object.
     */
    void
    copy_constrained_values(
      const LinearAlgebra::distributed::BlockVector<Number,
                                                    MemorySpace::Default> &src,
      LinearAlgebra::distributed::BlockVector<Number, MemorySpace::Default>
        &dst) const;

    /**
     * Set the entries in @p dst corresponding to constrained values to @p value.
     * The main purpose of this function is to set the constrained entries of
     * the source vector used in cell_loop() to zero.
     *
     * @p dof_handler_index is used to select the DoFHandler object.
     */
    template <typename VectorType>
    void
    set_constrained_values(const Number       value,
                           VectorType        &dst,
                           const unsigned int dof_handler_index = 0) const;

    /**
     * Initialize a distributed vector. The local elements correspond to the
     * locally owned degrees of freedom and the ghost elements correspond to the
     * (additional) locally relevant dofs.
     *
     * If the MatrixFree class is initialized with more than one DoFHandler, it
     * can be chosen with @p dof_handler_index.
     */
    template <typename MemorySpaceType>
    void
    initialize_dof_vector(
      LinearAlgebra::distributed::Vector<Number, MemorySpaceType> &vec,
      const unsigned int dof_handler_index = 0) const;

    /**
     * Initialize a distributed block vector. The local elements correspond to
     * the locally owned degrees of freedom and the ghost elements correspond to
     * the (additional) locally relevant dofs. This version creates one block
     * for each DoFHandler provided when the MatrixFree class was initialized.
     */
    template <typename MemorySpaceType>
    void
    initialize_dof_vector(
      LinearAlgebra::distributed::BlockVector<Number, MemorySpaceType> &vec)
      const;

    /**
     * Return the colored graph of locally owned active cells.
     *
     * @warning if MatrixFree is initialized for a specific multigrid level,
     * this function will throw an exception.
     */
    const std::vector<std::vector<CellFilter>> &
    get_colored_graph() const;

    /**
     * Return the colored graph of locally owned level cells.
     *
     * @warning if MatrixFree is initialized for active cells,
     * this function will throw an exception.
     */
    const std::vector<std::vector<LevelCellFilter>> &
    get_colored_level_graph() const;

    /**
     * Return the partitioner that represents the locally owned data and the
     * ghost indices where access is needed to for the cell loop. The
     * partitioner is constructed from the locally owned dofs and ghost dofs
     * given by the respective fields. If you want to have specific information
     * about these objects, you can query them with the respective access
     * functions. If you just want to initialize a (parallel) vector, you should
     * usually prefer this data structure as the data exchange information can
     * be reused from one vector to another.
     */
    const std::shared_ptr<const Utilities::MPI::Partitioner> &
    get_vector_partitioner(const unsigned int dof_handler_index = 0) const;

    /**
     * Return the DoFHandler with index `dof_handler_index`.
     */
    const DoFHandler<dim> &
    get_dof_handler(const unsigned int dof_handler_index = 0) const;

    /**
     * Return the local smoothing multigrid level that this object has been
     * initialized with. The level is `numbers::invalid_unsigned_int` for active
     * cells.
     */
    unsigned int
    get_mg_level() const;

    /**
     * Return the cell iterator given the index within the color.
     *
     * @param color The color index
     * @param index The index within the color
     * @param dof_handler_index Index of the DoFHandler (default 0)
     */
    typename DoFHandler<dim>::cell_iterator
    get_cell_iterator(const unsigned int color,
                      const unsigned int index,
                      const unsigned int dof_handler_index = 0) const;

    /**
     * Return the entries (cells) per color.
     */
    unsigned int
    n_cells_per_color(const unsigned int color) const;

    /**
     * Return the flag indicating whether overlap MPI communication with
     * computation is used as was set by
     * AdditionalData::overlap_communication_computation.
     */
    bool
    use_overlap_communication_computation() const;

    /**
     * Return an approximation of the memory consumption of this class in bytes.
     */
    std::size_t
    memory_consumption() const;

  private:
    /**
     * Initializes the data structures.
     */
    template <typename IteratorFiltersType>
    void
    internal_reinit(
      const Mapping<dim>                                   &mapping,
      const std::vector<const DoFHandler<dim> *>           &dof_handler,
      const std::vector<const AffineConstraints<Number> *> &constraints,
      const Quadrature<1>                                  &quad,
      const IteratorFiltersType                            &iterator_filter,
      const std::shared_ptr<const MPI_Comm>                &comm,
      const AdditionalData                                  additional_data);

    /**
     * Helper function. Loop over all the cells and apply the functor on each
     * element in parallel. This function is used when MPI is not used.
     */
    template <typename Functor, typename VectorType>
    void
    serial_cell_loop(const Functor    &func,
                     const VectorType &src,
                     VectorType       &dst) const;

    /**
     * Helper function. Loop over all the cells and apply the functor on each
     * element in parallel. This function is used when MPI is used.
     */
    template <typename Functor>
    void
    distributed_cell_loop(
      const Functor &func,
      const LinearAlgebra::distributed::Vector<Number, MemorySpace::Default>
                                                                       &src,
      LinearAlgebra::distributed::Vector<Number, MemorySpace::Default> &dst)
      const;

    /**
     * Same as above but for BlockVector.
     */
    template <typename Functor>
    void
    distributed_cell_loop(
      const Functor                                                       &func,
      const LinearAlgebra::distributed::BlockVector<Number,
                                                    MemorySpace::Default> &src,
      LinearAlgebra::distributed::BlockVector<Number, MemorySpace::Default>
        &dst) const;


    /**
     * Unique ID associated with the object.
     */
    int my_id;

    /**
     * If true, use graph coloring. Otherwise, use atomic operations. Graph
     * coloring ensures bitwise reproducibility but is slower on Pascal and
     * newer architectures.
     */
    bool use_coloring;

    /**
     *  Overlap MPI communications with computation. This requires device-aware
     *  MPI and use_coloring must be false.
     */
    bool overlap_communication_computation;

    /**
     * Multigrid level for which this MatrixFree object is initialized.
     * If set to numbers::invalid_unsigned_int, this operates on active cells.
     */
    unsigned int mg_level;

    /**
     * The team size used by the underlying kokkos team policy. If -1 is
     * provided then Kokkos::AUTO will be used.
     */
    unsigned int team_size;


    /**
     * Store data that is specific to the quadrature and mapping and common to
     * all DoFHandlers.
     */
    struct MappingInfo
    {
      /**
       * Vector of Kokkos::View to the quadrature points associated with the
       * cells of each color.
       */
      std::vector<
        Kokkos::View<point_type **, MemorySpace::Default::kokkos_space>>
        q_points;

      /**
       * Vector of Kokkos::View of the compressed (see PrecomputedData) inverse
       * Jacobian associated with the cells of each color.
       */
      std::vector<
        Kokkos::View<Number *[dim][dim], MemorySpace::Default::kokkos_space>>
        inv_jacobian;

      /**
       * Vector of Kokkos::View to the compressed (see PrecomputedData) Jacobian
       * times the weights associated with the cells of each color.
       */
      std::vector<Kokkos::View<Number *, MemorySpace::Default::kokkos_space>>
        JxW;

      /**
       * Vector of Kokkos::View to the geometry types associated with the cells
       * of each color.
       */
      std::vector<
        Kokkos::View<::dealii::internal::MatrixFreeFunctions::GeometryType *,
                     MemorySpace::Default::kokkos_space>>
        cell_type;

      /**
       * Vector of Kokkos::View to the corresponding index of the first entry
       * for each cell within the compressed JxW and inv_jacobian storages for
       * each color.
       */
      std::vector<
        Kokkos::View<unsigned int *, MemorySpace::Default::kokkos_space>>
        data_index_offsets;

      /**
       * Quadrature weights of the reference cell.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space> q_weights;
    };

    /**
     * Store information for each quadrature formula / mapping. Currently always
     * exactly size 1.
     */
    std::vector<MappingInfo> mapping_info;

    /**
     * Store data that is specific to each DoFHandler.
     */
    struct DoFInfo
    {
      /**
       * Total number of degrees of freedom.
       */
      types::global_dof_index n_dofs;

      /**
       * Encodes the type of element detected at construction. FEEvaluation
       * will select the most efficient algorithm based on the given element
       * type.
       */
      ::dealii::internal::MatrixFreeFunctions::ElementType element_type;

      /**
       * Size of the scratch pad for temporary storage in shared memory.
       */
      unsigned int scratch_pad_size;

      /**
       * Degree of the finite element used.
       */
      unsigned int fe_degree;

      /**
       * Number of components.
       */
      unsigned int n_components;

      /**
       * Number of scalar degrees of freedom per cell.
       */
      unsigned int scalar_dofs_per_cell;

      /**
       * Number of degrees of freedom per cell.
       */
      unsigned int dofs_per_cell;

      /**
       * Number of constrained degrees of freedom.
       */
      unsigned int n_constrained_dofs;

      /**
       * Map the position in the local vector to the position in the global
       * vector.
       */
      std::vector<Kokkos::View<types::global_dof_index **,
                               MemorySpace::Default::kokkos_space>>
        local_to_global;

      /** General affine constraint rows omitted from local_to_global. */
      std::vector<GeneralAffineConstraints> general_affine_constraints;

      /**
       * Kokkos::View to the constrained degrees of freedom.
       */
      Kokkos::View<types::global_dof_index *,
                   MemorySpace::Default::kokkos_space>
        constrained_dofs;

      /**
       * Mask deciding where constraints are set on a given cell.
       */
      std::vector<
        Kokkos::View<dealii::internal::MatrixFreeFunctions::ConstraintKinds *,
                     MemorySpace::Default::kokkos_space>>
        constraint_mask;

      /**
       * Values of the shape functions.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space> shape_values;

      /**
       * Gradients of the shape functions.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space>
        shape_gradients;

      /**
       * Gradients of the shape functions for collocation methods.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space>
        co_shape_gradients;

      /**
       * Weights used when resolving hanging nodes.
       */
      Kokkos::View<Number *, MemorySpace::Default::kokkos_space>
        constraint_weights;

      /**
       * Pointer to the DoFHandler object.
       */
      const DoFHandler<dim> *dof_handler;

      /**
       * Shared pointer to a Partitioner for distributed Vectors used in
       * cell_loop. When MPI is not used the pointer is null.
       */
      std::shared_ptr<const Utilities::MPI::Partitioner> partitioner;
    };

    /**
     * Store information necessary for each DoFHandler
     */
    std::vector<DoFInfo> dof_handler_data;

    /**
     * Number of quadrature points per cells.
     */
    unsigned int q_points_per_cell;

    /**
     * Number of colors produced by the graph coloring algorithm.
     */
    unsigned int n_colors;

    /**
     * Number of cells in each color.
     */
    std::vector<unsigned int> n_cells;

    /**
     * Global index of the first cell of the current color.
     * Here, the term 'global' indicates an aggregated number
     * across all colors in a parallel task setup, but still local
     * with respect to the current MPI process in an MPI-parallel
     * context.
     */
    std::vector<unsigned int> first_cell;

    /**
     * Colored graph of locally owned active cells (used when mg_level ==
     * invalid).
     */
    std::vector<std::vector<CellFilter>> graph;

    /**
     * Colored graph of locally owned level cells (used when mg_level !=
     * invalid).
     */
    std::vector<std::vector<LevelCellFilter>> level_graph;

    friend class internal::ReinitHelper<dim, Number>;
  };



  template <int dim, typename Number>
  struct SharedData
  {
    using TeamHandle = Kokkos::TeamPolicy<
      MemorySpace::Default::kokkos_space::execution_space>::member_type;

    using SharedViewValues = Kokkos::View<
      Number **,
      MemorySpace::Default::kokkos_space::execution_space::scratch_memory_space,
      Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using SharedViewGradients = Kokkos::View<
      Number ***,
      MemorySpace::Default::kokkos_space::execution_space::scratch_memory_space,
      Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using SharedViewScratchPad = Kokkos::View<
      Number *,
      MemorySpace::Default::kokkos_space::execution_space::scratch_memory_space,
      Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

    /**
     * Allocate Kokkos Views of the right size.
     */
    DEAL_II_HOST_DEVICE
    void
    reinit(const TeamHandle                                        &team_handle,
           const unsigned int                                       n_q_points,
           const typename MatrixFree<dim, Number>::PrecomputedData &gpu_data)
    {
      values      = SharedViewValues(team_handle.team_shmem(),
                                     n_q_points,
                                     gpu_data.n_components);
      gradients   = SharedViewGradients(team_handle.team_shmem(),
                                        n_q_points,
                                        dim,
                                        gpu_data.n_components);
      scratch_pad = SharedViewScratchPad(team_handle.team_shmem(),
                                         gpu_data.scratch_pad_size);
    }

    /**
     * Memory for dof and quad values.
     */
    SharedViewValues values;

    /**
     * Memory for computed gradients in reference coordinate system.
     */
    SharedViewGradients gradients;

    /**
     * Memory for temporary arrays required by evaluation and integration.
     */
    SharedViewScratchPad scratch_pad;
  };



  /**
   * Structure which is passed to the kernel. It is used to pass all the
   * necessary information from the CPU to the GPU.
   */
  template <int dim, typename Number>
  struct DataHost
  {
    /**
     * Kokkos::View of quadrature points on the host.
     */
    typename Kokkos::View<Point<dim, Number> **,
                          MemorySpace::Default::kokkos_space>::host_mirror_type
      q_points;

    /**
     * Map the position in the local vector to the position in the global
     * vector.
     */
    typename Kokkos::View<types::global_dof_index **,
                          MemorySpace::Default::kokkos_space>::host_mirror_type
      local_to_global;

    /**
     * Kokkos::View of inverse Jacobians on the host in compressed (see
     * PrecomputedData) form.
     */
    typename Kokkos::View<Number *[dim][dim],
                          MemorySpace::Default::kokkos_space>::host_mirror_type
      inv_jacobian;

    /**
     * Kokkos::View of Jacobian times the weights on the host in compressed (see
     * PrecomputedData) form.
     */
    typename Kokkos::View<Number *,
                          MemorySpace::Default::kokkos_space>::host_mirror_type
      JxW;

    /**
     * Geometric classification (Cartesian, affine, or general) of each cell
     * on the host.
     */
    typename Kokkos::View<
      ::dealii::internal::MatrixFreeFunctions::GeometryType *,
      MemorySpace::Default::kokkos_space>::host_mirror_type cell_type;

    /**
     * Index of the first entry of each cell within the compressed
     * inv_jacobian and JxW storage on the host.
     */
    typename Kokkos::View<unsigned int *,
                          MemorySpace::Default::kokkos_space>::host_mirror_type
      data_index_offsets;

    /**
     * Quadrature weights of the reference cell on the host.
     */
    typename Kokkos::View<Number *,
                          MemorySpace::Default::kokkos_space>::host_mirror_type
      q_weights;

    /**
     * Number of cells.
     */
    unsigned int n_cells;

    /**
     * Global index of the first cell of the current color.
     * Here, the term 'global' indicates an aggregated number
     * across all colors in a parallel task setup, but still local
     * with respect to the current MPI process in an MPI-parallel
     * context.
     */
    unsigned int first_cell;

    /**
     * Mask deciding where constraints are set on a given cell.
     */
    typename Kokkos::View<
      dealii::internal::MatrixFreeFunctions::ConstraintKinds *,
      MemorySpace::Default::kokkos_space>::host_mirror_type constraint_mask;

    /**
     * If true, use graph coloring has been used and we can simply add into
     * the destingation vector. Otherwise, use atomic operations.
     */
    bool use_coloring;



    /**
     * This function is the host version of local_q_point_id().
     */
    unsigned int
    local_q_point_id(const unsigned int cell,
                     const unsigned int n_q_points,
                     const unsigned int q_point) const
    {
      return cell * n_q_points + q_point;
    }



    /**
     * This function is the host version of get_quadrature_point().
     */
    Point<dim, Number>
    get_quadrature_point(const unsigned int cell,
                         const unsigned int q_point) const
    {
      return q_points(q_point, cell - first_cell);
    }

    /**
     * This function is the host version of
     * PrecomputedData::inv_jacobian_index().
     */
    unsigned int
    inv_jacobian_index(const unsigned int cell,
                       const unsigned int q_point) const
    {
      return data_index_offsets(cell) +
             ((cell_type(cell) ==
               ::dealii::internal::MatrixFreeFunctions::general) ?
                q_point :
                0);
    }

    /**
     * This function is the host version of PrecomputedData::JxW_value().
     */
    Number
    JxW_value(const unsigned int cell, const unsigned int q_point) const
    {
      const unsigned int offset = data_index_offsets(cell);
      return (cell_type(cell) ==
              ::dealii::internal::MatrixFreeFunctions::general) ?
               JxW(offset + q_point) :
               JxW(offset) * q_weights(q_point);
    }
  };



  /**
   * Copy @p data from the @ref GlossDevice "device" to the host. @p update_flags should be
   * identical to the one used in MatrixFree::AdditionalData.
   *
   * @relates Portable::MatrixFree
   */
  template <int dim, typename Number>
  DataHost<dim, Number>
  copy_mf_data_to_host(
    const typename dealii::Portable::MatrixFree<dim, Number>::PrecomputedData
                      &data,
    const UpdateFlags &update_flags)
  {
    DataHost<dim, Number> data_host;

    data_host.n_cells      = data.n_cells;
    data_host.first_cell   = data.first_cell;
    data_host.use_coloring = data.use_coloring;

    const auto create_mirror_without_initializing = [](const auto &view) {
#if DEAL_II_KOKKOS_VERSION_GTE(3, 6, 0)
      return Kokkos::create_mirror(Kokkos::WithoutInitializing, view);
#else
      return Kokkos::create_mirror(view);
#endif
    };

    MemorySpace::Default::kokkos_space::execution_space exec;

    if (update_flags & update_quadrature_points)
      {
        data_host.q_points = create_mirror_without_initializing(data.q_points);
        Kokkos::deep_copy(exec, data_host.q_points, data.q_points);
      }

    data_host.local_to_global =
      create_mirror_without_initializing(data.local_to_global);
    Kokkos::deep_copy(exec, data_host.local_to_global, data.local_to_global);

    if (update_flags & update_gradients)
      {
        data_host.inv_jacobian =
          create_mirror_without_initializing(data.inv_jacobian);
        Kokkos::deep_copy(exec, data_host.inv_jacobian, data.inv_jacobian);
      }

    if (update_flags & update_JxW_values)
      {
        data_host.JxW = create_mirror_without_initializing(data.JxW);
        Kokkos::deep_copy(exec, data_host.JxW, data.JxW);
      }

    data_host.cell_type = create_mirror_without_initializing(data.cell_type);
    Kokkos::deep_copy(exec, data_host.cell_type, data.cell_type);

    data_host.data_index_offsets =
      create_mirror_without_initializing(data.data_index_offsets);
    Kokkos::deep_copy(exec,
                      data_host.data_index_offsets,
                      data.data_index_offsets);

    data_host.q_weights = create_mirror_without_initializing(data.q_weights);
    Kokkos::deep_copy(exec, data_host.q_weights, data.q_weights);

    data_host.constraint_mask =
      create_mirror_without_initializing(data.constraint_mask);
    Kokkos::deep_copy(exec, data_host.constraint_mask, data.constraint_mask);

    exec.fence();

    return data_host;
  }


  /*----------------------- Inline functions ---------------------------------*/

#ifndef DOXYGEN

  template <int dim, typename Number>
  inline const std::vector<std::vector<
    FilteredIterator<typename DoFHandler<dim>::active_cell_iterator>>> &
  MatrixFree<dim, Number>::get_colored_graph() const
  {
    AssertThrow(
      mg_level == numbers::invalid_unsigned_int,
      ExcMessage(
        "The MatrixFree object has been initialized for a specific "
        "multigrid level. This function is only available when working "
        "on active cells."));
    return graph;
  }



  template <int dim, typename Number>
  inline const std::vector<std::vector<
    FilteredIterator<typename DoFHandler<dim>::level_cell_iterator>>> &
  MatrixFree<dim, Number>::get_colored_level_graph() const
  {
    AssertThrow(
      mg_level != numbers::invalid_unsigned_int,
      ExcMessage("The MatrixFree object has been initialized for active cells. "
                 "This function is only available when working on a specific "
                 "multigrid level."));
    return level_graph;
  }



  template <int dim, typename Number>
  inline const std::shared_ptr<const Utilities::MPI::Partitioner> &
  MatrixFree<dim, Number>::get_vector_partitioner(
    const unsigned int dof_handler_index) const
  {
    Assert(dof_handler_data.size() > 0, ExcNotInitialized());
    AssertIndexRange(dof_handler_index, dof_handler_data.size());
    return dof_handler_data[dof_handler_index].partitioner;
  }



  template <int dim, typename Number>
  inline unsigned int
  MatrixFree<dim, Number>::get_mg_level() const
  {
    return mg_level;
  }



  template <int dim, typename Number>
  inline const DoFHandler<dim> &
  MatrixFree<dim, Number>::get_dof_handler(
    const unsigned int dof_handler_index) const
  {
    Assert(dof_handler_data.size() > 0, ExcNotInitialized());
    AssertIndexRange(dof_handler_index, dof_handler_data.size());

    return *dof_handler_data[dof_handler_index].dof_handler;
  }


  template <int dim, typename Number>
  typename DoFHandler<dim>::cell_iterator
  MatrixFree<dim, Number>::get_cell_iterator(
    const unsigned int color,
    const unsigned int index,
    const unsigned int dof_handler_index) const
  {
    if (mg_level == numbers::invalid_unsigned_int)
      {
        AssertIndexRange(color, get_colored_graph().size());
        AssertIndexRange(index, get_colored_graph()[color].size());

        const unsigned int cell_level =
          get_colored_graph()[color][index]->level();

        const unsigned int cell_index =
          get_colored_graph()[color][index]->index();

        return typename DoFHandler<dim>::cell_iterator(
          &(get_dof_handler(dof_handler_index).get_triangulation()),
          cell_level,
          cell_index,
          &get_dof_handler(dof_handler_index));
      }
    else
      {
        AssertIndexRange(color, get_colored_level_graph().size());
        AssertIndexRange(index, get_colored_level_graph()[color].size());

        const unsigned int cell_level =
          get_colored_level_graph()[color][index]->level();

        const unsigned int cell_index =
          get_colored_level_graph()[color][index]->index();

        return typename DoFHandler<dim>::cell_iterator(
          &(get_dof_handler(dof_handler_index).get_triangulation()),
          cell_level,
          cell_index,
          &get_dof_handler(dof_handler_index));
      }
  }



  template <int dim, typename Number>
  inline unsigned int
  MatrixFree<dim, Number>::n_cells_per_color(const unsigned int color) const
  {
    AssertIndexRange(color, n_cells.size());
    return n_cells[color];
  }



  template <int dim, typename Number>
  inline bool
  MatrixFree<dim, Number>::use_overlap_communication_computation() const
  {
    return overlap_communication_computation;
  }

#endif

} // namespace Portable

DEAL_II_NAMESPACE_CLOSE

#endif
