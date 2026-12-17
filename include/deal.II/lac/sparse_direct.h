// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2001 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#ifndef dealii_sparse_direct_h
#define dealii_sparse_direct_h



#include <deal.II/base/config.h>

#include <deal.II/base/enable_observer_pointer.h>
#include <deal.II/base/exceptions.h>

#include <deal.II/lac/block_sparse_matrix.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparse_matrix_ez.h>
#include <deal.II/lac/vector.h>

#ifdef DEAL_II_WITH_UMFPACK
#  include <umfpack.h>
#endif

#ifdef DEAL_II_WITH_MUMPS
#  include <dmumps_c.h>
#endif

#ifdef DEAL_II_WITH_TRILINOS
#  include <deal.II/lac/trilinos_block_sparse_matrix.h>
#  include <deal.II/lac/trilinos_parallel_block_vector.h>
#  include <deal.II/lac/trilinos_sparse_matrix.h>
#  include <deal.II/lac/trilinos_vector.h>
#endif

#ifdef DEAL_II_WITH_PETSC
#  include <deal.II/lac/petsc_block_sparse_matrix.h>
#  include <deal.II/lac/petsc_block_vector.h>
#  include <deal.II/lac/petsc_sparse_matrix.h>
#  include <deal.II/lac/petsc_vector.h>
#endif

#ifdef DEAL_II_WITH_PSBLAS
#  include <deal.II/lac/psblas_sparse_matrix.h>
#  include <deal.II/lac/psblas_vector.h>
#endif

#include <complex>

DEAL_II_NAMESPACE_OPEN

namespace types
{
  /**
   * Index type for UMFPACK. SuiteSparse_long has to be used here for the
   * Windows 64 build.
   */
#ifdef SuiteSparse_long
  using suitesparse_index = SuiteSparse_long;
#else
  using suitesparse_index = long int;
#endif

#ifdef DEAL_II_WITH_MUMPS
  using mumps_index = MUMPS_INT;
  using mumps_nnz   = MUMPS_INT8;
#else
  using mumps_index = int;
  using mumps_nnz   = std::size_t;
#endif


} // namespace types

/**
 * This class provides an interface to the sparse direct solver UMFPACK, which
 * is part of the SuiteSparse library (see <a
 * href="http://faculty.cse.tamu.edu/davis/suitesparse.html">this link</a>).
 * UMFPACK is a set of routines for solving non-symmetric sparse linear
 * systems, Ax=b, using the Unsymmetric-pattern MultiFrontal method and direct
 * sparse LU factorization. Matrices may have symmetric or unsymmetric
 * sparsity patterns, and may have unsymmetric entries. The use of this class
 * is explained in the step-22 and step-29
 * tutorial programs.
 *
 * This matrix class implements the usual interface of preconditioners, that
 * is a function initialize(const SparseMatrix<double>&matrix,const
 * AdditionalData) for initializing and the whole set of vmult() functions
 * common to all matrices. Implemented here are only vmult() and vmult_add(),
 * which perform multiplication with the inverse matrix. Furthermore, this
 * class provides an older interface, consisting of the functions factorize()
 * and solve(). Both interfaces are interchangeable.
 *
 * @note This class exists if the <a
 * href="http://faculty.cse.tamu.edu/davis/suitesparse.html">UMFPACK</a>
 * interface was not explicitly disabled during configuration.
 *
 * @note UMFPACK has its own license, independent of that of deal.II. If you
 * want to use the UMFPACK you have to accept that license. It is linked to
 * from the deal.II ReadMe file. UMFPACK is included courtesy of its author,
 * <a href="http://faculty.cse.tamu.edu/davis/welcome.html">Timothy
 * A. Davis</a>.
 *
 *
 * <h4>Instantiations</h4>
 *
 * There are instantiations of this class for SparseMatrix<double>,
 * SparseMatrix<float>, SparseMatrixEZ<float>, SparseMatrixEZ<double>,
 * BlockSparseMatrix<double>, and BlockSparseMatrix<float>.
 *
 * This class is not instantiated for the matrix types in namespace
 * PETScWrappers or TrilinosWrappers. However, PETScWrappers::SparseDirectMUMPS
 * can be used for PETSc matrices, and in fact even works for parallel
 * computations.
 *
 * @ingroup Solvers Preconditioners
 */
class SparseDirectUMFPACK : public EnableObserverPointer
{
public:
  /**
   * Declare type for container size.
   */
  using size_type = types::global_dof_index;

  /**
   * Dummy class needed for the usual initialization interface of
   * preconditioners.
   */
  class AdditionalData
  {};


  /**
   * Constructor. See the documentation of this class for the meaning of the
   * parameters to this function.
   */
  SparseDirectUMFPACK();

  /**
   * Destructor.
   */
  ~SparseDirectUMFPACK() override;

  /**
   * @name Setting up a sparse factorization
   */
  /**
   * @{
   */

  /**
   * This function does nothing. It is only here to provide a interface
   * consistent with other sparse direct solvers.
   */
  void
  initialize(const SparsityPattern &sparsity_pattern);

  /**
   * Factorize the matrix. This function may be called multiple times for
   * different matrices, after the object of this class has been initialized
   * for a certain sparsity pattern. You may therefore save some computing
   * time if you want to invert several matrices with the same sparsity
   * pattern. However, note that the bulk of the computing time is actually
   * spent in the factorization, so this functionality may not always be of
   * large benefit.
   *
   * In contrast to the other direct solver classes, the initialization method
   * does nothing. Therefore initialize is not automatically called by this
   * method, when the initialization step has not been performed yet.
   *
   * This function copies the contents of the matrix into its own storage; the
   * matrix can therefore be deleted after this operation, even if subsequent
   * solves are required.
   */
  template <class Matrix>
  void
  factorize(const Matrix &matrix);

  /**
   * Initialize memory and call SparseDirectUMFPACK::factorize.
   */
  template <class Matrix>
  void
  initialize(const Matrix        &matrix,
             const AdditionalData additional_data = AdditionalData());

  /**
   * @}
   */

  /**
   * @name Functions that represent the inverse of a matrix
   */
  /**
   * @{
   */

  /**
   * Preconditioner interface function. Usually, given the source vector, this
   * method returns an approximate solution of <i>Ax = b</i>. As this class
   * provides a wrapper to a direct solver, here it is actually the exact
   * solution (exact within the range of numerical accuracy of course).
   *
   * In other words, this function actually multiplies with the exact inverse
   * of the matrix, $A^{-1}$.
   */
  void
  vmult(Vector<double> &dst, const Vector<double> &src) const;

  /**
   * Same as before, but for block vectors.
   */
  void
  vmult(BlockVector<double> &dst, const BlockVector<double> &src) const;

  /**
   * Same as before, but uses the transpose of the matrix, i.e. this function
   * multiplies with $A^{-T}$.
   */
  void
  Tvmult(Vector<double> &dst, const Vector<double> &src) const;

  /**
   * Same as before, but for block vectors
   */
  void
  Tvmult(BlockVector<double> &dst, const BlockVector<double> &src) const;

  /**
   * Return the dimension of the codomain (or range) space. Note that the
   * matrix is of dimension $m \times n$.
   */
  size_type
  m() const;

  /**
   * Return the dimension of the domain space. Note that the matrix is of
   * dimension $m \times n$.
   */
  size_type
  n() const;

  /**
   * @}
   */

  /**
   * @name Functions that solve linear systems
   */
  /**
   * @{
   */

  /**
   * Solve for a certain right hand side vector. This function may be called
   * multiple times for different right hand side vectors after the matrix has
   * been factorized. This yields substantial savings in computing time, since
   * the actual solution is fast, compared to the factorization of the matrix.
   *
   * The solution will be returned in place of the right hand side vector.
   *
   * @param[in,out] rhs_and_solution A vector that contains the right hand side
   *   $b$ of a linear system $Ax=b$ upon calling this function, and that
   *   contains the solution $x$ of the linear system after calling this
   *   function.
   * @param[in] transpose If set to true, this function solves the linear
   *   $A^T x = b$ instead of $Ax=b$.
   *
   * @pre You need to call factorize() before this function can be called.
   */
  void
  solve(Vector<double> &rhs_and_solution, const bool transpose = false) const;

  /**
   * Like the previous function, but for a complex-valued right hand side
   * and solution vector.
   *
   * If the matrix that was previously factorized had complex-valued entries,
   * then the `rhs_and_solution` vector will, upon return from this function,
   * simply contain the solution of the linear system $Ax=b$. If the matrix
   * was real-valued, then this is also true, but the solution will simply
   * be computed by applying the factorized $A^{-1}$ to both the
   * real and imaginary parts of the right hand side vector.
   */
  void
  solve(Vector<std::complex<double>> &rhs_and_solution,
        const bool                    transpose = false) const;

  /**
   * Same as before, but for block vectors.
   */
  void
  solve(BlockVector<double> &rhs_and_solution,
        const bool           transpose = false) const;

  /**
   * Same as before, but for complex-valued block vectors.
   */
  void
  solve(BlockVector<std::complex<double>> &rhs_and_solution,
        const bool                         transpose = false) const;

  /**
   * Call the two functions factorize() and solve() in that order, i.e.
   * perform the whole solution process for the given right hand side vector.
   *
   * The solution will be returned in place of the right hand side vector.
   */
  template <class Matrix>
  void
  solve(const Matrix   &matrix,
        Vector<double> &rhs_and_solution,
        const bool      transpose = false);

  /**
   * Same as before, but for complex-valued solution vectors.
   */
  template <class Matrix>
  void
  solve(const Matrix                 &matrix,
        Vector<std::complex<double>> &rhs_and_solution,
        const bool                    transpose = false);

  /**
   * Same as before, but for block vectors.
   */
  template <class Matrix>
  void
  solve(const Matrix        &matrix,
        BlockVector<double> &rhs_and_solution,
        const bool           transpose = false);

  /**
   * Same as before, but for complex-valued block vectors.
   */
  template <class Matrix>
  void
  solve(const Matrix                      &matrix,
        BlockVector<std::complex<double>> &rhs_and_solution,
        const bool                         transpose = false);

  /**
   * @}
   */

  /**
   * One of the UMFPack routines threw an error. The error code is included in
   * the output and can be looked up in the UMFPack user manual. The name of
   * the routine is included for reference.
   */
  DeclException2(
    ExcUMFPACKError,
    std::string,
    int,
    << "UMFPACK routine " << arg1 << " returned error status " << arg2 << '.'
    << "\n\n"
    << ("A complete list of error codes can be found in the file "
        "<bundled/umfpack/UMFPACK/Include/umfpack.h>."
        "\n\n"
        "That said, the two most common errors that can happen are "
        "that your matrix cannot be factorized because it is "
        "rank deficient, and that UMFPACK runs out of memory "
        "because your problem is too large."
        "\n\n"
        "The first of these cases most often happens if you "
        "forget terms in your bilinear form necessary to ensure "
        "that the matrix has full rank, or if your equation has a "
        "spatially variable coefficient (or nonlinearity) that is "
        "supposed to be strictly positive but, for whatever "
        "reasons, is negative or zero. In either case, you probably "
        "want to check your assembly procedure. Similarly, a "
        "matrix can be rank deficient if you forgot to apply the "
        "appropriate boundary conditions. For example, the "
        "Laplace equation for a problem where only Neumann boundary "
        "conditions are posed (or where you forget to apply Dirichlet "
        "boundary conditions) has exactly one eigenvalue equal to zero "
        "and its rank is therefore deficient by one. Finally, the matrix "
        "may be rank deficient because you are using a quadrature "
        "formula with too few quadrature points."
        "\n\n"
        "The other common situation is that you run out of memory. "
        "On a typical laptop or desktop, it should easily be possible "
        "to solve problems with 100,000 unknowns in 2d. If you are "
        "solving problems with many more unknowns than that, in "
        "particular if you are in 3d, then you may be running out "
        "of memory and you will need to consider iterative "
        "solvers instead of the direct solver employed by "
        "UMFPACK."));

private:
  /**
   * The dimension of the range space, i.e., the number of rows of the matrix.
   */
  size_type n_rows;

  /**
   * The dimension of the domain space, i.e., the number of columns of the
   * matrix.
   */
  size_type n_cols;

  /**
   * The UMFPACK routines allocate objects in which they store information
   * about symbolic and numeric values of the decomposition. The actual data
   * type of these objects is opaque, and only passed around as void pointers.
   */
  void *symbolic_decomposition;
  void *numeric_decomposition;

  /**
   * Free all memory that hasn't been freed yet.
   */
  void
  clear();

  /**
   * Make sure that the arrays Ai and Ap are sorted in each row. UMFPACK wants
   * it this way. We need to have three versions of this function, one for the
   * usual SparseMatrix, one for the SparseMatrixEZ, and one for the
   * BlockSparseMatrix classes
   */
  template <typename number>
  void
  sort_arrays(const SparseMatrixEZ<number> &);

  template <typename number>
  void
  sort_arrays(const SparseMatrix<number> &);

  template <typename number>
  void
  sort_arrays(const BlockSparseMatrix<number> &);

  /**
   * The arrays in which we store the data for the solver. These are documented
   * in the descriptions of the umfpack_*_symbolic() and umfpack_*_numeric()
   * functions, but in short:
   * - `Ap` is the array saying which row starts where in `Ai`
   * - `Ai` is the array that stores the column indices of nonzero entries
   * - `Ax` is the array that stores the values of nonzero entries; if the
   *   matrix is complex-valued, then it stores the real parts
   * - `Az` is the array that stores the imaginary parts of nonzero entries,
   *   and is used only if the matrix is complex-valued.
   */
  std::vector<types::suitesparse_index> Ap;
  std::vector<types::suitesparse_index> Ai;
  std::vector<double>                   Ax;
  std::vector<double>                   Az;

  /**
   * Control and work arrays for the solver routines.
   */
  std::vector<double> control;
};



/**
 * This class provides an interface to the parallel sparse direct solver <a
 * href="https://mumps-solver.org">MUMPS</a>. MUMPS is direct method based on
 * a multifrontal approach, which performs a direct LU factorization. The
 * matrix coming in may have either symmetric or nonsymmetric sparsity
 * pattern.
 *
 * @note This class is useable if and only if a working installation of <a
 * href="https://mumps-solver.org">MUMPS</a> exists on your system and was
 * detected during configuration of <code>deal.II</code>.
 *
 * <h4>Instantiations</h4>
 *
 * There are instantiations of this class for SparseMatrix<double>,
 * SparseMatrix<float>, BlockSparseMatrix<double>, and
 * BlockSparseMatrix<float>. This class supports several vector types for use
 * with vmult() and Tvmult(), including Vector<double>, BlockVector<double>,
 * TrilinosWrappers::MPI::Vector, PETScWrappers::MPI::Vector,
 * PSCToolkitWrappers::Vector, and LinearAlgebra::distributed::Vector<double>.
 *
 * Distributed matrices of type TrilinosWrappers::SparseMatrix,
 * PETScWrappers::MPI::SparseMatrix, and PSCToolkitWrappers::SparseMatrix are
 * passed to MUMPS row by row from the processes that own them.
 *
 * @ingroup Solvers Preconditioners
 */
class SparseDirectMUMPS : public EnableObserverPointer
{
public:
  /**
   * Declare type for container size.
   */
  using size_type = types::global_dof_index;

  /**
   * The AdditionalData contains data for controlling the MUMPS execution.
   */
  struct AdditionalData
  {
    /**
     * Struct that contains the data for the Block Low-Rank approximation.
     */
    struct BlockLowRank
    {
      BlockLowRank(const bool   blr_ucfs          = false,
                   const double lowrank_threshold = 1e-8)
        : blr_ucfs(blr_ucfs)
        , lowrank_threshold(lowrank_threshold)
      {}


      /**
       * If true, the Block Low-Rank approximation is used with the UCFS
       * algorithm, an algorithm with higher compression than the standard one.
       */
      bool blr_ucfs;

      /**
       * Threshold for the low-rank truncation of the blocks.
       */
      double lowrank_threshold;
    };

    /**
     * Construct a new Additional Data object with the given parameters.
     */
    AdditionalData(const bool          output_details    = false,
                   const bool          error_statistics  = false,
                   const bool          symmetric         = false,
                   const bool          posdef            = false,
                   const bool          blr_factorization = false,
                   const BlockLowRank &blr               = BlockLowRank())
      : output_details(output_details)
      , error_statistics(error_statistics)
      , symmetric(symmetric)
      , posdef(posdef)
      , blr_factorization(blr_factorization)
      , blr(blr)
    {}

    /**
     * If true, the MUMPS solver will print out details of the execution.
     */
    bool output_details;

    /**
     * If true, the MUMPS solver will print out error statistics.
     */
    bool error_statistics;

    /**
     * Use symmetric factorization.
     *
     * This is only possible if the matrix is symmetric, but no checks are
     * performed to ensure that this is actually the case. The solver will
     * likely break or produce incorrect results if the matrix is not symmetric,
     * and this option is set to true.
     */
    bool symmetric;

    /**
     * Use the positive definite factorization.
     *
     * This is only possible if the matrix is symmetric and positive definite,
     * but no checks are performed to ensure that this is actually the case. The
     * solver will likely break or produce incorrect results if the matrix is
     * not symmetric and positive definite, and this option is set to true.
     */
    bool posdef;

    /**
     * Use the Block Low-Rank factorization.
     */
    bool blr_factorization;

    /**
     * Data for the Block Low-Rank approximation.
     */
    BlockLowRank blr;
  };

  /**
   * Constructor, takes an MPI_Comm which defaults to MPI_COMM_WORLD and an
   * <tt>AdditionalData</tt> to control MUMPS execution.
   */
  SparseDirectMUMPS(const AdditionalData &additional_data = AdditionalData(),
                    const MPI_Comm       &communicator    = MPI_COMM_WORLD);

  /**
   * Destructor
   */
  ~SparseDirectMUMPS();

  /**
   * Exception raised if the initialize() function is called more than once.
   */
  DeclException0(ExcInitializeAlreadyCalled);

  /**
   * This function hands the system's matrix <tt>matrix</tt> over to MUMPS
   * and computes its LU factorization with the options given in the
   * constructor's <tt>AdditionalData</tt>.
   *
   * The template argument @p Matrix can be one of the following types:
   * - SparseMatrix<double>: The matrix is handed over to MUMPS in centralized
   *   form, i.e., as a matrix stored on the process with rank zero of the
   *   communicator.
   * - TrilinosWrappers::SparseMatrix or PETScWrappers::MPI::SparseMatrix:
   *   The matrix is handed over to MUMPS in distributed form, i.e., every
   *   process provides the rows it locally owns.
   * - TrilinosWrappers::BlockSparseMatrix or
   *   PETScWrappers::MPI::BlockSparseMatrix: Block matrices whose blocks are
   *   distributed matrices as in the previous item. The blocks are handed over
   *   to MUMPS in distributed form, without first copying them into a single
   *   monolithic matrix. This is the same as calling
   *   initialize_from_individual_blocks() with pointers to all blocks of the
   *   block matrix. In this case, vmult() and Tvmult() must then be called
   *   with the corresponding block vector type, i.e.,
   *   TrilinosWrappers::MPI::BlockVector or PETScWrappers::MPI::BlockVector.
   */
  template <class Matrix>
  void
  initialize(const Matrix &matrix);

  /**
   * Initialize the MUMPS solver from individual block matrices. The blocks are
   * provided as a flat vector ordered row-major. In case of a 2 by 2 block
   * system, the vector must contain 4 pointers to individual sparse matrices,
   * stored as <tt>{A,B,C,D}</tt>. Like initialize(), this function hands the
   * matrix over to MUMPS and then computes its LU factorization with the
   * options given in the constructor's <tt>AdditionalData</tt>. Afterwards,
   * vmult() and Tvmult() must be called with block vectors whose blocks match
   * the block rows of the matrix.
   *
   * This is useful when the individual blocks have been assembled separately
   * rather than into a monolithic block matrix. The overall system must be
   * square, i.e. the sum of block row sizes must equal the sum of block column
   * sizes.
   *
   * @p MatrixBlockType is the type of the individual sparse matrices (e.g.
   * <tt>TrilinosWrappers::SparseMatrix</tt> or
   * <tt>PETScWrappers::MPI::SparseMatrix</tt>).
   *
   * Null pointers are allowed and are treated as zero blocks. The corresponding
   * block is simply skipped during copying information into MUMPS data
   * structures. The block dimensions are inferred from the non-null blocks in
   * the same row/column position.
   *
   * In the case of a 2 by 2 block Stokes system, the usage looks as follows:
   * @code
   * std::vector<const PETScWrappers::MPI::SparseMatrix *> blocks = {
   *   &system_matrix.block(0, 0),
   *   &system_matrix.block(0, 1),
   *   &system_matrix.block(1, 0),
   *   nullptr};
   * solver.initialize_from_individual_blocks(blocks, 2, 2);
   * @endcode
   */
  template <class MatrixBlockType>
  void
  initialize_from_individual_blocks(
    const std::vector<const MatrixBlockType *> &blocks,
    const unsigned int                          n_block_rows,
    const unsigned int                          n_block_cols);

  /**
   * Apply the inverse of the matrix to the input vector <tt>src</tt> and store
   * the solution in the output vector <tt>dst</tt>.
   */
  template <typename VectorType>
  void
  vmult(VectorType &dst, const VectorType &src) const;


  /**
   * Apply the inverse of the transposed matrix to the input vector <tt>src</tt>
   * and store the solution in the output vector <tt>dst</tt>.
   */
  template <typename VectorType>
  void
  Tvmult(VectorType &, const VectorType &src) const;

  /**
   * Return the ICNTL integer array from MUMPS.
   *
   * The ICNTL array contains integer control parameters for the MUMPS solver.
   * Its entries use the integer type of the MUMPS installation.
   * Keep in mind that MUMPS is a fortran library and the documentation refers
   * to indices into this array starting from one rather than from zero. To
   * select the correct index one can use a macro like this:
   *
   * `#define ICNTL(I) icntl[(I)-1]`
   *
   * The MUMPS documentation describes each parameter of the array. Be aware
   * that ownership of the array remains in the current class rather than with
   * the caller of this function.
   */
  types::mumps_index *
  get_icntl();

private:
#ifdef DEAL_II_WITH_MUMPS
  mutable DMUMPS_STRUC_C id;

#endif // DEAL_II_WITH_MUMPS

  /**
   * The actual values of the matrix.
   *
   * a[k] is the value of the matrix entry (i,j) if irn[k] == i and jcn[k] == j.
   */
  std::unique_ptr<double[]> a;

  /**
   * The right-hand side vector.
   */
  mutable std::vector<double> rhs;

  /**
   * Local to global index mapping for the right-hand side vector.
   */
  mutable std::vector<types::mumps_index> irhs_loc;

  /**
   * irn contains the row indices of the non-zero entries of the matrix.
   */
  std::unique_ptr<types::mumps_index[]> irn;

  /**
   * jcn contains the column indices of the non-zero entries of the matrix.
   */
  std::unique_ptr<types::mumps_index[]> jcn;

  /**
   * The number of rows of the matrix. The matrix is square.
   */
  types::global_dof_index n;

  /**
   * Number of non-zero entries in the matrix.
   */
  types::mumps_nnz nnz;

  /**
   * IndexSet storing the locally owned rows of the matrix.
   */
  IndexSet locally_owned_rows;

  /**
   * Integer pointer array exploited by MUMPS when the input matrix is in block
   * format (ICNTL(15)=1).
   * blkptr[iblk] gives the 1-based index of the first variable in block iblk.
   * The dimension of this vector is nblk+1, where nblk is the number of blocks
   * in the matrix.
   *
   * @note This variable is used only if the MUMPS option ICNTL(15) is set to
   * 1, which means that the matrix is stored in a user-provided block format.
   */
  std::vector<types::mumps_index> blkptr;

  /**
   * This function initializes a MUMPS instance and hands over the system's
   * matrix <tt>matrix</tt>. It does not start the analysis and factorization
   * of the matrix; this is done by the calling function initialize().
   */
  template <class Matrix>
  void
  initialize_matrix(const Matrix &matrix);

  /**
   * Like the previous function, but hand over a matrix given by individual
   * blocks stored in row-major order; see initialize_from_individual_blocks()
   * for a description of the arguments. Like the previous function, this
   * function does not start the analysis and factorization of the matrix;
   * this is done by the calling function initialize_from_individual_blocks().
   */
  template <class MatrixBlockType>
  void
  initialize_matrix(const std::vector<const MatrixBlockType *> &blocks,
                    const unsigned int                          n_block_rows,
                    const unsigned int                          n_block_cols);

  /**
   * Copy the computed solution into the solution vector.
   */
  void
  copy_solution(Vector<double> &vector) const;

  /**
   * Copy the right-hand side vector into the MUMPS instance.
   */
  void
  copy_rhs_to_mumps(const Vector<double> &rhs) const;

  /**
   * Struct that holds the additional data for the MUMPS solver.
   */
  AdditionalData additional_data;

  /**
   * MPI_Comm object for the MUMPS solver.
   */
  const MPI_Comm mpi_communicator;
};

DEAL_II_NAMESPACE_CLOSE

#endif // dealii_sparse_direct_h
