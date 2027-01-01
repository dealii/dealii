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

#ifndef dealii_linear_optimizer_h
#define dealii_linear_optimizer_h

#include <deal.II/base/config.h>

#include <deal.II/base/memory_consumption.h>
#include <deal.II/base/observer_pointer.h>
#include <deal.II/base/scope_exit.h>

#include <deal.II/lac/block_vector_base.h>
#include <deal.II/lac/linear_operator.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_minres.h>

#include <algorithm>
#include <cmath>
#include <functional>

DEAL_II_NAMESPACE_OPEN

namespace internal
{
  namespace LinearOptimizer
  {
    template <typename T>
    using has_local_range_t = decltype(std::declval<const T>().local_range());

    template <typename T>
    constexpr bool has_local_range =
      internal::is_supported_operation<has_local_range_t, T>;

    /**
     * A two-component vector used for the primal and equality-multiplier
     * increments in the equality-constrained solve.
     *
     * This class is used to implement the KKT system in a way that is
     * compatible with the generic MINRES solver. It provides the necessary
     * vector-space operations for the two-component vector, while keeping each
     * component opaque and avoiding assumptions about the internal structure of
     * the underlying vector type. In particular, it allows the use of any
     * vector type that satisfies the vector-memory requirements of the generic
     * MINRES implementation, including the corresponding
     * \c GrowingVectorMemory instantiation.
     *
     * The reason for keeping this as a solver-owned adapter rather than a \c
     * BlockVector whose block type is \c VectorType is that nesting block
     * vectors is possible, but a generic outer \c BlockVector can not deal with
     * blocks that are block vectors themselves.
     */
    template <typename VectorType>
    class VectorPair
    {
    public:
      using value_type = typename VectorType::value_type;
      using real_type  = typename VectorType::real_type;
      using size_type  = typename VectorType::size_type;

      VectorType first;
      VectorType second;

      /**
       * Reinitialize both components to have the same structure as the
       * corresponding components of @p other.
       */
      void
      reinit(const VectorPair &other, const bool omit_zeroing_entries = false)
      {
        first.reinit(other.first, omit_zeroing_entries);
        second.reinit(other.second, omit_zeroing_entries);
      }

      /**
       * Copy both components of @p other.
       */
      VectorPair &
      operator=(const VectorPair &other) = default;

      /**
       * Set both components to the given scalar value.
       */
      VectorPair &
      operator=(const value_type value)
      {
        first  = value;
        second = value;
        compress(VectorOperation::insert);
        return *this;
      }

      /**
       * Scale both components by a constant value.
       */
      VectorPair &
      operator*=(const value_type value)
      {
        first *= value;
        second *= value;
        compress(VectorOperation::insert);
        return *this;
      }

      /**
       * Scale both components by the inverse of the given value.
       */
      VectorPair &
      operator/=(const value_type value)
      {
        first /= value;
        second /= value;
        compress(VectorOperation::insert);
        return *this;
      }

      /**
       * Add the corresponding components of @p other to this pair.
       */
      VectorPair &
      operator+=(const VectorPair &other)
      {
        first += other.first;
        second += other.second;
        compress(VectorOperation::add);
        return *this;
      }

      /**
       * Subtract the corresponding components of @p other from this pair.
       */
      VectorPair &
      operator-=(const VectorPair &other)
      {
        first -= other.first;
        second -= other.second;
        compress(VectorOperation::add);
        return *this;
      }

      /**
       * Assignment <tt>*this = a*other</tt>.
       */
      void
      equ(const value_type value, const VectorPair &other)
      {
        first.equ(value, other.first);
        second.equ(value, other.second);
        compress(VectorOperation::insert);
      }

      /**
       * Scaling and simple addition, i.e.
       * <tt>*this = a*(*this)+b*other</tt>.
       */
      void
      sadd(const value_type a, const value_type b, const VectorPair &other)
      {
        first.sadd(a, b, other.first);
        second.sadd(a, b, other.second);
        compress(VectorOperation::insert);
      }

      /**
       * Add a scalar value to both components.
       */
      void
      add(const value_type value)
      {
        first.add(value);
        second.add(value);
        compress(VectorOperation::add);
      }

      /**
       * Add a multiple of the corresponding components of @p other.
       */
      void
      add(const value_type value, const VectorPair &other)
      {
        first.add(value, other.first);
        second.add(value, other.second);
        compress(VectorOperation::add);
      }

      /**
       * Add linear combinations of two pairs component-wise.
       */
      void
      add(const value_type  a,
          const VectorPair &u,
          const value_type  b,
          const VectorPair &v)
      {
        first.add(a, u.first, b, v.first);
        second.add(a, u.second, b, v.second);
        compress(VectorOperation::add);
      }

      /**
       * Perform a pair addition followed by the scalar product with @p v.
       *
       * This is equivalent to calling <tt>add(value,u)</tt> and then
       * computing <tt>*this * v</tt>.
       */
      value_type
      add_and_dot(const value_type  value,
                  const VectorPair &u,
                  const VectorPair &v)
      {
        first.add(value, u.first);
        second.add(value, u.second);
        compress(VectorOperation::add);
        return (*this) * v;
      }

      /**
       * Scale each component by the corresponding component of @p other.
       */
      void
      scale(const VectorPair &other)
      {
        first.scale(other.first);
        second.scale(other.second);
        compress(VectorOperation::insert);
      }

      /**
       * Return the scalar product of the two pairs, including both
       * components.
       */
      value_type
      operator*(const VectorPair &other) const
      {
        return first * other.first + second * other.second;
      }

      /**
       * Return the $l_1$-norm of both components combined.
       */
      real_type
      l1_norm() const
      {
        return first.l1_norm() + second.l1_norm();
      }

      /**
       * Return the $l_2$-norm of both components combined.
       */
      real_type
      l2_norm() const
      {
        return std::sqrt((*this) * (*this));
      }

      /**
       * Return the maximum of the $l_\infty$-norms of both components.
       */
      real_type
      linfty_norm() const
      {
        return std::max(first.linfty_norm(), second.linfty_norm());
      }

      /**
       * Return the average of the mean values of the two components.
       */
      value_type
      mean_value() const
      {
        return (first.mean_value() + second.mean_value()) / 2.;
      }

      /**
       * Return the total number of entries in both components.
       */
      size_type
      size() const
      {
        return first.size() + second.size();
      }

      /**
       * Return the memory used by both components.
       */
      std::size_t
      memory_consumption() const
      {
        return MemoryConsumption::memory_consumption(first) +
               MemoryConsumption::memory_consumption(second);
      }

      /**
       * Return whether both components contain only zero entries.
       */
      bool
      all_zero() const
      {
        return first.all_zero() && second.all_zero();
      }

      /**
       * Return the MPI communicator of the first component.
       */
      MPI_Comm
      get_mpi_communicator() const
      {
        return first.get_mpi_communicator();
      }

      /**
       * Complete pending operations on both components.
       */
      void
      compress(const VectorOperation::values operation)
      {
        first.compress(operation);
        second.compress(operation);
      }
    };

    template <typename VectorType>
    void
    swap(VectorPair<VectorType> &u, VectorPair<VectorType> &v) noexcept
    {
      using std::swap;
      swap(u.first, v.first);
      swap(u.second, v.second);
    }



    /**
     * Add @p factor times the transpose matrix-vector product to @p dst.
     *
     * In mathematical notation, this performs
     * $dst \mathrel{+}= \text{factor}\,A^T src$.
     *
     * The caller is responsible for assembling both vectors before calling
     * this function.
     */
    template <typename MatrixType, typename VectorType>
    void
    add_transpose(const MatrixType &matrix,
                  VectorType       &dst,
                  const VectorType &src,
                  const double      factor = 1.)
    {
      if (factor == 1.)
        matrix.Tvmult_add(dst, src);
      else
        {
          VectorType scaled_src = src;
          scaled_src *= factor;
          scaled_src.compress(VectorOperation::insert);
          matrix.Tvmult_add(dst, scaled_src);
        }
      dst.compress(VectorOperation::insert);
    }



    /**
     * Compute the elementwise quotient $dst_i = numerator_i/denominator_i$.
     *
     * For non-block vectors, indexed access is restricted to the locally
     * owned range when the vector type provides one.
     */
    template <typename VectorType>
    void
    inverse_scale(VectorType       &dst,
                  const VectorType &numerator,
                  const VectorType &denominator)
    {
      if constexpr (internal::is_block_vector<VectorType>)
        for (unsigned int block = 0; block < dst.n_blocks(); ++block)
          inverse_scale(dst.block(block),
                        numerator.block(block),
                        denominator.block(block));
      else if constexpr (has_local_range<VectorType>)
        {
          const auto range = dst.local_range();
          for (auto i = range.first; i < range.second; ++i)
            dst(i) = numerator(i) / denominator(i);
        }
      else
        for (unsigned int i = 0; i < dst.size(); ++i)
          dst(i) = numerator(i) / denominator(i);
      dst.compress(VectorOperation::insert);
    }



    /**
     * Compute the elementwise expression
     * $dst_i = (addend_i + factor_i\,vector_i)/denominator_i$.
     *
     * For non-block vectors, indexed access is restricted to the locally
     * owned range when the vector type provides one.
     */
    template <typename VectorType>
    void
    inverse_scale_add_product(VectorType       &dst,
                              const VectorType &addend,
                              const VectorType &factor,
                              const VectorType &vector,
                              const VectorType &denominator)
    {
      if constexpr (internal::is_block_vector<VectorType>)
        for (unsigned int block = 0; block < dst.n_blocks(); ++block)
          inverse_scale_add_product(dst.block(block),
                                    addend.block(block),
                                    factor.block(block),
                                    vector.block(block),
                                    denominator.block(block));
      else if constexpr (has_local_range<VectorType>)
        {
          const auto range = dst.local_range();
          for (auto i = range.first; i < range.second; ++i)
            dst(i) = (addend(i) + factor(i) * vector(i)) / denominator(i);
        }
      else
        for (unsigned int i = 0; i < dst.size(); ++i)
          dst(i) = (addend(i) + factor(i) * vector(i)) / denominator(i);
      dst.compress(VectorOperation::insert);
    }



    /**
     * Compute the largest step length that keeps a positive vector strictly
     * positive after applying a direction.
     *
     * The returned value includes the fraction-to-boundary factor. For
     * distributed vectors, the local restriction is reduced over the vector's
     * MPI communicator.
     */
    template <typename VectorType>
    double
    fraction_to_boundary(const VectorType &positive,
                         const VectorType &direction,
                         const double      fraction)
    {
      if constexpr (internal::is_block_vector<VectorType>)
        {
          double alpha = 1.;
          for (unsigned int block = 0; block < positive.n_blocks(); ++block)
            alpha = std::min(alpha,
                             fraction_to_boundary(positive.block(block),
                                                  direction.block(block),
                                                  fraction));
          return alpha;
        }
      else
        {
          double max_ratio = 0.;
          if constexpr (has_local_range<VectorType>)
            {
              const auto range = positive.local_range();
              for (auto i = range.first; i < range.second; ++i)
                if (direction(i) < 0.)
                  max_ratio = std::max(max_ratio, -direction(i) / positive(i));
            }
          else
            for (unsigned int i = 0; i < positive.size(); ++i)
              if (direction(i) < 0.)
                max_ratio = std::max(max_ratio, -direction(i) / positive(i));

          max_ratio =
            Utilities::MPI::max(max_ratio, positive.get_mpi_communicator());

          return max_ratio > 0. ? std::min(1., fraction / max_ratio) : 1.;
        }
    }



    /**
     * Matrix-free application of the reduced Hessian
     * $H=A_i^T\operatorname{diag}(d)A_i$.
     *
     * Here, @p inequality_matrix is the inequality constraint matrix
     * $A_i$, and @p d is the current diagonal scaling $S^{-1}Z$. The source
     * vector passed to `vmult()` must already be compressed.
     */
    template <typename VectorType, typename MatrixType>
    class Hessian
    {
    public:
      Hessian(const MatrixType &inequality_matrix, const VectorType &d)
        : inequality_matrix(inequality_matrix)
        , d(d)
      {
        temp.reinit(d);
      }

      void
      vmult(VectorType &dst, const VectorType &src) const
      {
        inequality_matrix.vmult(temp, src);
        temp.scale(d);
        temp.compress(VectorOperation::insert);
        inequality_matrix.Tvmult(dst, temp);
      }

    private:
      const MatrixType  &inequality_matrix;
      const VectorType  &d;
      mutable VectorType temp;
    };



    /**
     * Matrix-free representation of the equality-constrained KKT matrix
     *
     * $
     * \begin{bmatrix}
     * H & -A_e^T \\
     * -A_e & 0
     * \end{bmatrix},
     * $
     *
     * where $H$ is the reduced Hessian and $A_e$ is the equality constraint
     * matrix. The sign of the second block row makes the matrix symmetric so
     * that it can be solved with MINRES.
     */
    template <typename VectorType, typename MatrixType>
    class KKTBlockMatrix
    {
    public:
      using Pair = VectorPair<VectorType>;

      KKTBlockMatrix(const Hessian<VectorType, MatrixType> &H,
                     const MatrixType                      &equality_matrix,
                     const VectorType                      &vector)
        : H(H)
        , equality_matrix(equality_matrix)
      {
        temp.reinit(vector);
      }

      /**
       * Apply the KKT matrix to a pair containing $\Delta x$ and $\Delta y$.
       * The destination pair must already be correctly sized.
       */
      void
      vmult(Pair &dst, const Pair &src) const
      {
        H.vmult(dst.first, src.first);
        equality_matrix.Tvmult(temp, src.second);
        dst.first -= temp;
        equality_matrix.vmult(dst.second, src.first);
        dst.second *= -1.;
      }

    private:
      const Hessian<VectorType, MatrixType> &H;
      const MatrixType                      &equality_matrix;
      mutable VectorType                     temp;
    };



    /**
     * Block preconditioner for the equality-constrained KKT system.
     *
     * For a primal preconditioner $M$ approximating the reduced Hessian, this
     * applies the block diagonal operator
     *
     * $
     * \begin{bmatrix}
     * M^{-1} & 0 \\
     * 0 & I
     * \end{bmatrix}.
     * $
     */
    template <typename VectorType, typename PreconditionerType>
    class KKTBlockPreconditioner
    {
    public:
      using Pair = VectorPair<VectorType>;

      KKTBlockPreconditioner(const PreconditionerType &primal)
        : primal(primal)
      {}

      /**
       * Apply the block preconditioner to a pair containing primal and
       * equality-multiplier components.
       */
      void
      vmult(Pair &dst, const Pair &src) const
      {
        primal.vmult(dst.first, src.first);
        dst.second = src.second;
      }

    private:
      const PreconditionerType &primal;
    };
  } // namespace LinearOptimizer
} // namespace internal



/**
 * This class implements a primal-dual interior-point solver for linear programs
 * @f{align*}{
 * \min_x \quad &c^Tx,\\ A_e x&=b_e,\\ A_i x&\geq b_i.
 * @f}
 * where inequalities are required (because otherwise the solution is
 * trivial) and equalities are optional. The solver uses a Newton method to
 * drive the primal and dual residuals to zero while maintaining strictly
 * positive slack and inequality-multiplier vectors. Internally, the solver
 * converts the inequality constraints to equalities with slack variables to
 * the form
 * @f{align*}{
 * \min_{x,s} \quad &c^Tx,\\ A_e x&=b_e,\\ A_i x - s&= b_i \\ s&\ge 0.
 * @f}
 * The equality and inequality Lagrange multipliers are denoted by $y$ and $z$,
 * respectively.
 *
 * The matrices and vectors are deliberately not restricted to one of the
 * deal.II vector implementations. They only need to provide the operations
 * required by the iterative solvers and indexed access to vector entries.
 * In particular, the number of inequalities need not equal the number of
 * variables (i.e., none of the matrices need to be square or even invertible),
 * and the matrices are not copied by the solver. The design in particular
 * allows matrix types that do not store their entries explicitly, such as
 * matrix-free operators. It is this feature that makes this class able to
 * work on very large problems, whereas the related
 * PETScWrappers::LinearOptimizer needs to have the matrices available
 * entry-by-entry and, moreover, builds even larger matrices by copying these
 * entries.
 *
 * The argument @p solution is both the initial primal point and the output
 * primal solution. It need not initially satisfy the constraints. The
 * optional initial values @p initial_y, @p initial_s, and @p initial_z can be
 * used when a better starting point is available. Omitted slack and
 * multiplier values are initialized to positive constants: the slack scale
 * is based on the average absolute values of $b_i$ and $A_i x$, while the
 * inequality multipliers are initialized to one. Supplied slack and
 * multiplier values must be strictly positive.
 *
 * A key component of the solver is the preconditioner for the reduced Hessian.
 * As part of the primal-dual iteration, one needs to solve linear systems of
 * the form $H\Delta x = r$ with $H=A_i^T D A_i$, where $D=S^{-1}Z$ is the
 * current diagonal scaling. (Here, following the convention in the interior
 * point solver community, $S$ is the diagonal matrix that has the entries of
 * the slack variables $s$ on the diagonal; $Z$ is the matrix that has the
 * Lagrange multipliers $z$ on the diagonal. Because both of these matrices are
 * diagonal, so is $D$. In practice, however, the matrix is represented via a
 * vector that contains the diagonal entries.) The solver does not form $H$
 * explicitly, but instead applies it as a matrix-free operator. The user must
 * supply a factory that constructs a preconditioner for $H$ given the current
 * diagonal scaling $D$. In other words, the "factory" one has to provide to the
 * solve() function is a function object that receives the diagonal matrix $D$
 * (in the form of a vector that holds the diagonal entries) and needs to return
 * a LinearOperator object $M$ that will be used to precondition $H$, i.e.,
 * $M$ needs to represent an action that approximates $H^{-1}$. The
 * preconditioner must be symmetric and positive definite. The preconditioner
 * factory receives the current diagonal scaling $D=S^{-1}Z$ once per
 * primal-dual iteration. A preconditioner based only on an unweighted
 * approximation to $A_i^T A_i$ may become ineffective when the entries of $D$
 * vary widely, as is typically the case in primal-dual iterations.
 *
 * <h3>Initialization</h3>
 *
 * The supplied primal point $x$ is used without modification as the initial
 * point, even if it is infeasible. If no equality multiplier is supplied,
 * $y$ is initialized to zero. If no initial value for the inequality slack $s$
 * is supplied, the solver computes
 * $
 * \tau=\max\left(
 *   \frac{\lVert b_i\rVert_1}{m_i},
 *   \frac{\lVert A_i x\rVert_1}{m_i},
 *   10^{-12}
 * \right)
 * $
 * and sets every slack entry to $\tau$. (Here, $m_i$ is the number of
 * inequality constraints, i.e., the number of rows in $A_i$.) If no initial
 * value for the inequality multiplier $z$ is supplied, every entry of $z$ is
 * set to one. This initialization generates positive $s$ and $z$ without
 * requiring an initially feasible primal point. It is a global scaling
 * heuristic rather than row equilibration; applications with strongly varying
 * row scales may benefit from supplying their own initial values.
 *
 * <h3>Primal-dual residuals and stopping criterion</h3>
 *
 * At each outer iteration, the solver forms
 * @f{align*}{
 * r_d &= c-A_e^T y-A_i^T z,\\
 * r_e &= A_e x-b_e,\\
 * r_i &= A_i x-b_i-s,\\
 * r_c &= Sz,
 * @f}
 * where $S=\operatorname{diag}(s)$ and $Z=\operatorname{diag}(z)$. The
 * stopping measure is the largest of the four residual $l_2$ norms; the
 * equality residual is zero when equality constraints are absent.
 *
 * <h3>Newton systems</h3>
 *
 * Eliminating the slack and multiplier increments gives
 * $
 * H=A_i^T D A_i,\qquad D=S^{-1}Z,
 * $
 * and, without equality constraints,
 * $
 * H\mathop{\Delta x}
 * =
 * -r_d-A_i^T\left(S^{-1}r_c+D r_i\right).
 * $
 * With equality constraints, the solver instead uses
 * $
 * \begin{bmatrix}
 * H & -A_e^T\\
 * -A_e & 0
 * \end{bmatrix}
 * \begin{bmatrix}\Delta x\\\Delta y\end{bmatrix}
 * =
 * \begin{bmatrix}
 * -r_d-A_i^T(S^{-1}r_c+D r_i)\\
 * -r_e
 * \end{bmatrix}.
 * $
 * The sign change in the second block row makes the KKT operator symmetric
 * indefinite, which is required by MINRES.
 *
 * <h3>Step length and positivity</h3>
 *
 * Once $\Delta x$ and, when applicable, $\Delta y$ have been computed, the
 * slack and multiplier directions are
 * $
 * \Delta s=A_i\Delta x+r_i,\qquad
 * \Delta z=-S^{-1}(r_c+Z\Delta s).
 * $
 * The solver chooses a common step length $\alpha$ so that
 * $s+\alpha\Delta s>0$ and $z+\alpha\Delta z>0$. For every negative
 * component of a direction, the corresponding positivity limit is reduced
 * by `AdditionalData::fraction_to_boundary`; the most restrictive limit
 * across both vectors is used. The updates to $x$, $y$, $s$, and $z$ then
 * use this same step length.
 *
 * The solver stops when the largest of the $l_2$ norms of the dual,
 * equality, inequality, and complementarity residuals is below
 * `AdditionalData::tolerance`. If
 * `AdditionalData::maximum_iterations` is reached first, the solver throws
 * `SolverControl::NoConvergence`. The
 * `AdditionalData::fraction_to_boundary` parameter controls how closely
 * updates may approach the positivity boundary.
 *
 * <h3>Implementation details</h3>
 *
 * In each primal-dual step, one has to solve a linear system for $\Delta x,
 * \Delta y, \Delta s$, and $\Delta z$. The structure of the problem allows
 * the block elimination of $\Delta s$ and $\Delta z$. If there are no
 * equality constraints, one ends up with a linear problem with only
 * the (matrix-free) weighted operator
 * $H=A_i^T D A_i$, which is a symmetric and positive definite operator
 * that can be solved with a preconditioned CG iteration for which
 * the factory function mentioned above needs to provide a preconditioner.
 * Applying the operator $H$ requires one multiplication by
 * $A_i$, one componentwise multiplication by $D$, and one multiplication by
 * $A_i^T$; $H$ is never formed explicitly.
 *
 * With equality constraints, however, one is left with a $2\times 2$ symmetric
 * linear system whose matrix is the KKT operator
 * $
 * \begin{bmatrix}
 * H & -A_e^T\\
 * -A_e & 0
 * \end{bmatrix}.
 * $
 * The implementation solves the linear problem with MINRES. The same
 * user-supplied preconditioner for $H$ is used for the primal block of the KKT
 * preconditioner; no separate equality-space preconditioner is required.
 *
 * In either case, the linear system resembles the normal equation of a least
 * squares problem related to the matrix $A_i$. (The equality constraints, if
 * present, would be imposed in addition to the minimization.)
 * The normal-equation operator may square condition numbers, and redundant
 * or nearly dependent constraints can make the reduced or KKT systems
 * singular or poorly conditioned. The solver does not perform presolve, row
 * scaling, rank handling, infeasibility certification, or unboundedness
 * certification. Operators and vector types that require ghost-value
 * updates must arrange those updates themselves, and the forward and
 * transpose matrix actions must be consistent with the inner products used
 * by the Krylov solver.
 *
 * <h3>Examples</h3>
 *
 * <h4>Inequality constraints only</h4>
 *
 * The following example solves
 * @f{align*}{
 * \min\quad &c^T x,\\
 * \text{subject to}\quad &A_i x\geq b_i.
 * @f}
 * The identity preconditioner is used by the overload of solve() without an
 * explicit preconditioner factory.
 *
 * @code
 * using VectorType = Vector<double>;
 * using MatrixType = SparseMatrix<double>;
 *
 * VectorType solution;             // Initialize to an initial primal point.
 * VectorType objective;            // Initialize to c.
 * MatrixType inequality_matrix;    // Initialize to A_i.
 * VectorType inequality_rhs;       // Initialize to b_i.
 *
 * LinearOptimizer<VectorType> optimizer;
 * optimizer.solve(solution,
 *                 objective,
 *                 inequality_matrix,
 *                 inequality_rhs);
 * @endcode
 *
 * The same overload can be used with PETSc or another supported vector and
 * matrix type. For a nontrivial preconditioner, pass a
 * `PreconditionerFactory` as the fifth argument.
 *
 * <h4>Equality and inequality constraints</h4>
 *
 * The following solves
 * @f{align*}{
 * \min\quad &c^T x,\\
 * \text{subject to}\quad &A_e x=b_e,\\
 *                       &A_i x\geq b_i.
 * @f}
 * Here an identity preconditioner factory is shown explicitly; an application
 * would normally construct an approximation to the current
 * $A_i^T D A_i$ operator from the diagonal passed to the factory.
 *
 * @code
 * using VectorType = Vector<double>;
 * using MatrixType = SparseMatrix<double>;
 *
 * VectorType solution;             // Initialize to an initial primal point.
 * VectorType objective;            // Initialize to c.
 * MatrixType equality_matrix;      // Initialize to A_e.
 * VectorType equality_rhs;         // Initialize to b_e.
 * MatrixType inequality_matrix;    // Initialize to A_i.
 * VectorType inequality_rhs;       // Initialize to b_i.
 *
 * const LinearOptimizer<VectorType>::PreconditionerFactory
 *   preconditioner_factory = [](const VectorType &) {
 *     LinearOperator<VectorType> op;
 *     op.vmult = [](VectorType       &dst,
 *                   const VectorType &src) { dst = src; };
 *     return op;
 *   };
 *
 * LinearOptimizer<VectorType> optimizer;
 * optimizer.solve(solution,
 *                 objective,
 *                 inequality_matrix,
 *                 inequality_rhs,
 *                 preconditioner_factory,
 *                 &equality_matrix,
 *                 &equality_rhs);
 * @endcode
 *
 * The equality matrix and right-hand side must either both be supplied or
 * both be omitted. Optional initial values for the equality multiplier,
 * inequality slack, and inequality multiplier can be appended after the
 * equality arguments when application-provided values are available.
 */
template <typename VectorType>
class LinearOptimizer
{
public:
  /**
   * A factory that constructs an approximation to the reduced Hessian
   * preconditioner for the current diagonal scaling
   * $D=S^{-1}Z$.
   *
   * @note This is a @ref GlossUserProvidedCallBack "user provided callback".
   * Exceptions thrown by the factory are propagated to the caller of
   * `solve()`.
   */
  using PreconditionerFactory =
    std::function<LinearOperator<VectorType>(const VectorType &)>;

  struct AdditionalData
  {
    /**
     * The maximum number of primal-dual iterations.
     */
    unsigned int maximum_iterations = 200;

    /**
     * Stop when the maximum of the residual norms is below this value.
     */
    double tolerance = 1e-8;

    /**
     * The fraction of the maximum feasible step to take while maintaining
     * strictly positive slacks and inequality multipliers.
     */
    double fraction_to_boundary = 0.99;
  };

  /**
   * Construct the optimizer with the given iteration and convergence
   * parameters.
   */
  explicit LinearOptimizer(const AdditionalData &data = AdditionalData())
    : data(data)
  {}

  /**
   * Solve the linear program
   * @f{align*}{
   * \min_x \quad &c^Tx,\\ A_e x&=b_e,\\ A_i x&\geq b_i.
   * @f}
   *
   * @param solution
   *   In/out primal vector. Its initial value is used as the primal starting
   *   point and it contains the computed solution on return.
   * @param objective
   *   The objective vector $c$.
   * @param preconditioner_factory
   *   Factory for the reduced-Hessian preconditioner. It is called once per
   *   outer iteration with the current vector $D=S^{-1}Z$.
   * @param equality_matrix
   *   Optional matrix $A_e$ for equality constraints.
   * @param equality_rhs
   *   Optional right-hand side $b_e$ for equality constraints.
   * @param inequality_matrix
   *   Matrix $A_i$ for the mandatory inequalities.
   * @param inequality_rhs
   *   Right-hand side $b_i$ for the mandatory inequalities.
   * @param initial_y
   *   Optional pointer to an initial equality multiplier.
   * @param initial_s
   *   Optional pointer to an initial inequality slack.
   * @param initial_z
   *   Optional pointer to an initial inequality multiplier.
   *
   * Equality matrix and right-hand side arguments must be supplied together.
   *
   * @return
   *   The number of completed primal-dual iterations.
   */
  template <typename MatrixType>
  unsigned int
  solve(VectorType                             &solution,
        const VectorType                       &objective,
        const MatrixType                       &inequality_matrix,
        const VectorType                       &inequality_rhs,
        const PreconditionerFactory            &preconditioner_factory,
        const ObserverPointer<const MatrixType> equality_matrix = nullptr,
        const ObserverPointer<const VectorType> equality_rhs    = nullptr,
        const ObserverPointer<VectorType>       initial_y       = nullptr,
        const ObserverPointer<VectorType>       initial_s       = nullptr,
        const ObserverPointer<VectorType>       initial_z       = nullptr);

  /**
   * Solve the linear program using the identity reduced-Hessian
   * preconditioner. In other word, this function uses the
   * identity matrix $M=I$ as the preconditioner for $A^T D A$.
   *
   * See the other overload for the problem definition and
   * argument descriptions.
   */
  template <typename MatrixType>
  unsigned int
  solve(VectorType                             &solution,
        const VectorType                       &objective,
        const MatrixType                       &inequality_matrix,
        const VectorType                       &inequality_rhs,
        const ObserverPointer<const MatrixType> equality_matrix = nullptr,
        const ObserverPointer<const VectorType> equality_rhs    = nullptr,
        const ObserverPointer<VectorType>       initial_y       = nullptr,
        const ObserverPointer<VectorType>       initial_s       = nullptr,
        const ObserverPointer<VectorType>       initial_z       = nullptr);

private:
  AdditionalData data;
};



template <typename VectorType>
template <typename MatrixType>
unsigned int
LinearOptimizer<VectorType>::solve(
  VectorType                             &solution,
  const VectorType                       &objective,
  const MatrixType                       &inequality_matrix,
  const VectorType                       &inequality_rhs,
  const ObserverPointer<const MatrixType> equality_matrix,
  const ObserverPointer<const VectorType> equality_rhs,
  const ObserverPointer<VectorType>       initial_y,
  const ObserverPointer<VectorType>       initial_s,
  const ObserverPointer<VectorType>       initial_z)
{
  const PreconditionerFactory identity = [](const VectorType &) {
    LinearOperator<VectorType> op;
    op.vmult = [](VectorType &dst, const VectorType &src) { dst = src; };
    return op;
  };
  return solve(solution,
               objective,
               inequality_matrix,
               inequality_rhs,
               identity,
               equality_matrix,
               equality_rhs,
               initial_y,
               initial_s,
               initial_z);
}



template <typename VectorType>
template <typename MatrixType>
unsigned int
LinearOptimizer<VectorType>::solve(
  VectorType                             &solution,
  const VectorType                       &objective,
  const MatrixType                       &inequality_matrix,
  const VectorType                       &inequality_rhs,
  const PreconditionerFactory            &preconditioner_factory,
  const ObserverPointer<const MatrixType> equality_matrix,
  const ObserverPointer<const VectorType> equality_rhs,
  const ObserverPointer<VectorType>       initial_y,
  const ObserverPointer<VectorType>       initial_s,
  const ObserverPointer<VectorType>       initial_z)
{
  Assert(data.fraction_to_boundary > 0. && data.fraction_to_boundary < 1.,
         ExcMessage("The fraction to the boundary must be between zero and "
                    "one."));

  // The equality operator and right-hand side are optional, but must be
  // supplied together.
  Assert((equality_matrix == nullptr) == (equality_rhs == nullptr),
         ExcMessage("Equality matrix and right hand side must be paired."));

  // Linear programs without inequality constraints are not interesting, so
  // require at least one inequality constraint.
  Assert(inequality_rhs.size() > 0,
         ExcMessage("At least one inequality constraint is required."));

  // Verify the dimensions of the input vectors and matrices.
  AssertDimension(objective.size(), solution.size());
  AssertDimension(inequality_matrix.m(), inequality_rhs.size());
  AssertDimension(inequality_matrix.n(), solution.size());
  if (equality_matrix != nullptr)
    {
      AssertDimension(equality_matrix->m(), equality_rhs->size());
      AssertDimension(equality_matrix->n(), solution.size());
    }
  if (initial_y != nullptr)
    {
      Assert(equality_rhs != nullptr,
             ExcMessage("An initial equality multiplier requires equality "
                        "constraints."));
      AssertDimension(initial_y->size(), equality_rhs->size());
    }
  if (initial_s != nullptr)
    AssertDimension(initial_s->size(), inequality_rhs.size());
  if (initial_z != nullptr)
    AssertDimension(initial_z->size(), inequality_rhs.size());

  // ------------- now for the actual algorithm -------------

  solution.compress(VectorOperation::insert);

  VectorType s, z;
  {
    // Initialize the inequality slack to a positive, data-dependent
    // constant. The scale prevents very small initial slacks when the
    // problem data are large or the initial point is infeasible:
    //
    //   tau = max(avg(|b_i|), avg(|(A_i x)_i|), 1e-12),
    //   s_i = tau.
    VectorType ax;
    ax.reinit(inequality_rhs);
    inequality_matrix.vmult(ax, solution);

    const double average_abs_rhs =
      inequality_rhs.l1_norm() / inequality_rhs.size();
    const double average_abs_ax = ax.l1_norm() / ax.size();

    const double scale = std::max({1e-12, average_abs_rhs, average_abs_ax});

    s.reinit(inequality_rhs);
    if (initial_s != nullptr)
      s = *initial_s;
    else
      s = scale;
    s.compress(VectorOperation::insert);

    z.reinit(s);
    if (initial_z != nullptr)
      z = *initial_z;
    else
      z = 1.;
    z.compress(VectorOperation::insert);
  }

  VectorType y;
  if (equality_matrix != nullptr)
    {
      y.reinit(*equality_rhs);
      y = 0.;
      if (initial_y != nullptr)
        y = *initial_y;
      y.compress(VectorOperation::insert);
    }


  // ------------------ begin the primal-dual iterations ------------------

  const double eps           = data.tolerance;
  double       last_residual = 0.;

  // First allocate vectors that will store the primal-dual residuals:
  VectorType rd;
  rd.reinit(objective);
  VectorType rp;
  if (equality_matrix != nullptr)
    rp.reinit(*equality_rhs);
  VectorType ri, rc;
  ri.reinit(inequality_rhs);
  rc.reinit(inequality_rhs);
  VectorType scaling;
  scaling.reinit(s);

  // Allocate vectors for the primal-dual increments and the KKT system.
  VectorType t, rhs, dx, dy, ds, dz;
  t.reinit(inequality_rhs);
  rhs.reinit(solution);
  dx.reinit(solution);
  ds.reinit(inequality_rhs);
  dz.reinit(inequality_rhs);
  if (equality_matrix != nullptr)
    dy.reinit(*equality_rhs);

  // Allocate vectors and a vector pool for the MINRES system.
  using Pair = internal::LinearOptimizer::VectorPair<VectorType>;
  Pair                      kkt_rhs, kkt_solution;
  GrowingVectorMemory<Pair> kkt_memory;
  ScopeExit                 release_kkt_memory(
    [&]() { GrowingVectorMemory<Pair>::release_unused_memory(); });
  if (equality_matrix != nullptr)
    {
      kkt_rhs.first.reinit(solution);
      kkt_rhs.second.reinit(*equality_rhs);
      kkt_solution.reinit(kkt_rhs);
    }

  // Run the primal-dual iterations until convergence or until the maximum
  // number of iterations is reached:
  for (unsigned int iteration = 0; iteration < data.maximum_iterations;
       ++iteration)
    {
      // Form the primal-dual residuals
      //
      //   r_d = c-A_e^T y-A_i^T z,
      //   r_p = A_e x-b_e,
      //   r_i = A_i x-b_i-s,
      //   r_c = S z.
      rd = objective;
      rd.compress(VectorOperation::insert);
      if (equality_matrix != nullptr)
        internal::LinearOptimizer::add_transpose(*equality_matrix, rd, y, -1.);
      internal::LinearOptimizer::add_transpose(inequality_matrix, rd, z, -1.);
      rd.compress(VectorOperation::insert);

      if (equality_matrix != nullptr)
        {
          equality_matrix->vmult(rp, solution);
          rp -= *equality_rhs;
          rp.compress(VectorOperation::insert);
        }

      inequality_matrix.vmult(ri, solution);
      ri -= inequality_rhs;
      ri -= s;
      ri.compress(VectorOperation::insert);

      rc = s;
      rc.scale(z);
      rc.compress(VectorOperation::insert);

      // Compute the maximum of the residual norms and check for convergence.
      const double dual_residual = rd.l2_norm();
      const double equality_residual =
        (equality_matrix != nullptr ? rp.l2_norm() : 0.);
      const double inequality_residual      = ri.l2_norm();
      const double complementarity_residual = rc.l2_norm();
      last_residual = std::max({dual_residual,
                                equality_residual,
                                inequality_residual,
                                complementarity_residual});
      if (last_residual < eps)
        return iteration;

      internal::LinearOptimizer::inverse_scale(scaling, z, s);

      // Let user code construct the reduced-Hessian preconditioner
      // for the current scaling:
      const auto preconditioner = preconditioner_factory(scaling);

      // Eliminating the inequality slack and multiplier increments gives
      // the reduced Hessian
      //
      //   H = A_i^T D A_i,  D = S^{-1} Z.
      //
      // The operator below applies H without forming a matrix.
      const internal::LinearOptimizer::Hessian<VectorType, MatrixType> H(
        inequality_matrix, scaling);

      internal::LinearOptimizer::inverse_scale_add_product(t, rc, z, ri, s);

      rhs = rd;
      inequality_matrix.Tvmult_add(rhs, t);
      rhs *= -1.;
      rhs.compress(VectorOperation::insert);

      dx = 0.;

      if (equality_matrix == nullptr)
        {
          // The reduced linear system for the primal update in the case
          // of no equality constraints is
          //
          //   $A_i^T D A_i \Delta x =
          //     -r_d-A_i^T(S^{-1}r_c+D r_i)$.
          //
          SolverControl control(200, std::max(1e-12, 1e-2 * rhs.l2_norm()));
          SolverCG<VectorType> cg(control);
          cg.solve(H, dx, rhs, preconditioner);
        }
      else
        {
          // With equality constraints, solve the symmetric saddle system
          //
          //   [ H  -A_e^T ] [dx] = [rhs],
          //   [-A_e  0   ] [dy]   [-r_p].
          //
          // The second block row is multiplied by -1 so that MINRES applies.
          const internal::LinearOptimizer::KKTBlockMatrix<VectorType,
                                                          MatrixType>
            kkt(H, *equality_matrix, solution);
          const internal::LinearOptimizer::KKTBlockPreconditioner<
            VectorType,
            typename PreconditionerFactory::result_type>
            pair_preconditioner(preconditioner);
          kkt_rhs.first  = rhs;
          kkt_rhs.second = rp;
          kkt_solution   = 0.;
          SolverControl eq_control(300,
                                   std::max(1e-12, 1e-10 * kkt_rhs.l2_norm()));

          SolverMinRes<Pair> minres(eq_control, kkt_memory);
          minres.solve(kkt, kkt_solution, kkt_rhs, pair_preconditioner);
          dx = kkt_solution.first;
          dy = kkt_solution.second;
        }

      // We now have dx, dy, and the slack and multiplier increments can be
      // computed from
      //   ds = A_i dx + r_i,
      //   dz = -(r_c + Z ds) / s.
      // In practice, however, we do not update s,z directly, but
      // instead compute the largest step size alpha that keeps both s and
      // z strictly positive. This is done by computing ds and dz and then
      // finding the maximum alpha such that s + alpha * ds > 0 and z + alpha *
      // dz > 0.
      double alpha = 1.;
      {
        inequality_matrix.vmult(ds, dx);
        ds += ri;
        ds.compress(VectorOperation::insert);

        internal::LinearOptimizer::inverse_scale_add_product(dz, rc, z, ds, s);
        dz *= -1.;
        dz.compress(VectorOperation::insert);

        alpha = std::min(internal::LinearOptimizer::fraction_to_boundary(
                           s, ds, data.fraction_to_boundary),
                         internal::LinearOptimizer::fraction_to_boundary(
                           z, dz, data.fraction_to_boundary));
      }

      s.add(alpha, ds);
      s.compress(VectorOperation::insert);

      z.add(alpha, dz);
      z.compress(VectorOperation::insert);

      solution.add(alpha, dx);
      solution.compress(VectorOperation::insert);

      if (equality_matrix != nullptr)
        {
          y.add(alpha, dy);
          y.compress(VectorOperation::insert);
        }
    }

  // If we reach this point, the maximum number of iterations has been reached
  // without convergence. Throw an exception to indicate this.
  AssertThrow(false,
              SolverControl::NoConvergence(data.maximum_iterations,
                                           last_residual));
}

DEAL_II_NAMESPACE_CLOSE

#endif
