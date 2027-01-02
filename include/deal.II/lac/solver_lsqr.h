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

#ifndef dealii_solver_lsqr_h
#define dealii_solver_lsqr_h

#include <deal.II/base/config.h>

#include <deal.II/base/template_constraints.h>

#include <deal.II/lac/solver.h>

#include <cmath>

DEAL_II_NAMESPACE_OPEN

/**
 * @addtogroup Solvers
 * @{
 */

/**
 * This class implements the Least Squares QR (LSQR) method for solving
 * rectangular or square linear systems.
 *
 * Given a matrix $A$ and a right hand side $b$, LSQR computes a least-squares
 * "solution" of $Ax=b$, i.e., it finds $x$ that minimizes $\|Ax-b\|_{l_2}$ even
 * though that $x$ may not actually satisfy $Ax=b$. Conceptually, the
 * least-squares solution is given by $x=A^+b$, where $A^+=(A^TA)^{-1}A^T$ is
 * the pseudoinverse of $A$, though the LSQR method does not compute this
 * pseudoinverse explicitly. Instead, it uses an iterative method based on the
 * Golub-Kahan bidiagonalization process to find the least-squares solution.
 *
 * The object that represents the matrix $A$ must provide both @p vmult() and
 * @p Tvmult(), and the vector type used for the solution and right hand side
 * may have different sizes for those two objects.
 *
 * If $A$ has full column rank, the solution of the least-squares problem is
 * unique. If $A$ does not have full column rank, the solution is not unique,
 * and LSQR will return one of the possible solutions.
 *
 * The preconditioner is used as a right preconditioner. In other words, the
 * method applies LSQR to $APy=b$ and returns $x=x_0+Py$, where @p P is the
 * operator implemented by the preconditioner's @p vmult() function. The
 * preconditioner therefore acts on vectors in the column space of $A$ and
 * must be symmetric. It should approximate the inverse square root of
 * $A^T A$ (or a suitable symmetric positive definite approximation), not the
 * pseudoinverse of $A$ or the inverse of $A^T A$. A preconditioner that is
 * not symmetric would require applying its transpose in the bidiagonalization
 * and is not supported by this class.
 *
 * @ingroup Solvers
 */
template <typename VectorType = Vector<double>>
DEAL_II_CXX20_REQUIRES(concepts::is_vector_space_vector<VectorType>)
class SolverLSQR : public SolverBase<VectorType>
{
public:
  /**
   * Standardized data structure for solver-specific flags.
   */
  struct AdditionalData
  {};

  /**
   * Constructor.
   */
  SolverLSQR(SolverControl            &cn,
             VectorMemory<VectorType> &mem,
             const AdditionalData     &data = AdditionalData());

  /**
   * Constructor using internally managed vector memory.
   */
  SolverLSQR(SolverControl &cn, const AdditionalData &data = AdditionalData());

  /**
   * Virtual destructor.
   */
  virtual ~SolverLSQR() override = default;

  /**
   * Solve the least-squares problem $Ax=b$.
   */
  template <typename MatrixType, typename PreconditionerType>
  DEAL_II_CXX20_REQUIRES(
    (concepts::is_linear_operator_on<MatrixType, VectorType> &&
     concepts::is_transpose_linear_operator_on<MatrixType, VectorType> &&
     concepts::is_linear_operator_on<PreconditionerType, VectorType>))
  void solve(const MatrixType         &A,
             VectorType               &x,
             const VectorType         &b,
             const PreconditionerType &preconditioner);
};


/*------------------------- Implementation ----------------------------*/

#ifndef DOXYGEN

template <typename VectorType>
DEAL_II_CXX20_REQUIRES(concepts::is_vector_space_vector<VectorType>)
SolverLSQR<VectorType>::SolverLSQR(SolverControl            &cn,
                                   VectorMemory<VectorType> &mem,
                                   const AdditionalData &)
  : SolverBase<VectorType>(cn, mem)
{}



template <typename VectorType>
DEAL_II_CXX20_REQUIRES(concepts::is_vector_space_vector<VectorType>)
SolverLSQR<VectorType>::SolverLSQR(SolverControl &cn, const AdditionalData &)
  : SolverBase<VectorType>(cn)
{}



template <typename VectorType>
DEAL_II_CXX20_REQUIRES(concepts::is_vector_space_vector<VectorType>)
template <typename MatrixType, typename PreconditionerType>
DEAL_II_CXX20_REQUIRES(
  (concepts::is_linear_operator_on<MatrixType, VectorType> &&
   concepts::is_transpose_linear_operator_on<MatrixType, VectorType> &&
   concepts::is_linear_operator_on<PreconditionerType, VectorType>))
void SolverLSQR<VectorType>::solve(const MatrixType         &A,
                                   VectorType               &x,
                                   const VectorType         &b,
                                   const PreconditionerType &preconditioner)
{
  // Following the notation of the LSQR paper by Paige and Saunders, we use
  // the following variable names: u, v, w, z, alpha, beta, phibar, rhobar,
  // rho, c, s, theta, phi.
  typename VectorMemory<VectorType>::Pointer Vu(this->memory);
  typename VectorMemory<VectorType>::Pointer Vu_new(this->memory);
  typename VectorMemory<VectorType>::Pointer Vv(this->memory);
  typename VectorMemory<VectorType>::Pointer Vv_new(this->memory);
  typename VectorMemory<VectorType>::Pointer Vw(this->memory);
  typename VectorMemory<VectorType>::Pointer Vz(this->memory);

  VectorType &u     = *Vu;
  VectorType &u_new = *Vu_new;
  VectorType &v     = *Vv;
  VectorType &v_new = *Vv_new;
  VectorType &w     = *Vw;
  VectorType &z     = *Vz;

  u.reinit(b, true);
  u_new.reinit(b, true);
  v.reinit(x, true);
  v_new.reinit(x, true);
  w.reinit(x, true);
  z.reinit(x, true);

  A.vmult(u, x);
  u.sadd(-1., 1., b);

  double               beta      = u.l2_norm();
  SolverControl::State state     = this->iteration_status(0, beta, x);
  unsigned int         iteration = 0;
  double               residual  = beta;

  if (state == SolverControl::iterate)
    {
      AssertThrow(beta > 0., SolverControl::NoConvergence(0, beta));
      u *= 1. / beta;
      A.Tvmult(z, u);
      preconditioner.vmult(v, z);

      double alpha = v.l2_norm();
      AssertThrow(alpha > 0., SolverControl::NoConvergence(0, beta));

      v *= 1. / alpha;
      w = v;

      double phibar = beta;
      double rhobar = alpha;

      // Follow the algorithm in the LSQR paper by Paige and Saunders, which is
      // based on the Golub-Kahan bidiagonalization process:
      for (iteration = 1; state == SolverControl::iterate; ++iteration)
        {
          preconditioner.vmult(z, v);
          A.vmult(u_new, z);
          u_new.add(-alpha, u);
          beta = u_new.l2_norm();
          if (beta > 0.)
            u_new *= 1. / beta;
          else
            u_new = 0.;
          u.swap(u_new);

          A.Tvmult(z, u);
          preconditioner.vmult(v_new, z);
          v_new.add(-beta, v);
          alpha = v_new.l2_norm();
          if (alpha > 0.)
            v_new *= 1. / alpha;
          else
            v_new = 0.;
          v.swap(v_new);

          const double rho = std::hypot(rhobar, beta);
          AssertThrow(rho > 0.,
                      SolverControl::NoConvergence(iteration, phibar));

          const double c     = rhobar / rho;
          const double s     = beta / rho;
          const double theta = s * alpha;
          rhobar             = -c * alpha;
          const double phi   = c * phibar;
          phibar             = s * phibar;

          preconditioner.vmult(z, w);
          x.add(phi / rho, z);
          w *= -theta / rho;
          w += v;

          residual = std::abs(phibar);
          state    = this->iteration_status(iteration, residual, x);
        }
    }

  AssertThrow(state == SolverControl::success,
              SolverControl::NoConvergence(iteration, residual));
}

#endif

/** @} */

DEAL_II_NAMESPACE_CLOSE

#endif
