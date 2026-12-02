// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2015 - 2024 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------



// solves a 2D Poisson equation for linear FE_DGP elements (SIP
// discretization) with MueLu preconditioner

#include <deal.II/base/function.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_dgp.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/trilinos_precondition.h>
#include <deal.II/lac/trilinos_sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/vector_tools.h>

#include "../tests.h"

#include "../laplace_interior_penalty.h"



template <int dim>
class Step4
{
public:
  Step4();
  void
  run();

private:
  void
  make_grid();
  void
  setup_system();
  void
  solve();

  Triangulation<dim> triangulation;
  FE_DGP<dim>        fe;
  DoFHandler<dim>    dof_handler;

  TrilinosWrappers::SparseMatrix system_matrix;

  Vector<double> solution;
  Vector<double> system_rhs;
};



template <int dim>
Step4<dim>::Step4()
  : fe(1)
  , dof_handler(triangulation)
{}


template <int dim>
void
Step4<dim>::make_grid()
{
  GridGenerator::hyper_cube(triangulation, -1, 1);
  triangulation.refine_global(6);
}



template <int dim>
void
Step4<dim>::setup_system()
{
  dof_handler.distribute_dofs(fe);

  DynamicSparsityPattern c_sparsity(dof_handler.n_dofs());
  DoFTools::make_flux_sparsity_pattern(dof_handler, c_sparsity);
  system_matrix.reinit(c_sparsity);

  solution.reinit(dof_handler.n_dofs());
  system_rhs.reinit(dof_handler.n_dofs());

  MappingQ<dim> mapping(1);
  LaplaceInteriorPenalty::assemble_matrix(mapping, dof_handler, system_matrix);

  system_matrix.compress(VectorOperation::add);

  for (unsigned int i = 0; i < system_rhs.size(); ++i)
    system_rhs(i) = 0.01 * i - 0.000001 * i * i;
}



template <int dim>
void
Step4<dim>::solve()
{
  deallog.push(Utilities::int_to_string(dof_handler.n_dofs(), 5));
  TrilinosWrappers::PreconditionAMGMueLu                 preconditioner;
  TrilinosWrappers::PreconditionAMGMueLu::AdditionalData data;
  data.constant_modes =
    DoFTools::extract_constant_modes(dof_handler, std::vector<bool>(1, true));
  data.smoother_sweeps = 2;
  {
    solution = 0;
    SolverControl solver_control(1000, 1e-10);
    SolverCG<>    solver(solver_control);
    preconditioner.initialize(system_matrix, data);

    check_solver_within_range(
      solver.solve(system_matrix, solution, system_rhs, preconditioner),
      solver_control.last_step(),
      18,
      32);
  }
  deallog.pop();
}



template <int dim>
void
Step4<dim>::run()
{
  for (unsigned int cycle = 0; cycle < 2; ++cycle)
    {
      if (cycle == 0)
        make_grid();
      else
        triangulation.refine_global(1);

      setup_system();
      solve();
    }
}


int
main(int argc, char **argv)
{
  initlog();

  Utilities::MPI::MPI_InitFinalize mpi_initialization(
    argc, argv, testing_max_num_threads());

  try
    {
      Step4<2> test;
      test.run();
    }
  catch (const std::exception &exc)
    {
      deallog << std::endl
              << std::endl
              << "----------------------------------------------------"
              << std::endl;
      deallog << "Exception on processing: " << std::endl
              << exc.what() << std::endl
              << "Aborting!" << std::endl
              << "----------------------------------------------------"
              << std::endl;

      return 1;
    }
  catch (...)
    {
      deallog << std::endl
              << std::endl
              << "----------------------------------------------------"
              << std::endl;
      deallog << "Unknown exception!" << std::endl
              << "Aborting!" << std::endl
              << "----------------------------------------------------"
              << std::endl;
      return 1;
    };
}
