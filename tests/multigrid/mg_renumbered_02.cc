// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2010 - 2024 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_accessor.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_renumbering.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/manifold_lib.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_gmres.h>
#include <deal.II/lac/sparse_ilu.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <deal.II/multigrid/mg_coarse.h>
#include <deal.II/multigrid/mg_matrix.h>
#include <deal.II/multigrid/mg_smoother.h>
#include <deal.II/multigrid/mg_tools.h>
#include <deal.II/multigrid/mg_transfer.h>
#include <deal.II/multigrid/mg_transfer_component.h>
#include <deal.II/multigrid/multigrid.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/vector_tools.h>

#include <functional>
#include <sstream>

#include "../tests.h"



template <int dim, typename number, int spacedim>
void
reinit_vector(const dealii::DoFHandler<dim, spacedim> &mg_dof,
              MGLevelObject<dealii::Vector<number>>   &v)
{
  for (unsigned int level = v.min_level(); level <= v.max_level(); ++level)
    {
      unsigned int n = mg_dof.n_dofs(level);
      v[level].reinit(n);
    }
}

template <int dim>
void
initialize(const DoFHandler<dim> &dof, Vector<double> &u)
{
  const unsigned int dofs_per_cell = dof.get_fe().dofs_per_cell;
  std::vector<types::global_dof_index> dof_indices(dofs_per_cell);
  for (typename DoFHandler<dim>::active_cell_iterator cell = dof.begin_active();
       cell != dof.end();
       ++cell)
    {
      cell->get_dof_indices(dof_indices);
      for (unsigned int i = 0; i < dofs_per_cell; ++i)
        {
          const unsigned int comp =
            dof.get_fe().system_to_component_index(i).first;
          u(dof_indices[i]) = comp + 1;
        }
    }
}


template <int dim>
void
initialize(const DoFHandler<dim> &dof, MGLevelObject<Vector<double>> &u)
{
  unsigned int       counter       = 0;
  const unsigned int dofs_per_cell = dof.get_fe().dofs_per_cell;
  std::vector<types::global_dof_index>    dof_indices(dofs_per_cell);
  typename DoFHandler<dim>::cell_iterator cell = dof.begin(0);
  cell->get_mg_dof_indices(dof_indices);
  for (unsigned int i = 0; i < dofs_per_cell; ++i)
    u[0](dof_indices[i]) = ++counter;
}


template <int dim>
void
diff(Vector<double>        &diff,
     const DoFHandler<dim> &dof,
     const Vector<double>  &v,
     const unsigned int     level)
{
  diff.reinit(v);
  const unsigned int dofs_per_cell = dof.get_fe().dofs_per_cell;
  std::vector<types::global_dof_index> mg_dof_indices(dofs_per_cell);
  const unsigned int                   n_comp = dof.get_fe().n_components();
  for (typename DoFHandler<dim>::cell_iterator cell = dof.begin(level);
       cell != dof.end(level);
       ++cell)
    {
      cell->get_mg_dof_indices(mg_dof_indices);
      for (unsigned int i = 0; i < dofs_per_cell / n_comp; ++i)
        {
          const unsigned int ni = n_comp * i;
          const unsigned int i0 = mg_dof_indices[ni];
          const unsigned int i1 = mg_dof_indices[ni + 1];
          const unsigned int i2 = mg_dof_indices[ni + 2];
          diff(i0)              = 2 * v(i0) - v(i1);
          diff(i1)              = 3 * v(i1) - 2 * v(i2);
          diff(i2)              = v(i2) - 3 * v(i0);
        }
    }
}


template <int dim>
class LaplaceProblem
{
public:
  LaplaceProblem(const unsigned int deg);
  void
  run();

private:
  void
  setup_system();
  void
  test_boundary();
  void
  output_gpl(const DoFHandler<dim> &dof, MGLevelObject<Vector<double>> &v);
  void
  refine_local();

  Triangulation<dim>  triangulation;
  const MappingQ<dim> mapping;
  FESystem<dim>       fe;
  DoFHandler<dim>     mg_dof_handler_renumbered;

  const unsigned int                             degree;
  std::vector<std::set<types::global_dof_index>> boundary_indices_renumbered;
};


template <int dim>
LaplaceProblem<dim>::LaplaceProblem(const unsigned int deg)
  : triangulation(Triangulation<dim>::limit_level_difference_at_vertices)
  , mapping(1)
  , fe(FE_Q<dim>(deg), 3)
  , mg_dof_handler_renumbered(triangulation)
  , degree(deg)
{}


template <int dim>
void
LaplaceProblem<dim>::setup_system()
{
  mg_dof_handler_renumbered.distribute_dofs(fe);
  mg_dof_handler_renumbered.distribute_mg_dofs();

  const unsigned int nlevels = triangulation.n_levels();

  DoFHandler<dim> &dof = mg_dof_handler_renumbered;
  DoFRenumbering::component_wise(dof);
  for (unsigned int level = 0; level < nlevels; ++level)
    DoFRenumbering::component_wise(mg_dof_handler_renumbered, level);

  boundary_indices_renumbered.resize(nlevels);
  for (unsigned int l = 0; l < nlevels; ++l)
    boundary_indices_renumbered[l].clear();

  deallog << "Number of degrees of freedom: "
          << mg_dof_handler_renumbered.n_dofs();

  for (unsigned int l = 0; l < triangulation.n_levels(); ++l)
    deallog << "   " << 'L' << l << ": " << mg_dof_handler_renumbered.n_dofs(l);
  deallog << std::endl;
}

// Print the level vectors in gnuplot format, evaluated at the points of an
// iterated trapezoidal rule on each level cell.
template <int dim>
void
LaplaceProblem<dim>::output_gpl(const DoFHandler<dim>         &dof,
                                MGLevelObject<Vector<double>> &v)
{
  const unsigned int   n_intervals = dof.get_fe().tensor_degree();
  const QIterated<dim> quadrature(QTrapezoid<1>(), n_intervals);
  FEValues<dim>        fe_values(mapping,
                                 dof.get_fe(),
                                 quadrature,
                                 update_quadrature_points | update_values);

  const unsigned int n_components = dof.get_fe().n_components();
  const unsigned int row_length   = n_intervals + 1;
  const unsigned int patch_length =
    (dim == 1) ? row_length : row_length * row_length;
  std::vector<types::global_dof_index> dof_indices(
    dof.get_fe().n_dofs_per_cell());

  for (unsigned int l = 0; l < triangulation.n_levels(); ++l)
    for (const auto &cell : dof.mg_cell_iterators_on_level(l))
      {
        fe_values.reinit(cell);
        cell->get_mg_dof_indices(dof_indices);
        for (unsigned int k = 0; k < quadrature.size(); ++k)
          {
            if (k % row_length == 0)
              deallog << std::endl;
            if (k % patch_length == 0)
              deallog << std::endl;

            for (unsigned int d = 0; d < dim; ++d)
              deallog << fe_values.quadrature_point(k)[d] << '\t';
            for (unsigned int c = 0; c < n_components; ++c)
              {
                double value = 0.;
                for (unsigned int i = 0; i < dof_indices.size(); ++i)
                  value += v[l](dof_indices[i]) *
                           fe_values.shape_value_component(i, k, c);
                deallog << value << '\t';
              }
            deallog << std::endl;
          }
      }
}

template <int dim>
void
LaplaceProblem<dim>::test_boundary()
{
  std::map<types::boundary_id, const Function<dim> *> dirichlet_boundary;
  Functions::ZeroFunction<dim> dirichlet_bc(fe.n_components());
  dirichlet_boundary[0] = &dirichlet_bc;
  MGTools::make_boundary_list(mg_dof_handler_renumbered,
                              dirichlet_boundary,
                              boundary_indices_renumbered);

  MGLevelObject<Vector<double>> u(0, triangulation.n_levels() - 1);
  MGLevelObject<Vector<double>> d(0, triangulation.n_levels() - 1);

  for (unsigned int l = 0; l < triangulation.n_levels(); ++l)
    {
      u[l].reinit(mg_dof_handler_renumbered.n_dofs(l));
      u[l] = 1.;

      for (std::set<types::global_dof_index>::const_iterator i =
             boundary_indices_renumbered[l].begin();
           i != boundary_indices_renumbered[l].end();
           ++i)
        {
          u[l](*i) = 0;
        }
    }
  output_gpl(mg_dof_handler_renumbered, u);
}



template <int dim>
void
LaplaceProblem<dim>::refine_local()
{
  bool cell_refined = false;
  for (typename Triangulation<dim>::active_cell_iterator cell =
         triangulation.begin_active();
       cell != triangulation.end();
       ++cell)
    {
      for (const unsigned int vertex : cell->vertex_indices())
        {
          const Point<dim> p = cell->vertex(vertex);
          const Point<dim> origin =
            (dim == 2 ? Point<dim>(0, 0) : Point<dim>(0, 0, 0));
          const double dist = p.distance(origin);
          if (dist < 0.25 / numbers::PI)
            {
              cell->set_refine_flag();
              cell_refined = true;
              break;
            }
        }
    }
  // Wenn nichts verfeinert wurde bisher, global verfeinern!
  if (!cell_refined)
    for (typename Triangulation<dim>::active_cell_iterator cell =
           triangulation.begin_active();
         cell != triangulation.end();
         ++cell)
      cell->set_refine_flag();


  triangulation.execute_coarsening_and_refinement();
}

template <int dim>
void
LaplaceProblem<dim>::run()
{
  for (unsigned int cycle = 0; cycle < 6; ++cycle)
    {
      deallog << "Cycle " << cycle << std::endl;

      if (cycle == 0)
        {
          GridGenerator::hyper_cube(triangulation, -1, 1);
          triangulation.refine_global(1);
        }
      // triangulation.refine_global (1);
      refine_local();
      setup_system();
      test_boundary();
    };
}

int
main()
{
  initlog();

  LaplaceProblem<2> laplace_problem_2d(1);
  laplace_problem_2d.run();
}
