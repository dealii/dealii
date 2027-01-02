# Visualizing high-order output {#HighOrderOutput}

[TOC]

By default, visualization programs show a solution as linear on each cell, or on
each part of a cell if you subdivide it. For high-order elements and mappings,
deal.II can instead write
[Lagrange VTK cells](https://blog.kitware.com/modeling-arbitrary-order-lagrange-finite-elements-in-the-visualization-toolkit/)
to `.vtk` and `.vtu` files. They store polynomials of higher degree, for the
solution as well as for the shape of the cells.

You need ParaView 5.5 or later to view these files. VisIt 3.3.3 does not read them
correctly.

## Writing the output

Set the flag DataOutBase::VtkFlags::write_higher_order_cells, and pass the mapping
and the degree of the output to DataOut::build_patches():

@code{.cpp}
DataOutBase::VtkFlags flags;
flags.write_higher_order_cells = true;
data_out.set_flags(flags);

data_out.build_patches(mapping, degree, DataOut<dim>::curved_inner_cells);
@endcode

- **Degree**: the degree of the finite element is enough to represent the solution.
  A higher degree, together with a mapping of the same degree, can still improve the
  shape of curved cells. It also makes the files larger.
- **Curved cells**: without `curved_inner_cells`, only the cells at the boundary are
  curved.

See also step-11 and step-65, which write their output in this way.

## Viewing the output in ParaView

ParaView uses linear interpolation between the points of a cell by default. To see
the curved cells, search for the property "Nonlinear Subdivision Level" and set it
to a value larger than one:

<img src="https://dealii.org/images/high-order-output/paraview.png" alt="The property Nonlinear Subdivision Level in ParaView" width="400">

The following images show a function on a spherical shell in 2d and 3d. The finite
element, the mapping, and the output all have degree four:

<img src="https://dealii.org/images/high-order-output/shell_2d.png" alt="Curved cells of a shell in 2d" width="700">

<img src="https://dealii.org/images/high-order-output/shell_3d.png" alt="Curved cells of a shell in 3d" width="700">

## The complete program

This program writes the files shown above:

@code{.cpp}
#include <deal.II/grid/tria.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/numerics/vector_tools.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/fe/fe_q.h>

#include <iostream>
#include <fstream>
#include <sstream>
#include <cmath>

using namespace dealii;

template<int dim>
class TestFunction: public Function<dim>
{
public:
  double value(const Point<dim> &p, const unsigned int component = 0) const
  {
    (void)component;
    double v = 0;
    for(int d = 0; d < dim; ++d)
    {
      v += cos(2 * numbers::PI * p[d]);
    }

    return v;
  }
};

template<int dim>
void shell_grid(unsigned fe_order,
                unsigned mapping_order,
                unsigned output_mesh_order)
{
  FE_Q<dim> fe(fe_order);
  MappingQ<dim> mapping(mapping_order);

  Triangulation<dim> triangulation;
  GridGenerator::hyper_shell(triangulation, Point<dim>(), 0.5, 1., 0, true);

  for(unsigned n = 0; n < 2; ++n)
  {
    for(auto cell: triangulation.active_cell_iterators())
    {
      for(unsigned face = 0; face < GeometryInfo<dim>::faces_per_cell; ++face)
        if(cell->face(face)->at_boundary() &&
           cell->face(face)->boundary_id() == 1)
          cell->set_refine_flag();
    }
    triangulation.execute_coarsening_and_refinement();
  }

  DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  TestFunction<dim> function;
  Vector<double> vec(dof_handler.n_dofs());
  VectorTools::interpolate(mapping, dof_handler, function, vec);

  DataOutBase::VtkFlags flags;
  flags.write_higher_order_cells = true;

  std::stringstream ss;
  ss << "shell_dim=" << dim
     << "_p=" << fe_order
     << "_mapping=" << mapping_order
     << "_n=" << output_mesh_order
     << ".vtu";

  std::ofstream out(ss.str());
  DataOut<dim> data_out;
  data_out.set_flags(flags);
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(vec, "vec");
  data_out.build_patches(mapping, output_mesh_order, DataOut<dim>::curved_inner_cells);
  data_out.write_vtu(out);
}

int main()
{
  const unsigned fe_order = 4;
  const unsigned mapping_order = 4;
  const unsigned output_mesh_order = 4;

  shell_grid<2>(fe_order, mapping_order, output_mesh_order);
  shell_grid<3>(fe_order, mapping_order, output_mesh_order);
}
@endcode
