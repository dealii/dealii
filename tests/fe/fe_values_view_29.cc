// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2014 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------



// like _28 but also test a non-primitive element.

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/manifold_lib.h>

#include <deal.II/lac/vector.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools.h>

#include "../tests.h"



class F : public Function<2>
{
public:
  F()
    : Function<2>(2)
  {}

  void
  vector_value(const Point<2> &p, Vector<double> &v) const override
  {
    // make the function equal to (0,x^2)
    v[0] = 0;
    v[1] = p[0] * p[0];
  }
};



double
curl(const Tensor<2, 2> &grads)
{
  return (grads[1][0] - grads[0][1]);
}


Tensor<1, 3>
curl(const Tensor<2, 3> &grads)
{
  return Point<3>(grads[2][1] - grads[1][2],
                  grads[0][2] - grads[2][0],
                  grads[1][0] - grads[0][1]);
}



template <int dim>
void
test(const Triangulation<dim> &tr,
     const FiniteElement<dim> &fe,
     const unsigned int        degree)
{
  deallog << "FE=" << fe.get_name() << std::endl;

  DoFHandler<dim> dof(tr);
  dof.distribute_dofs(fe);

  Vector<double> fe_function(dof.n_dofs());
  // set the elements of the vector in such a way that the function
  // equals the vector function (0,x^2)
  AffineConstraints<double> cm;
  cm.close();
  VectorTools::project(dof, cm, QGauss<2>(2 + degree), F(), fe_function);

  const QGauss<dim> quadrature(2);
  FEValues<dim>     fe_values(fe,
                              quadrature,
                              update_values | update_gradients |
                                update_quadrature_points);
  fe_values.reinit(dof.begin_active());

  // let the FEValues object compute the
  // divergences at quadrature points
  std::vector<dealii::internal::CurlType<dim>> curls(quadrature.size());
  std::vector<Tensor<2, dim>>                  grads(quadrature.size());
  const FEValuesExtractors::Vector             extractor(0);
  fe_values[extractor].get_function_curls(fe_function, curls);
  fe_values[extractor].get_function_gradients(fe_function, grads);

  // now compare
  for (unsigned int q = 0; q < quadrature.size(); ++q)
    {
      deallog << "  curls[q]= " << curls[q] << std::endl
              << "  grads[q]= " << grads[q] << std::endl;
      if constexpr (dim == 2)
        Assert(std::fabs(curl(grads[q]) - curls[q]) <= 1e-10,
               ExcInternalError());
      else
        Assert((curl(grads[q]) - curls[q]).norm() <= 1e-10, ExcInternalError());

      // we know the function F=(0,x^2) and we chose an element with
      // high enough degree to exactly represent this function, so the
      // curl of this function should be
      //   curl F = d_x F_y - d_y F_x = 2x
      // verify that this is true
      AssertThrow(std::fabs(curls[q] - 2 * fe_values.quadrature_point(q)[0]) <=
                    1e-10,
                  ExcInternalError());
    }
}



template <int dim>
void
test_hyper_cube()
{
  Triangulation<dim> tr;
  GridGenerator::hyper_cube(tr);

  for (unsigned int degree = 2; degree < 5; ++degree)
    {
      FE_Nedelec<dim> fe(degree);
      test(tr, fe, degree);
    }
}


int
main()
{
  initlog();
  deallog << std::setprecision(3);

  test_hyper_cube<2>();
}
