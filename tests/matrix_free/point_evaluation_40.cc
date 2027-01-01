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


// Check that FEPointEvaluation and FEFacePointEvaluation give the same result
// as FEValues and FEFaceValues for vector-valued elements. This is in
// particular a test for the code path for linear elements, where the degrees
// of freedom of FE_Q (but not those of FE_DGQ) need to be renumbered both when
// evaluating and when integrating.


#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/vectorization.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/matrix_free/fe_point_evaluation.h>

#include <deal.II/non_matching/mapping_info.h>

#include <iostream>

#include "../tests.h"



template <int dim, typename Number, typename Evaluator>
void
compare(const FEValuesBase<dim> &fe_values, Evaluator &evaluator)
{
  using Trait                  = internal::VectorizedArrayTrait<Number>;
  constexpr unsigned int width = Trait::width();

  const FEValuesExtractors::Vector extractor(0);
  const unsigned int               dofs_per_cell = fe_values.dofs_per_cell;
  const EvaluationFlags::EvaluationFlags flags =
    EvaluationFlags::values | EvaluationFlags::gradients;

  const auto print = [](const std::string &name, const double error) {
    deallog << ' ' << name << ": " << (error < 1e-10 ? "OK" : "wrong");
  };

  // Check evaluate() with an arbitrary vector of coefficients
  {
    std::vector<double> coefficients(dofs_per_cell);
    for (unsigned int i = 0; i < dofs_per_cell; ++i)
      coefficients[i] = 1. + (i * i) % 7;

    evaluator.evaluate(ArrayView<const double>(coefficients), flags);

    double error = 0;
    for (const unsigned int q : fe_values.quadrature_point_indices())
      {
        Tensor<1, dim> value;
        Tensor<2, dim> gradient;
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          {
            value += coefficients[i] * fe_values[extractor].value(i, q);
            gradient += coefficients[i] * fe_values[extractor].gradient(i, q);
          }

        auto evaluated_value    = evaluator.get_value(q / width);
        auto evaluated_gradient = evaluator.get_gradient(q / width);
        for (unsigned int d = 0; d < dim; ++d)
          {
            error = std::max(error,
                             std::abs(value[d] - Trait::get(evaluated_value[d],
                                                            q % width)));
            for (unsigned int e = 0; e < dim; ++e)
              error = std::max(error,
                               std::abs(gradient[d][e] -
                                        Trait::get(evaluated_gradient[d][e],
                                                   q % width)));
          }
      }
    print("evaluate", error);
  }

  // Check integrate() and test_and_sum(), which only differ by the JxW factor.
  // Use arbitrary data at the quadrature points, rather than the result of
  // evaluate(), in order to test the two directions independently.
  for (const bool multiply_by_JxW : {true, false})
    for (const bool sum_into_values : {false, true})
      {
        std::vector<double> integrals(dofs_per_cell);
        std::vector<double> reference(dofs_per_cell);
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          {
            integrals[i] = 1. + i;
            reference[i] = sum_into_values ? integrals[i] : 0.;
          }

        std::vector<Tensor<1, dim, Number>> values(
          evaluator.quadrature_point_indices().size());
        std::vector<Tensor<2, dim, Number>> gradients(values.size());
        for (const unsigned int q : fe_values.quadrature_point_indices())
          {
            Tensor<1, dim> value;
            Tensor<2, dim> gradient;
            for (unsigned int d = 0; d < dim; ++d)
              {
                value[d] = 1. + (q + 2 * d) % 5;
                Trait::get(values[q / width][d], q % width) = value[d];
                for (unsigned int e = 0; e < dim; ++e)
                  {
                    gradient[d][e] = 1. + (q + 3 * d + e) % 7;
                    Trait::get(gradients[q / width][d][e], q % width) =
                      gradient[d][e];
                  }
              }

            for (unsigned int i = 0; i < dofs_per_cell; ++i)
              reference[i] +=
                (value * fe_values[extractor].value(i, q) +
                 scalar_product(gradient,
                                fe_values[extractor].gradient(i, q))) *
                (multiply_by_JxW ? fe_values.JxW(q) : 1.);
          }

        for (const unsigned int q : evaluator.quadrature_point_indices())
          {
            evaluator.submit_value(values[q], q);
            evaluator.submit_gradient(gradients[q], q);
          }

        if (multiply_by_JxW)
          evaluator.integrate(ArrayView<double>(integrals),
                              flags,
                              sum_into_values);
        else
          evaluator.test_and_sum(ArrayView<double>(integrals),
                                 flags,
                                 sum_into_values);

        double error = 0;
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          error = std::max(error, std::abs(integrals[i] - reference[i]));

        print(std::string(multiply_by_JxW ? "integrate" : "test_and_sum") +
                (sum_into_values ? "(add)" : ""),
              error);
      }

  deallog << std::endl;
}



template <int dim, typename Number>
void
test(const FiniteElement<dim> &fe)
{
  Triangulation<dim> tria;
  GridGenerator::hyper_ball(tria);

  DoFHandler<dim> dof_handler(tria);
  dof_handler.distribute_dofs(fe);

  const MappingQ<dim> mapping(fe.degree);
  const UpdateFlags   flags =
    update_values | update_gradients | update_JxW_values;

  // Use a cell that is not Cartesian
  const typename DoFHandler<dim>::active_cell_iterator cell =
    std::next(dof_handler.begin_active());

  {
    const QGauss<dim> quadrature(fe.degree + 1);
    FEValues<dim>     fe_values(mapping, fe, quadrature, flags);
    fe_values.reinit(cell);

    NonMatching::MappingInfo<dim, dim, Number> mapping_info(mapping, flags);
    mapping_info.reinit(cell, quadrature);
    FEPointEvaluation<dim, dim, dim, Number> evaluator(mapping_info, fe);
    evaluator.reinit();

    deallog << "  cell";
    compare<dim, Number>(fe_values, evaluator);
  }

  {
    const unsigned int    face_no = 1;
    const QGauss<dim - 1> quadrature(fe.degree + 1);
    FEFaceValues<dim>     fe_face_values(mapping, fe, quadrature, flags);
    fe_face_values.reinit(cell, face_no);

    NonMatching::MappingInfo<dim, dim, Number> mapping_info(mapping, flags);
    mapping_info.reinit_faces(
      std::vector<typename Triangulation<dim>::active_cell_iterator>(1, cell),
      std::vector<std::vector<Quadrature<dim - 1>>>(
        1, std::vector<Quadrature<dim - 1>>(cell->n_faces(), quadrature)));
    FEFacePointEvaluation<dim, dim, dim, Number> evaluator(mapping_info, fe);
    evaluator.reinit(0, face_no);

    deallog << "  face";
    compare<dim, Number>(fe_face_values, evaluator);
  }
}



template <int dim>
void
test(const FiniteElement<dim> &fe)
{
  deallog << fe.get_name() << ", double" << std::endl;
  test<dim, double>(fe);
  deallog << fe.get_name() << ", VectorizedArray<double>" << std::endl;
  test<dim, VectorizedArray<double>>(fe);
}



int
main()
{
  initlog();

  for (const unsigned int degree : {1, 2})
    {
      test<2>(FESystem<2>(FE_Q<2>(degree), 2));
      test<3>(FESystem<3>(FE_Q<3>(degree), 3));
      test<2>(FESystem<2>(FE_DGQ<2>(degree), 2));
      test<3>(FESystem<3>(FE_DGQ<3>(degree), 3));
    }
}
