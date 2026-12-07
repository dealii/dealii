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

// Load legacy files containing native VTK datasets and convert them to
// deal.II triangulations.

#include <deal.II/base/point.h>

#include <deal.II/grid/tria.h>

#include <deal.II/vtk/utilities.h>

#include <vtkDataSetWriter.h>
#include <vtkDoubleArray.h>
#include <vtkLine.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkRectilinearGrid.h>
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>
#include <vtkStructuredPoints.h>
#include <vtkTriangle.h>
#include <vtkUnstructuredGrid.h>

#include <cstdio>
#include <string>

#include "../tests.h"


template <int dim>
void
roundtrip(vtkDataSet         &data_set,
          const std::string  &name,
          Triangulation<dim> &tria)
{
  const std::string path   = "load_vtk_dataset_roundtrip_01_" + name + ".vtk";
  auto              writer = vtkSmartPointer<vtkDataSetWriter>::New();
  writer->SetFileName(path.c_str());
  writer->SetInputData(&data_set);
  AssertThrow(writer->Write() == 1, ExcMessage("Could not write " + path));

  const auto loaded = VTKWrappers::internal::load_vtk_file(path, false);
  std::remove(path.c_str());
  deallog << name << " loaded: " << loaded->GetNumberOfPoints() << " points, "
          << loaded->GetNumberOfCells() << " cells" << std::endl;

  VTKWrappers::unstructured_grid_to_dealii_triangulation(*loaded, tria);
  deallog << name << " -> deal.II: " << tria.n_active_cells() << " cells, "
          << tria.n_vertices() << " vertices" << std::endl;
}



template <int dim>
void
check_hypercube_vertices(const Triangulation<dim> &tria,
                         const Point<dim>         &side_lengths)
{
  for (const auto &cell : tria.active_cell_iterators())
    {
      const auto reference_cell = cell->reference_cell();
      AssertThrow(reference_cell.is_hyper_cube(), ExcInternalError());
      const Point<dim> center = cell->center();
      for (const auto v : cell->vertex_indices())
        {
          Point<dim> expected_vertex = center;
          for (unsigned int d = 0; d < dim; ++d)
            expected_vertex[d] +=
              (reference_cell.vertex(v)[d] - 0.5) * side_lengths[d];
          AssertThrow(cell->vertex(v) == expected_vertex, ExcInternalError());
        }
    }
}



void
test_polydata()
{
  auto polydata = vtkSmartPointer<vtkPolyData>::New();
  auto points   = vtkSmartPointer<vtkPoints>::New();
  points->InsertNextPoint(0.0, 0.0, 0.0);
  points->InsertNextPoint(1.0, 0.0, 0.0);
  points->InsertNextPoint(0.5, 1.0, 0.0);
  points->InsertNextPoint(1.5, 0.0, 0.0);
  polydata->SetPoints(points);
  polydata->AllocateEstimate(3, 3);

  auto tri = vtkSmartPointer<vtkTriangle>::New();
  tri->GetPointIds()->SetId(0, 0);
  tri->GetPointIds()->SetId(1, 1);
  tri->GetPointIds()->SetId(2, 2);
  polydata->InsertNextCell(tri->GetCellType(), tri->GetPointIds());

  auto tri2 = vtkSmartPointer<vtkTriangle>::New();
  tri2->GetPointIds()->SetId(0, 1);
  tri2->GetPointIds()->SetId(1, 3);
  tri2->GetPointIds()->SetId(2, 2);
  polydata->InsertNextCell(tri2->GetCellType(), tri2->GetPointIds());

  auto line = vtkSmartPointer<vtkLine>::New();
  line->GetPointIds()->SetId(0, 0);
  line->GetPointIds()->SetId(1, 1);
  polydata->InsertNextCell(line->GetCellType(), line->GetPointIds());

  Triangulation<2> tria;
  roundtrip(*polydata, "Polydata", tria);
  for (const auto &cell : tria.active_cell_iterators())
    AssertThrow(cell->reference_cell().is_simplex(), ExcInternalError());
}



void
test_structured_grid()
{
  // 3 by 2 points form two quadrilaterals.
  auto grid   = vtkSmartPointer<vtkStructuredGrid>::New();
  auto points = vtkSmartPointer<vtkPoints>::New();
  for (int j = 0; j < 2; ++j)
    for (int i = 0; i < 3; ++i)
      points->InsertNextPoint(static_cast<double>(i),
                              static_cast<double>(j),
                              0.0);
  grid->SetPoints(points);
  grid->SetDimensions(3, 2, 1);

  Triangulation<2> tria;
  roundtrip(*grid, "StructuredGrid", tria);
  check_hypercube_vertices(tria, Point<2>(1.0, 1.0));
}



void
test_rectilinear_grid()
{
  // 2 by 2 by 2 points form one voxel.
  auto grid = vtkSmartPointer<vtkRectilinearGrid>::New();
  auto x    = vtkSmartPointer<vtkDoubleArray>::New();
  auto y    = vtkSmartPointer<vtkDoubleArray>::New();
  auto z    = vtkSmartPointer<vtkDoubleArray>::New();
  x->InsertNextValue(0.0);
  x->InsertNextValue(2.0);
  y->InsertNextValue(0.0);
  y->InsertNextValue(3.0);
  z->InsertNextValue(0.0);
  z->InsertNextValue(4.0);
  grid->SetXCoordinates(x);
  grid->SetYCoordinates(y);
  grid->SetZCoordinates(z);
  grid->SetDimensions(2, 2, 2);

  Triangulation<3> tria;
  roundtrip(*grid, "RectilinearGrid", tria);
  check_hypercube_vertices(tria, Point<3>(2.0, 3.0, 4.0));
}



void
test_structured_points()
{
  // 3 by 3 points form four pixels.
  auto grid = vtkSmartPointer<vtkStructuredPoints>::New();
  grid->SetDimensions(3, 3, 1);
  grid->SetSpacing(2.0, 3.0, 1.0);

  Triangulation<2> tria;
  roundtrip(*grid, "StructuredPoints", tria);
  check_hypercube_vertices(tria, Point<2>(2.0, 3.0));
}



int
main()
{
  initlog();

  test_polydata();
  test_structured_grid();
  test_rectilinear_grid();
  test_structured_points();
}
