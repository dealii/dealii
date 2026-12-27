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


// Test that ParticleHandler::sort_particles_into_subdomains_and_cells() finds
// the new cell of a particle in a strongly sheared mesh. There, the vertex
// closest to a particle does not necessarily belong to the cell the particle
// is in. The function used to search only the cells around the closest vertex
// of the old cell and around the closest vertex of the mesh. It then declared
// a particle lost although it was inside of the mesh.
//
// The mesh has two cells on top of each other, sheared by y += 1.5 x. A
// particle crosses the face between them, from (0.55, 1.75) to (0.55, 1.83).
// The closest vertex to the new location is (1, 1.5), which only belongs to
// the old cell.

#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

#include <deal.II/particles/particle_handler.h>

#include "../tests.h"

template <int dim>
void
test()
{
  std::vector<unsigned int> repetitions(dim, 1);
  repetitions[1] = 2;
  Point<dim> upper_corner;
  for (unsigned int d = 0; d < dim; ++d)
    upper_corner[d] = repetitions[d];

  Triangulation<dim> tria;
  GridGenerator::subdivided_hyper_rectangle(tria,
                                            repetitions,
                                            Point<dim>(),
                                            upper_corner);
  GridTools::transform(
    [](const Point<dim> &p) {
      Point<dim> q = p;
      q[1] += 1.5 * p[0];
      return q;
    },
    tria);

  const MappingQ1<dim>            mapping;
  Particles::ParticleHandler<dim> particle_handler(tria, mapping);

  particle_handler.signals.particle_lost.connect(
    [](const typename Particles::ParticleIterator<dim>         &particle,
       const typename Triangulation<dim>::active_cell_iterator &cell) {
      deallog << "Particle <" << particle->get_id() << "> lost in cell "
              << cell->id() << std::endl;
    });

  Point<dim> start_location, end_location;
  for (unsigned int d = 0; d < dim; ++d)
    start_location[d] = end_location[d] = 0.55;
  start_location[1] = 1.75;
  end_location[1]   = 1.83;

  const auto cell_and_position =
    GridTools::find_active_cell_around_point(mapping, tria, start_location);
  particle_handler.insert_particle(start_location,
                                   cell_and_position.second,
                                   0,
                                   cell_and_position.first);
  particle_handler.update_cached_numbers();

  deallog << "Cell before sort:      "
          << particle_handler.begin()->get_surrounding_cell()->id()
          << std::endl;

  particle_handler.begin()->get_location() = end_location;
  particle_handler.sort_particles_into_subdomains_and_cells();

  deallog << "Particles after sort:  " << particle_handler.n_global_particles()
          << std::endl;
  for (const auto &particle : particle_handler)
    deallog << "Cell after sort:       "
            << particle.get_surrounding_cell()->id() << std::endl
            << "Reference location:    " << particle.get_reference_location()
            << std::endl;
}



int
main()
{
  initlog();

  deallog.push("2d");
  test<2>();
  deallog.pop();
  deallog.push("3d");
  test<3>();
  deallog.pop();
}
