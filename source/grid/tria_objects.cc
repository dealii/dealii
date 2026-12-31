// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2006 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#include <deal.II/base/memory_consumption.h>

#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>
#include <deal.II/grid/tria_objects.h>

#include <algorithm>
#include <functional>



DEAL_II_NAMESPACE_OPEN

namespace internal
{
  namespace TriangulationImplementation
  {
    template <int dim, int spacedim>
    typename dealii::Triangulation<dim, spacedim>::raw_hex_iterator
    TriaObjects::next_free_hex(const dealii::Triangulation<dim, spacedim> &tria,
                               const unsigned int level)
    {
      AssertDimension(this->structdim, 3);

      // TODO: Think of a way to ensure that we are using the correct
      // triangulation, i.e. the one containing *this.

      int pos = next_free_pair, last = used.size() - 1;
      for (; pos < last; ++pos)
        if (!used[pos])
          {
            // this should be a pair slot
            Assert(!used[pos + 1], ExcInternalError());
            break;
          }
      if (pos >= last)
        // no free slot
        return tria.end_hex();
      else
        next_free_pair = pos + 2;

      return
        typename dealii::Triangulation<dim, spacedim>::raw_hex_iterator(&tria,
                                                                        level,
                                                                        pos);
    }



    template <int structdim_, int dim, int spacedim>
    dealii::TriaRawIterator<dealii::TriaAccessor<structdim_, dim, spacedim>>
    TriaObjects::next_free_single_object(
      const Triangulation<dim, spacedim> &tria)
    {
      // TODO: Think of a way to ensure that we are using the correct
      // triangulation, i.e. the one containing *this.

      AssertDimension(structdim_, this->structdim);

      int pos = next_free_single, last = used.size() - 1;
      if (!reverse_order_next_free_single)
        {
          // first sweep forward, only use really single slots, do not use
          // pair slots
          for (; pos < last; ++pos)
            if (!used[pos])
              if (used[++pos])
                {
                  // this was a single slot
                  pos -= 1;
                  break;
                }
          if (pos >= last)
            {
              reverse_order_next_free_single = true;
              next_free_single               = used.size() - 1;
              pos                            = used.size() - 1;
            }
          else
            next_free_single = pos + 1;
        }

      if (reverse_order_next_free_single)
        {
          // second sweep, use all slots, even
          // in pairs
          for (; pos >= 0; --pos)
            if (!used[pos])
              break;
          if (pos > 0)
            next_free_single = pos - 1;
          else
            // no valid single object anymore
            return dealii::TriaRawIterator<
              dealii::TriaAccessor<structdim_, dim, spacedim>>(&tria, -1, -1);
        }

      return dealii::TriaRawIterator<
        dealii::TriaAccessor<structdim_, dim, spacedim>>(&tria, 0, pos);
    }



    template <int structdim_, int dim, int spacedim>
    dealii::TriaRawIterator<dealii::TriaAccessor<structdim_, dim, spacedim>>
    TriaObjects::next_free_pair_object(const Triangulation<dim, spacedim> &tria)
    {
      // TODO: Think of a way to ensure that we are using the correct
      // triangulation, i.e. the one containing *this.

      AssertDimension(structdim_, this->structdim);

      int pos = next_free_pair, last = used.size() - 1;
      for (; pos < last; ++pos)
        if (!used[pos])
          if (!used[++pos])
            {
              // this was a pair slot
              pos -= 1;
              break;
            }
      if (pos >= last)
        // no free slot
        return dealii::TriaRawIterator<
          dealii::TriaAccessor<structdim_, dim, spacedim>>(&tria, -1, -1);
      else
        next_free_pair = pos + 2;

      return dealii::TriaRawIterator<
        dealii::TriaAccessor<structdim_, dim, spacedim>>(&tria, 0, pos);
    }



    void
    TriaObjects::allocate(const std::size_t n_objects)
    {
      used.assign(n_objects, true);
      boundary_or_material_id.assign(n_objects, BoundaryOrMaterialId());
      manifold_id.assign(n_objects, -1);
      user_flags.assign(n_objects, false);
      user_data.resize(n_objects);

      // Lines can only be refined in one way so, in that case, we don't need to
      // store a field indicating which type of refinement to use per object
      if (structdim > 1)
        refinement_cases.assign(n_objects, 0);

      // This function is only ever called on level 0: we don't need to allocate
      // children yet
      Assert(children_per_object % 2 == 0, ExcNotImplemented());

      bounding_objects.assign(n_objects * faces_per_object, -1);

      if (structdim <= 2)
        {
          next_free_single               = n_objects - 1;
          next_free_pair                 = 0;
          reverse_order_next_free_single = true;
        }
      else
        {
          next_free_single = next_free_pair = 0;
        }
    }



    void
    TriaObjects::allocate_end(const std::size_t new_objects_in_pairs,
                              const std::size_t new_objects_single,
                              const bool        children_needed)
    {
      if (structdim <= 2)
        {
          Assert(new_objects_in_pairs % 2 == 0, ExcInternalError());

          next_free_single               = 0;
          next_free_pair                 = 0;
          reverse_order_next_free_single = false;

          // count the number of objects, of unused single objects and of
          // unused pairs of objects
          std::size_t n_objects        = 0;
          std::size_t n_unused_pairs   = 0;
          std::size_t n_unused_singles = 0;
          for (std::size_t i = 0; i < used.size(); ++i)
            {
              if (used[i])
                ++n_objects;
              else if (i + 1 < used.size())
                {
                  if (used[i + 1])
                    {
                      ++n_unused_singles;
                      if (next_free_single == 0)
                        next_free_single = i;
                    }
                  else
                    {
                      ++n_unused_pairs;
                      if (next_free_pair == 0)
                        next_free_pair = i;
                      ++i;
                    }
                }
              else
                ++n_unused_singles;
            }
          Assert(n_objects + 2 * n_unused_pairs + n_unused_singles ==
                   used.size(),
                 ExcInternalError());

          // how many single objects are needed in addition to
          // n_unused_objects?
          const std::ptrdiff_t additional_single_objects =
            new_objects_single - n_unused_singles;

          Assert(used.size() + new_objects_in_pairs >= 2 * n_unused_pairs,
                 ExcInternalError());
          std::size_t new_size =
            used.size() + new_objects_in_pairs - 2 * n_unused_pairs;
          if (additional_single_objects > 0)
            new_size += additional_single_objects;

          // only allocate space if necessary
          if (new_size > this->n_objects())
            {
              bounding_objects.reserve(new_size * faces_per_object);
              bounding_objects.insert(bounding_objects.end(),
                                      (new_size - this->n_objects()) *
                                        faces_per_object,
                                      -1);

              used.reserve(new_size);
              used.insert(used.end(), new_size - used.size(), false);

              user_flags.reserve(new_size);
              user_flags.insert(user_flags.end(),
                                new_size - user_flags.size(),
                                false);


              if (structdim > 1)
                {
                  refinement_cases.reserve(new_size);
                  refinement_cases.insert(refinement_cases.end(),
                                          new_size - refinement_cases.size(),
                                          /*RefinementCase::no_refinement=*/0);
                }

              // first reserve, then resize. Otherwise the std library can
              // decide to allocate more entries.
              boundary_or_material_id.reserve(new_size);
              boundary_or_material_id.resize(new_size);

              user_data.reserve(new_size);
              user_data.resize(new_size);

              manifold_id.reserve(new_size);
              manifold_id.insert(manifold_id.end(),
                                 new_size - manifold_id.size(),
                                 numbers::flat_manifold_id);
            }

          if (n_unused_singles == 0)
            {
              next_free_single               = new_size - 1;
              reverse_order_next_free_single = true;
            }
        }
      else
        {
          const auto new_hexes = new_objects_in_pairs;

          const auto new_size =
            new_hexes + std::count(used.begin(), used.end(), true);

          // see above...
          if (new_size > this->n_objects())
            {
              bounding_objects.reserve(new_size * faces_per_object);
              bounding_objects.insert(bounding_objects.end(),
                                      (new_size - this->n_objects()) *
                                        faces_per_object,
                                      -1);

              used.reserve(new_size);
              used.insert(used.end(), new_size - used.size(), false);

              user_flags.reserve(new_size);
              user_flags.insert(user_flags.end(),
                                new_size - user_flags.size(),
                                false);


              // for the following fields, we know exactly how many elements
              // we need, so first reserve then resize (resize itself, at least
              // with some compiler libraries, appears to round up the size it
              // actually reserves)
              boundary_or_material_id.reserve(new_size);
              boundary_or_material_id.resize(new_size);

              manifold_id.reserve(new_size);
              manifold_id.insert(manifold_id.end(),
                                 new_size - manifold_id.size(),
                                 numbers::flat_manifold_id);

              user_data.reserve(new_size);
              user_data.resize(new_size);

              refinement_cases.reserve(new_size);
              refinement_cases.insert(refinement_cases.end(),
                                      new_size - refinement_cases.size(),
                                      /*RefinementCase::no_refinement=*/0);
            }
          next_free_single = next_free_pair = 0;
        }

      if (children_needed || !children.empty())
        {
          const std::size_t n_pairs = children_per_object / 2 * n_objects();
          if (children.size() < n_pairs)
            {
              // reserve first so that we do not allocate more memory than
              // needed
              children.reserve(n_pairs);
              children.resize(n_pairs, -1);
            }
        }
    }



    std::size_t
    TriaObjects::memory_consumption() const
    {
      return (MemoryConsumption::memory_consumption(children) +
              MemoryConsumption::memory_consumption(refinement_cases) +
              MemoryConsumption::memory_consumption(used) +
              MemoryConsumption::memory_consumption(user_flags) +
              boundary_or_material_id.capacity() *
                sizeof(BoundaryOrMaterialId) +
              sizeof(boundary_or_material_id) +
              MemoryConsumption::memory_consumption(manifold_id) +
              user_data.capacity() * sizeof(UserData) + sizeof(user_data) +
              MemoryConsumption::memory_consumption(bounding_objects));
    }



    // explicit instantiations
#ifndef DOXYGEN
#  include "grid/tria_objects.inst"
#endif
  } // namespace TriangulationImplementation
} // namespace internal

DEAL_II_NAMESPACE_CLOSE
