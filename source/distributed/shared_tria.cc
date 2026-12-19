// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2015 - 2025 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#include <deal.II/base/mpi.h>
#include <deal.II/base/mpi.templates.h>
#include <deal.II/base/utilities.h>

#include <deal.II/distributed/shared_tria.h>
#include <deal.II/distributed/tria.h>

#include <deal.II/grid/filtered_iterator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>

#include <deal.II/lac/sparsity_tools.h>

#include <algorithm>
#include <cstdint>
#include <map>
#include <set>
#include <tuple>
#include <type_traits>
#include <vector>


DEAL_II_NAMESPACE_OPEN

#ifdef DEAL_II_WITH_MPI
namespace parallel
{
  namespace shared
  {
    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    Triangulation<dim, spacedim>::Triangulation(
      const MPI_Comm mpi_communicator,
      const typename dealii::Triangulation<dim, spacedim>::MeshSmoothing
                     smooth_grid,
      const bool     allow_artificial_cells,
      const Settings settings)
      : dealii::parallel::TriangulationBase<dim, spacedim>(mpi_communicator,
                                                           smooth_grid,
                                                           false)
      , settings(settings)
      , allow_artificial_cells(allow_artificial_cells)
    {
      const auto partition_settings =
        (partition_zoltan | partition_metis | partition_zorder |
         partition_custom_signal) &
        settings;
      Assert(partition_settings == partition_auto ||
               partition_settings == partition_metis ||
               partition_settings == partition_zoltan ||
               partition_settings == partition_zorder ||
               partition_settings == partition_custom_signal,
             ExcMessage("Settings must contain exactly one type of the active "
                        "cell partitioning scheme."));

      if (settings & construct_multigrid_hierarchy)
        Assert(allow_artificial_cells,
               ExcMessage("construct_multigrid_hierarchy requires "
                          "allow_artificial_cells to be set to true."));
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    bool Triangulation<dim, spacedim>::is_multilevel_hierarchy_constructed()
      const
    {
      return (settings & construct_multigrid_hierarchy);
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::partition()
    {
      if constexpr (running_in_debug_mode())
        {
          // Check that all meshes are the same (or at least have the same
          // total number of active cells):
          const unsigned int max_active_cells =
            Utilities::MPI::max(this->n_active_cells(),
                                this->get_mpi_communicator());
          Assert(
            max_active_cells == this->n_active_cells(),
            ExcMessage(
              "A parallel::shared::Triangulation needs to be refined in the same "
              "way on all processors, but the participating processors don't "
              "agree on the number of active cells."));
        }

      auto partition_settings = (partition_zoltan | partition_metis |
                                 partition_zorder | partition_custom_signal) &
                                settings;
      if (partition_settings == partition_auto)
#  ifdef DEAL_II_TRILINOS_WITH_ZOLTAN
        partition_settings = partition_zoltan;
#  elif defined DEAL_II_WITH_METIS
        partition_settings = partition_metis;
#  else
        partition_settings = partition_zorder;
#  endif

      if (partition_settings == partition_zoltan)
        {
#  ifndef DEAL_II_TRILINOS_WITH_ZOLTAN
          AssertThrow(false,
                      ExcMessage(
                        "Choosing 'partition_zoltan' requires the library "
                        "to be compiled with support for Zoltan! "
                        "Instead, you might use 'partition_auto' to select "
                        "a partitioning algorithm that is supported "
                        "by your current configuration."));
#  else
          GridTools::partition_triangulation(
            this->n_subdomains, *this, SparsityTools::Partitioner::zoltan);
#  endif
        }
      else if (partition_settings == partition_metis)
        {
#  ifndef DEAL_II_WITH_METIS
          AssertThrow(false,
                      ExcMessage(
                        "Choosing 'partition_metis' requires the library "
                        "to be compiled with support for METIS! "
                        "Instead, you might use 'partition_auto' to select "
                        "a partitioning algorithm that is supported "
                        "by your current configuration."));
#  else
          GridTools::partition_triangulation(this->n_subdomains,
                                             *this,
                                             SparsityTools::Partitioner::metis);
#  endif
        }
      else if (partition_settings == partition_zorder)
        {
          GridTools::partition_triangulation_zorder(this->n_subdomains, *this);
        }
      else if (partition_settings == partition_custom_signal)
        {
          // User partitions mesh manually
        }
      else
        {
          AssertThrow(false, ExcInternalError());
        }

      // With artificial cells, data attached to cells is only packed on
      // locally owned cells. Children that are coarsened therefore need to
      // have the same owner. A custom partition has to ensure this itself.
      if (allow_artificial_cells &&
          partition_settings != partition_custom_signal)
        group_siblings();

      // do not partition multigrid levels if user is
      // defining a custom partition
      if ((settings & construct_multigrid_hierarchy) &&
          !(settings & partition_custom_signal))
        dealii::GridTools::partition_multigrid_levels(*this);

      mark_artificial_cells();

      if constexpr (running_in_debug_mode())
        {
          {
            // Assert that each cell is owned by a processor
            const unsigned int n_my_cells = std::count_if(
              this->begin_active(),
              typename Triangulation<dim, spacedim>::active_cell_iterator(
                this->end()),
              [](const auto &i) { return (i.is_locally_owned()); });

            const unsigned int total_cells =
              Utilities::MPI::sum(n_my_cells, this->get_mpi_communicator());
            Assert(total_cells == this->n_active_cells(),
                   ExcMessage("Not all cells are assigned to a processor."));
          }

          // If running with multigrid, assert that each level
          // cell is owned by a processor
          if (settings & construct_multigrid_hierarchy)
            {
              const unsigned int n_my_cells =
                std::count_if(this->begin(), this->end(), [](const auto &i) {
                  return (i.is_locally_owned_on_level());
                });


              const unsigned int total_cells =
                Utilities::MPI::sum(n_my_cells, this->get_mpi_communicator());
              Assert(total_cells == this->n_cells(),
                     ExcMessage("Not all cells are assigned to a processor."));
            }
        }
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::group_siblings()
    {
      // Keep track of the number of active cells owned by each process, so
      // that ties are broken in favor of the process with fewer cells.
      // Otherwise, ties would always be resolved in favor of the process
      // with the lowest rank and the partition would become unbalanced.
      std::vector<unsigned int> n_owned_cells(this->n_subdomains, 0);
      for (const auto &cell : this->active_cell_iterators())
        ++n_owned_cells[cell->subdomain_id()];

      // Sort candidates by the number of children they own (descending),
      // then by the number of cells they own overall (ascending):
      const auto better_owner = [&n_owned_cells](const auto &a, const auto &b) {
        if (a.second != b.second)
          return a.second > b.second;
        if (n_owned_cells[a.first] != n_owned_cells[b.first])
          return n_owned_cells[a.first] < n_owned_cells[b.first];
        return a.first < b.first;
      };

      std::vector<std::pair<types::subdomain_id, unsigned int>> n_children;
      for (const auto &cell : this->cell_iterators())
        {
          const auto children = cell->child_iterators();
          if (cell->is_active() || !std::all_of(children.begin(),
                                                children.end(),
                                                [](const auto &child) {
                                                  return child->is_active();
                                                }))
            continue;

          n_children.clear();
          for (const auto &child : children)
            {
              const auto it =
                std::find_if(n_children.begin(),
                             n_children.end(),
                             [&child](const auto &entry) {
                               return entry.first == child->subdomain_id();
                             });
              if (it == n_children.end())
                n_children.emplace_back(child->subdomain_id(), 1);
              else
                ++it->second;
            }

          const types::subdomain_id owner =
            std::min_element(n_children.begin(), n_children.end(), better_owner)
              ->first;

          for (const auto &child : children)
            {
              --n_owned_cells[child->subdomain_id()];
              ++n_owned_cells[owner];
              child->set_subdomain_id(owner);
            }
        }
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::mark_artificial_cells()
    {
      true_subdomain_ids_of_cells.resize(this->n_active_cells());

      // loop over all cells and mark artificial:
      typename parallel::shared::Triangulation<dim,
                                               spacedim>::active_cell_iterator
        cell = this->begin_active(),
        endc = this->end();

      if (allow_artificial_cells)
        {
          // get active halo layer of (ghost) cells
          // parallel::shared::Triangulation<dim>::
          std::function<bool(
            const typename parallel::shared::Triangulation<dim, spacedim>::
              active_cell_iterator &)>
            predicate = IteratorFilters::SubdomainEqualTo(this->my_subdomain);

          const std::vector<typename parallel::shared::Triangulation<
            dim,
            spacedim>::active_cell_iterator>
            active_halo_layer_vector =
              dealii::GridTools::compute_active_cell_halo_layer(*this,
                                                                predicate);
          std::set<typename parallel::shared::Triangulation<dim, spacedim>::
                     active_cell_iterator>
            active_halo_layer(active_halo_layer_vector.begin(),
                              active_halo_layer_vector.end());

          for (unsigned int index = 0; cell != endc; cell++, index++)
            {
              // store original/true subdomain ids:
              true_subdomain_ids_of_cells[index] = cell->subdomain_id();

              if (cell->is_locally_owned() == false &&
                  active_halo_layer.find(cell) == active_halo_layer.end())
                cell->set_subdomain_id(numbers::artificial_subdomain_id);
            }

          // loop over all cells in multigrid hierarchy and mark artificial:
          if (settings & construct_multigrid_hierarchy)
            {
              true_level_subdomain_ids_of_cells.resize(this->n_levels());

              std::function<bool(
                const typename parallel::shared::Triangulation<dim, spacedim>::
                  cell_iterator &)>
                predicate = IteratorFilters::LocallyOwnedLevelCell();
              for (unsigned int lvl = 0; lvl < this->n_levels(); ++lvl)
                {
                  true_level_subdomain_ids_of_cells[lvl].resize(
                    this->n_cells(lvl));

                  const std::vector<typename parallel::shared::Triangulation<
                    dim,
                    spacedim>::cell_iterator>
                    level_halo_layer_vector =
                      dealii::GridTools::compute_cell_halo_layer_on_level(
                        *this, predicate, lvl);
                  std::set<typename parallel::shared::
                             Triangulation<dim, spacedim>::cell_iterator>
                    level_halo_layer(level_halo_layer_vector.begin(),
                                     level_halo_layer_vector.end());

                  typename parallel::shared::Triangulation<dim, spacedim>::
                    cell_iterator cell = this->begin(lvl),
                                  endc = this->end(lvl);
                  for (unsigned int index = 0; cell != endc; cell++, index++)
                    {
                      // Store true level subdomain IDs before setting
                      // artificial
                      true_level_subdomain_ids_of_cells[lvl][index] =
                        cell->level_subdomain_id();

                      // for active cells, we must have knowledge of level
                      // subdomain ids of all neighbors to our subdomain, not
                      // just neighbors on the same level. if the cells
                      // subdomain id was not set to artitficial above, we will
                      // also keep its level subdomain id since it is either
                      // owned by this processor or in the ghost layer of the
                      // active mesh.
                      if (cell->is_active() &&
                          cell->subdomain_id() !=
                            numbers::artificial_subdomain_id)
                        continue;

                      // we must have knowledge of our parent in the hierarchy
                      if (cell->has_children())
                        {
                          bool keep_cell = false;
                          for (unsigned int c = 0; c < cell->n_children(); ++c)
                            if (cell->child(c)->level_subdomain_id() ==
                                this->my_subdomain)
                              {
                                keep_cell = true;
                                break;
                              }
                          if (keep_cell)
                            continue;
                        }

                      // we must have knowledge of our neighbors on the same
                      // level
                      if (!cell->is_locally_owned_on_level() &&
                          level_halo_layer.find(cell) != level_halo_layer.end())
                        continue;

                      // mark all other cells to artificial
                      cell->set_level_subdomain_id(
                        numbers::artificial_subdomain_id);
                    }
                }
            }
        }
      else
        {
          // just store true subdomain ids
          for (unsigned int index = 0; cell != endc; cell++, index++)
            true_subdomain_ids_of_cells[index] = cell->subdomain_id();
        }
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    bool Triangulation<dim, spacedim>::with_artificial_cells() const
    {
      return allow_artificial_cells;
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    const std::vector<types::subdomain_id>
      &Triangulation<dim, spacedim>::get_true_subdomain_ids_of_cells() const
    {
      return true_subdomain_ids_of_cells;
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    const std::vector<types::subdomain_id>
      &Triangulation<dim, spacedim>::get_true_level_subdomain_ids_of_cells(
        const unsigned int level) const
    {
      Assert(level < true_level_subdomain_ids_of_cells.size(),
             ExcInternalError());
      Assert(true_level_subdomain_ids_of_cells[level].size() ==
               this->n_cells(level),
             ExcInternalError());
      return true_level_subdomain_ids_of_cells[level];
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim,
                       spacedim>::communicate_coarsening_and_refinement_flags()
    {
      // make sure that all refinement/coarsening flags are the same on all
      // processes
      {
        // Obtain the type used to store the different possibilities
        // a cell can be refined. This is a bit awkward because
        // what `cell->refine_flag_set()` returns is a struct
        // type, RefinementCase, which internally stores a
        // std::uint8_t, which actually holds integers of
        // enum type RefinementPossibilities<dim>::Possibilities.
        // In the following, use the actual name of the enum, but
        // make sure that it is in fact a `std::uint8_t` or
        // equally sized type.
        using int_type = std::underlying_type_t<
          typename RefinementPossibilities<dim>::Possibilities>;
        static_assert(sizeof(int_type) == sizeof(std::uint8_t),
                      "Internal type mismatch.");

        std::vector<int_type> refinement_configurations(this->n_active_cells() *
                                                          2,
                                                        int_type(0));
        for (const auto &cell : this->active_cell_iterators())
          if (cell->is_locally_owned())
            {
              refinement_configurations[cell->active_cell_index() * 2 + 0] =
                static_cast<int_type>(cell->refine_flag_set());
              refinement_configurations[cell->active_cell_index() * 2 + 1] =
                static_cast<int_type>(cell->coarsen_flag_set() ? 1 : 0);
            }

        Utilities::MPI::max(refinement_configurations,
                            this->get_mpi_communicator(),
                            refinement_configurations);

        for (const auto &cell : this->active_cell_iterators())
          {
            cell->clear_refine_flag();
            cell->clear_coarsen_flag();

            Assert(
              (refinement_configurations[cell->active_cell_index() * 2 + 0] >
                   0 ?
                 1 :
                 0) +
                  refinement_configurations[cell->active_cell_index() * 2 +
                                            1] <=
                1,
              ExcMessage(
                "Refinement/coarsening flags of cells are not consistent in parallel!"));

            if (refinement_configurations[cell->active_cell_index() * 2 + 0] !=
                0)
              cell->set_refine_flag(RefinementCase<dim>(
                refinement_configurations[cell->active_cell_index() * 2 + 0]));

            if (refinement_configurations[cell->active_cell_index() * 2 + 1] >
                0)
              cell->set_coarsen_flag();
          }
      }
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    bool Triangulation<dim, spacedim>::prepare_coarsening_and_refinement()
    {
      communicate_coarsening_and_refinement_flags();

      return dealii::Triangulation<dim, spacedim>::
        prepare_coarsening_and_refinement();
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::execute_coarsening_and_refinement()
    {
      communicate_coarsening_and_refinement_flags();

      dealii::Triangulation<dim, spacedim>::execute_coarsening_and_refinement();
      partition();
      this->update_number_cache();

      if (allow_artificial_cells &&
          this->cell_attached_data.n_attached_data_sets > 0)
        execute_transfer();
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::execute_transfer()
    {
      auto &serializer = this->data_serializer;

      const unsigned int size_fixed = serializer.sizes_fixed_cumulative.back();
      const bool         variable_size = serializer.variable_size_data_stored;

      // For every receiving process: the levels and indices of the cells,
      // followed by the fixed size data, the sizes of the variable size
      // data, and the variable size data of these cells.
      using Message = std::tuple<std::vector<std::uint8_t>,
                                 std::vector<int>,
                                 std::vector<char>,
                                 std::vector<int>,
                                 std::vector<char>>;
      std::map<unsigned int, Message> messages;

      // local_cell_relations holds the cells packed by this process. For
      // refined cells it holds the first child, for coarsened cells the
      // parent.
      auto data_variable = serializer.src_data_variable.cbegin();
      for (unsigned int i = 0; i < this->local_cell_relations.size(); ++i)
        {
          const auto &[cell, status] = this->local_cell_relations[i];

          std::set<types::subdomain_id> receivers;
          if (status == CellStatus::cell_will_be_refined)
            for (const auto &child : cell->parent()->child_iterators())
              receivers.insert(
                true_subdomain_ids_of_cells[child->active_cell_index()]);
          else if (status != CellStatus::cell_invalid)
            receivers.insert(
              true_subdomain_ids_of_cells[cell->active_cell_index()]);

          const auto data_fixed =
            serializer.src_data_fixed.cbegin() + i * size_fixed;
          const int size_variable =
            variable_size ? serializer.src_sizes_variable[i] : 0;

          for (const auto receiver : receivers)
            {
              auto &[cell_levels, cell_indices, fixed, sizes, data] =
                messages[receiver];
              cell_levels.push_back(cell->level());
              cell_indices.push_back(cell->index());
              fixed.insert(fixed.end(), data_fixed, data_fixed + size_fixed);
              if (variable_size)
                {
                  sizes.push_back(size_variable);
                  data.insert(data.end(),
                              data_variable,
                              data_variable + size_variable);
                }
            }

          data_variable += size_variable;
        }

      const auto received =
        Utilities::MPI::some_to_some(this->get_mpi_communicator(), messages);

      // Rebuild the cell relations and the receive buffers in the order of
      // the received messages. The cell status is part of the fixed size
      // data.
      this->local_cell_relations.clear();
      serializer.dest_data_fixed.clear();
      serializer.dest_sizes_variable.clear();
      serializer.dest_data_variable.clear();
      for (const auto &[sender, message] : received)
        {
          const auto &[cell_levels, cell_indices, fixed, sizes, data] = message;
          for (unsigned int i = 0; i < cell_levels.size(); ++i)
            {
              const cell_iterator cell(this, cell_levels[i], cell_indices[i]);
              this->local_cell_relations.emplace_back(cell,
                                                      CellStatus::cell_invalid);
            }
          serializer.dest_data_fixed.insert(serializer.dest_data_fixed.end(),
                                            fixed.begin(),
                                            fixed.end());
          serializer.dest_sizes_variable.insert(
            serializer.dest_sizes_variable.end(), sizes.begin(), sizes.end());
          serializer.dest_data_variable.insert(
            serializer.dest_data_variable.end(), data.begin(), data.end());
        }

      serializer.unpack_cell_status(this->local_cell_relations);
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::pack_attached_data() const
    {
      auto tria = const_cast<Triangulation<dim, spacedim> *>(this);

      //
      // The function of the base class packs the data of all cells stored
      // in the cell relations. A process can only pack the data of its
      // locally owned cells, so we restrict the cell relations to these
      // cells while packing ...
      //
      tria->local_cell_relations.clear();
      for (const auto &cell : this->active_cell_iterators())
        if (cell->is_locally_owned())
          tria->local_cell_relations.emplace_back(
            cell, CellStatus::cell_will_persist);

      dealii::Triangulation<dim, spacedim>::pack_attached_data();
      tria->update_cell_relations();

      //
      // ... and collect the packed data on the first rank. All other ranks
      // keep nothing. The function that writes the files afterwards then
      // only writes the data of the first rank.
      //
      auto      &serializer = tria->data_serializer;
      const auto buffers    = Utilities::MPI::gather(
        this->get_mpi_communicator(),
        std::make_tuple(std::move(serializer.src_data_fixed),
                        std::move(serializer.src_sizes_variable),
                        std::move(serializer.src_data_variable)));
      serializer.src_data_fixed.clear();
      serializer.src_sizes_variable.clear();
      serializer.src_data_variable.clear();

      if (Utilities::MPI::this_mpi_process(this->get_mpi_communicator()) != 0)
        return;

      //
      // The file stores the data in the order of the active cells. Every
      // rank has packed its cells in this order as well. Let us thus simply
      // walk over all active cells and take the next cell from the buffers
      // of its owner.
      //
      const unsigned int size_fixed = serializer.sizes_fixed_cumulative.back();
      serializer.src_data_fixed.reserve(
        static_cast<std::size_t>(this->n_active_cells()) * size_fixed);

      std::vector<std::size_t> n_cells(buffers.size(), 0);
      std::vector<std::size_t> offset_variable(buffers.size(), 0);
      for (const auto owner : true_subdomain_ids_of_cells)
        {
          const auto &[data_fixed, sizes_variable, data_variable] =
            buffers[owner];

          const auto fixed = data_fixed.cbegin() + n_cells[owner] * size_fixed;
          serializer.src_data_fixed.insert(serializer.src_data_fixed.end(),
                                           fixed,
                                           fixed + size_fixed);

          if (serializer.variable_size_data_stored)
            {
              const int  size = sizes_variable[n_cells[owner]];
              const auto variable =
                data_variable.cbegin() + offset_variable[owner];
              serializer.src_sizes_variable.push_back(size);
              serializer.src_data_variable.insert(
                serializer.src_data_variable.end(), variable, variable + size);
              offset_variable[owner] += size;
            }

          ++n_cells[owner];
        }
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::load(const std::string &file_basename)
    {
      dealii::Triangulation<dim, spacedim>::load(file_basename);
      partition();
      this->update_number_cache();

      //
      // Every process has now read the data of all cells. With artificial
      // cells a process can only unpack the data of its locally owned cells.
      // Unpacking skips cells with an invalid status, so let us simply mark
      // all other cells this way.
      //
      if (allow_artificial_cells)
        for (auto &[cell, status] : this->local_cell_relations)
          if (!cell->is_locally_owned())
            status = CellStatus::cell_invalid;
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::create_triangulation(
      const std::vector<Point<spacedim>> &vertices,
      const std::vector<CellData<dim>>   &cells,
      const SubCellData                  &subcelldata)
    {
      try
        {
          dealii::Triangulation<dim, spacedim>::create_triangulation(
            vertices, cells, subcelldata);
        }
      catch (
        const typename dealii::Triangulation<dim, spacedim>::DistortedCellList
          &)
        {
          // the underlying triangulation should not be checking for distorted
          // cells
          DEAL_II_ASSERT_UNREACHABLE();
        }
      partition();
      this->update_number_cache();
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::create_triangulation(
      const TriangulationDescription::Description<dim, spacedim>
        &construction_data)
    {
      (void)construction_data;

      DEAL_II_ASSERT_UNREACHABLE();
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::copy_triangulation(
      const dealii::Triangulation<dim, spacedim> &other_tria)
    {
      Assert(
        (dynamic_cast<
           const dealii::parallel::DistributedTriangulationBase<dim, spacedim>
             *>(&other_tria) == nullptr),
        ExcMessage(
          "Cannot use this function on parallel::distributed::Triangulation."));

      dealii::parallel::TriangulationBase<dim, spacedim>::copy_triangulation(
        other_tria);
      partition();
      this->update_number_cache();
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    void Triangulation<dim, spacedim>::add_periodicity(
      const std::vector<dealii::GridTools::PeriodicFacePair<cell_iterator>>
        &periodicity_vector)
    {
      dealii::Triangulation<dim, spacedim>::add_periodicity(periodicity_vector);

      if (!allow_artificial_cells)
        return;

      //
      // The purpose of Triangulation::add_periodicity() is to ensure that
      // periodic neighbors become part of the ghost layer (of the current
      // rank). Unfortunately, we might have already marked such cells as
      // artificial during the original call to mark_artificial_cells()
      // which happens early during the call to partition() (and prior to
      // this call to add_periodicity()).
      //
      // Let us simply restore the true subdomain ids and let
      // mark_artificial_cells() reclassify all artificial cells as it can
      // now see periodic neighbors.
      //

      for (const auto &cell : this->active_cell_iterators())
        cell->set_subdomain_id(
          true_subdomain_ids_of_cells[cell->active_cell_index()]);

      if (settings & construct_multigrid_hierarchy)
        for (unsigned int lvl = 0; lvl < this->n_levels(); ++lvl)
          for (const auto &cell : this->cell_iterators_on_level(lvl))
            cell->set_level_subdomain_id(
              true_level_subdomain_ids_of_cells[lvl][cell->index()]);

      mark_artificial_cells();
      this->update_number_cache();
    }
  } // namespace shared
} // namespace parallel

#else

namespace parallel
{
  namespace shared
  {
    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    bool Triangulation<dim, spacedim>::with_artificial_cells() const
    {
      DEAL_II_NOT_IMPLEMENTED();
      return true;
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    bool Triangulation<dim, spacedim>::is_multilevel_hierarchy_constructed()
      const
    {
      return false;
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    const std::vector<unsigned int>
      &Triangulation<dim, spacedim>::get_true_subdomain_ids_of_cells() const
    {
      DEAL_II_NOT_IMPLEMENTED();
      return true_subdomain_ids_of_cells;
    }



    template <int dim, int spacedim>
    DEAL_II_CXX20_REQUIRES((concepts::is_valid_dim_spacedim<dim, spacedim>))
    const std::vector<unsigned int>
      &Triangulation<dim, spacedim>::get_true_level_subdomain_ids_of_cells(
        const unsigned int) const
    {
      DEAL_II_NOT_IMPLEMENTED();
      return true_level_subdomain_ids_of_cells;
    }
  } // namespace shared
} // namespace parallel


#endif


/*-------------- Explicit Instantiations -------------------------------*/
#include "distributed/shared_tria.inst"

DEAL_II_NAMESPACE_CLOSE
