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


// Check internal::CellIdImplementation::child_binary_id() and
// parent_binary_id() against CellId::to_binary() for all levels up to the
// maximal depth that the binary representation supports.

#include <deal.II/grid/cell_id.h>

#include "../tests.h"


template <int dim>
void
test()
{
  const unsigned int n_children = 1u << dim;

  unsigned int n_errors = 0;
  for (unsigned int start = 0; start < n_children; ++start)
    {
      std::vector<std::uint8_t> child_indices;
      CellId::binary_type       binary =
        CellId(17, child_indices).template to_binary<dim>();
      for (unsigned int level = 0; level < 29; ++level)
        {
          const unsigned int c =
            (start + 3 * level + level * level) % n_children;
          child_indices.push_back(c);
          const CellId::binary_type child =
            internal::CellIdImplementation::child_binary_id(binary, level, c);
          if (child != CellId(17, child_indices).template to_binary<dim>())
            ++n_errors;
          if (internal::CellIdImplementation::parent_binary_id(child,
                                                               level + 1) !=
              binary)
            ++n_errors;
          binary = child;
        }
    }
  deallog << "dim " << dim << ": errors: " << n_errors << std::endl;
}



int
main()
{
  initlog();
  test<1>();
  test<2>();
  test<3>();
}
