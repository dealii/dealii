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


// Run the example in the ParameterAcceptor documentation.

#include <deal.II/base/parameter_acceptor.h>
#include <deal.II/base/types.h>

#include <fstream>
#include <map>
#include <set>
#include <string>

#include "../tests.h"


struct Materials : ParameterAcceptor
{
  Materials()
    : ParameterAcceptor("/Materials")
  {
    add_preliminary_parameter("Material ids", material_ids);

    parse_preliminary_parameters_call_back.connect([this]() {
      for (const auto id : material_ids)
        {
          enter_subsection("Material " + std::to_string(id));
          add_parameter("Density", density[id]);
          leave_subsection();
        }
    });
  }

  std::set<types::material_id>         material_ids = {0};
  std::map<types::material_id, double> density;
};


int
main()
{
  initlog();
  {
    std::ofstream out("materials.prm");
    out << R"(subsection Materials
  set Material ids = 2, 7

  subsection Material 2
    set Density = 7850
  end

  subsection Material 7
    set Density = 1000
  end
end
)";
  }

  Materials materials;
  ParameterAcceptor::initialize("materials.prm");

  for (const auto &[id, density] : materials.density)
    deallog << id << ' ' << density << std::endl;
}
