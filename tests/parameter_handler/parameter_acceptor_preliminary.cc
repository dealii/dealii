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

  std::set<types::material_id>         material_ids = {0};
  std::map<types::material_id, double> density;

  ParameterAcceptor params("Materials");
  params.add_preliminary_parameter("Material ids", material_ids);

  params.parse_preliminary_parameters_call_back.connect([&]() {
    for (const auto material_id : material_ids)
      {
        params.enter_subsection("Material " + std::to_string(material_id));
        params.add_parameter("Density", density[material_id]);
        params.leave_subsection();
      }
  });

  ParameterAcceptor::initialize("materials.prm");

  for (const auto &[material_id, value] : density)
    deallog << material_id << ' ' << value << std::endl;
}
