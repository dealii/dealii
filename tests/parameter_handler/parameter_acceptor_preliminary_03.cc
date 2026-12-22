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


// Create a subsection from preliminary parameters. Check that the ordinary
// declarations, actions, and callbacks run exactly once.

#include <deal.II/base/parameter_acceptor.h>

#include <memory>
#include <sstream>

#include "../tests.h"


struct Material : ParameterAcceptor
{
  explicit Material(const std::string &name)
    : ParameterAcceptor("/Materials/" + name)
  {
    add_parameter("Density", density);
    parse_preliminary_parameters_call_back.connect(
      []() { AssertThrow(false, ExcInternalError()); });
    parse_parameters_call_back.connect([this]() { ++parses; });
  }

  double       density = 1.;
  unsigned int parses  = 0;
};


struct Materials : ParameterAcceptor
{
  Materials()
    : ParameterAcceptor("/Materials")
  {
    enter_subsection("Selection");
    add_preliminary_parameter("Name", name);
    add_preliminary_parameter("Enabled", enabled);
    leave_subsection();

    parse_preliminary_parameters_call_back.connect([this]() {
      AssertThrow(prm.get_current_path().empty(), ExcInternalError());
      ++preliminary_parses;
      if (enabled)
        material = std::make_unique<Material>(name);
    });
    parse_parameters_call_back.connect([this]() { ++parses; });
  }

  void
  declare_parameters(ParameterHandler &handler) override
  {
    ++declarations;
    handler.declare_entry("Value", "0");
    handler.add_action(
      "Value", [this](const std::string &) { ++actions; }, false);
  }

  std::string               name    = "Default";
  bool                      enabled = false;
  std::unique_ptr<Material> material;
  unsigned int              preliminary_parses = 0;
  unsigned int              declarations       = 0;
  unsigned int              actions            = 0;
  unsigned int              parses             = 0;
};


int
main()
{
  initlog();
  Materials          materials;
  std::istringstream input("subsection Materials\n"
                           "  subsection Steel\n"
                           "    set Density = 7850\n"
                           "  end\n"
                           "  set Value = 42\n"
                           "  subsection Selection\n"
                           "    set Name = Steel\n"
                           "    set Enabled = true\n"
                           "  end\n"
                           "end\n");
  ParameterAcceptor::initialize(input);

  AssertThrow(materials.material != nullptr, ExcInternalError());
  deallog << materials.name << ' ' << materials.material->density << std::endl;
  deallog << materials.preliminary_parses << ' ' << materials.declarations
          << ' ' << materials.actions << ' ' << materials.parses << ' '
          << materials.material->parses << std::endl;
}
