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


// Check that concurrent registrations keep their absolute section paths and
// that initialize() updates the corresponding objects after both threads
// finish.

#include <deal.II/base/parameter_acceptor.h>

#include <array>
#include <future>
#include <memory>
#include <sstream>
#include <string>

#include "../tests.h"


struct Parameters : public ParameterAcceptor
{
  explicit Parameters(const std::string &section)
    : ParameterAcceptor("/" + section + "/")
  {
    enter_subsection("Data");
    for (unsigned int i = 0; i < values.size(); ++i)
      add_parameter("Value " + std::to_string(i), values[i]);
    leave_subsection();

    // A caller can use the same lock for a group of registrations that
    // includes both add_parameter() and direct access to prm.
    const auto lock = acquire_lock();
    add_parameter("Extra", extra);
    prm.enter_subsection(section);
    prm.add_parameter("Direct", direct);
    prm.leave_subsection();
  }

  std::array<int, 16> values{};
  int                 extra  = 0;
  int                 direct = 0;
};


int
main()
{
  initlog();

  std::promise<void> start;
  const auto         construct =
    [ready = start.get_future().share()](const std::string &section) {
      ready.wait();
      return std::make_unique<Parameters>(section);
    };

  auto first  = std::async(std::launch::async, construct, "First");
  auto second = std::async(std::launch::async, construct, "Second");
  start.set_value();
  const auto a = first.get();
  const auto b = second.get();

  AssertThrow(ParameterAcceptor::prm.get_current_path().empty(),
              ExcInternalError());
  for (unsigned int i = 0; i < a->values.size(); ++i)
    for (const auto &section : {"First", "Second"})
      AssertThrow(ParameterAcceptor::prm.get_integer({section, "Data"},
                                                     "Value " +
                                                       std::to_string(i)) == 0,
                  ExcInternalError());

  std::istringstream input("subsection First\n"
                           "  set Extra = 12\n"
                           "  set Direct = 13\n"
                           "  subsection Data\n"
                           "    set Value 0 = 11\n"
                           "  end\n"
                           "end\n"
                           "subsection Second\n"
                           "  set Extra = 23\n"
                           "  set Direct = 24\n"
                           "  subsection Data\n"
                           "    set Value 0 = 22\n"
                           "  end\n"
                           "end\n");
  ParameterAcceptor::initialize(input);
  for (const auto *parameters : {a.get(), b.get()})
    deallog << parameters->values[0] << ' ' << parameters->extra << ' '
            << parameters->direct << std::endl;
}
