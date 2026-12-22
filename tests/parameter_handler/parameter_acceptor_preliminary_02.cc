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


// Check default values, strict parsing, and isolation across handlers.

#include <deal.II/base/parameter_acceptor.h>

#include <fstream>
#include <sstream>

#include "../tests.h"


struct Parameters : ParameterAcceptor
{
  explicit Parameters(ParameterHandler &handler)
    : ParameterAcceptor("/Test")
  {
    add_preliminary_parameter(
      "Number", number, "", handler, Patterns::Integer(1, 3));
    parse_preliminary_parameters_call_back.connect(
      [this]() { deallog << "Number " << number << std::endl; });
  }

  int number = 1;
};


int
main()
{
  initlog();
  ParameterHandler handler;
  Parameters       parameters(handler);

  // The global handler has no preliminary entries.
  ParameterAcceptor::initialize();
  ParameterAcceptor::initialize("", "", ParameterHandler::Short, handler);

  const std::string filename = "preliminary.prm";
  {
    std::ofstream out(filename);
    out << "subsection Test\n  set Number = 2\nend\n";
  }
  ParameterAcceptor::initialize(filename, "", ParameterHandler::Short, handler);
  AssertThrow(parameters.number == 2, ExcInternalError());

  std::istringstream invalid("subsection Test\n  set Number = 4\nend\n");
  try
    {
      ParameterAcceptor::initialize(invalid, handler);
      AssertThrow(false, ExcInternalError());
    }
  catch (const ParameterHandler::ExcInvalidEntryForPattern &)
    {
      deallog << "Invalid selector" << std::endl;
    }

  std::istringstream unknown("subsection Test\n  set Unknown = 1\nend\n");
  try
    {
      ParameterAcceptor::initialize(unknown, handler);
      AssertThrow(false, ExcInternalError());
    }
  catch (const ParameterHandler::ExcCannotParseLine &)
    {
      deallog << "Unknown entry" << std::endl;
    }

  ParameterAcceptor::clear();
  std::istringstream empty;
  ParameterAcceptor::initialize(empty, handler);
}
