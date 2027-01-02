## -----------------------------------------------------------------------------
##
## SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
## Copyright (C) 2023 - 2024 by the deal.II authors
##
## This file is part of the deal.II library.
##
## Detailed license information governing the source code and contributions
## can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
##
## -----------------------------------------------------------------------------

#
# strip_known_generator_expressions(<variable>)
#
# Strip an enclosing generator expression from the variable. This macro is
# primarily used in copy_target_properties
#

macro(strip_known_generator_expressions _variable)
  set(_strip_generator_expressions
    "\\$<LINK_ONLY:([^<>]*)>"
    "\\$<\\$<LINK_LANGUAGE:CXX>:([^<>]*)>"
    "\\$<\\$<COMPILE_LANGUAGE:CXX>:([^<>]*)>"
    "\\$<\\$<CONFIG:[^<>]*>:([^<>]*)>"
    )

  set(_strip_previous_value "")
  while(NOT "${${_variable}}" STREQUAL "${_strip_previous_value}")
    set(_strip_previous_value "${${_variable}}")
    foreach(_strip_expression ${_strip_generator_expressions})
      string(REGEX REPLACE ${_strip_expression} "\\1" ${_variable} "${${_variable}}")
    endforeach()
  endwhile()

  unset(_strip_generator_expressions)
  unset(_strip_previous_value)
  unset(_strip_expression)
endmacro()
