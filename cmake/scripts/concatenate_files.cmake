## -----------------------------------------------------------------------------
##
## SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
## Copyright (C) 2026 by the deal.II authors
##
## This file is part of the deal.II library.
##
## Detailed license information governing the source code and contributions
## can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
##
## -----------------------------------------------------------------------------

#
# Concatenate files into an output file:
#
#   cmake -DOUT=<output file> -P concatenate_files.cmake -- <file> [<file>...]
#
# Use this in custom commands instead of "cmake -E cat <files> > <output>".
# With CTEST_USE_LAUNCHERS ctest scans the stdout of every command for
# warnings, and would report matching text in the files on CDash.
#

if(NOT DEFINED OUT)
  message(FATAL_ERROR "concatenate_files.cmake: OUT is not set")
endif()

set(_content "")
set(_found_separator FALSE)
math(EXPR _last "${CMAKE_ARGC} - 1")
foreach(_i RANGE ${_last})
  if(_found_separator)
    file(READ "${CMAKE_ARGV${_i}}" _file_content)
    string(APPEND _content "${_file_content}")
  elseif("${CMAKE_ARGV${_i}}" STREQUAL "--")
    set(_found_separator TRUE)
  endif()
endforeach()

file(WRITE "${OUT}" "${_content}")
