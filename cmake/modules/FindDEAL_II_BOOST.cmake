## -----------------------------------------------------------------------------
##
## SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
## Copyright (C) 2014 - 2025 by the deal.II authors
##
## This file is part of the deal.II library.
##
## Detailed license information governing the source code and contributions
## can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
##
## -----------------------------------------------------------------------------

#
# Try to find the boost libraries
#
# This module exports:
#
#     BOOST_FOUND
#     BOOST_LIBRARIES
#     BOOST_INCLUDE_DIRS
#     BOOST_VERSION
#     BOOST_VERSION_MAJOR
#     BOOST_VERSION_MINOR
#     BOOST_VERSION_SUBMINOR
#

#
# We require at least boost 1.74.
#
set(BOOST_VERSION_REQUIRED 1.74)

set(BOOST_DIR "" CACHE PATH "An optional hint to a BOOST installation")
set_if_empty(BOOST_DIR "$ENV{BOOST_DIR}")

if(NOT "${BOOST_DIR}" STREQUAL "")
  set(BOOST_ROOT "${BOOST_DIR}")
endif()

#
# Prefer static libs if BUILD_SHARED_LIBS=OFF:
#
if(NOT BUILD_SHARED_LIBS)
  set(Boost_USE_STATIC_LIBS TRUE)
endif()

set(Boost_NO_WARN_NEW_VERSIONS TRUE)
if(DEAL_II_WITH_ZLIB)
  find_package(Boost ${BOOST_VERSION_REQUIRED} COMPONENTS
    iostreams serialization
    )
else()
  find_package(Boost ${BOOST_VERSION_REQUIRED} COMPONENTS
    serialization
    )
endif()

if(Boost_FOUND)
  set(BOOST_VERSION_MAJOR "${Boost_MAJOR_VERSION}")
  set(BOOST_VERSION_MINOR "${Boost_MINOR_VERSION}")
  set(BOOST_VERSION_SUBMINOR "${Boost_SUBMINOR_VERSION}")
  set(BOOST_VERSION
    "${BOOST_VERSION_MAJOR}.${BOOST_VERSION_MINOR}.${BOOST_VERSION_SUBMINOR}"
    )

  #
  # Temporary workaround for Boost 1.93.0 (boost_install PR #84):
  # Boost::iostreams emits bare library names "lzma" and "zstd" in its
  # INTERFACE_LINK_LIBRARIES without find_dependency() or full paths. On
  # systems where these libraries are not in the default linker search path
  # (e.g., Homebrew on macOS), linking against Boost::iostreams fails.
  #
  # If Boost::iostreams is a shared library and either bare name appears in
  # INTERFACE_LINK_LIBRARIES but cannot be resolved by the linker, strip it.
  #
  if(TARGET Boost::iostreams)
    get_target_property(_type Boost::iostreams TYPE)
    get_target_property(_libraries Boost::iostreams INTERFACE_LINK_LIBRARIES)
    if("${_type}" STREQUAL "SHARED_LIBRARY" AND _libraries)
      set(_modified FALSE)
      foreach(_lib lzma zstd)
        if("${_lib}" IN_LIST _libraries)
          string(TOUPPER "${_lib}" _lib_upper)
          reset_cmake_required()
          set(CMAKE_REQUIRED_LIBRARIES "${_lib}")
          check_cxx_source_compiles("int main() { return 0; }"
            BOOST_IOSTREAMS_LINKS_${_lib_upper}
            )
          reset_cmake_required()
          if(NOT BOOST_IOSTREAMS_LINKS_${_lib_upper})
            message(STATUS
              "Boost::iostreams lists unresolved library \"${_lib}\" in "
              "INTERFACE_LINK_LIBRARIES; removing it as a workaround."
              )
            list(REMOVE_ITEM _libraries "${_lib}")
            set(_modified TRUE)
          endif()
          unset(_lib_upper)
        endif()
      endforeach()
      if(_modified)
        set_target_properties(Boost::iostreams PROPERTIES
          INTERFACE_LINK_LIBRARIES "${_libraries}"
          )
      endif()
      unset(_modified)
    endif()
    unset(_type)
    unset(_libraries)
  endif()
endif()

process_feature(BOOST
  TARGETS REQUIRED Boost_LIBRARIES
  CLEAR
    Boost_DIR Boost_INCLUDE_DIRS Boost_IOSTREAMS_LIBRARY_DEBUG
    Boost_IOSTREAMS_LIBRARY_RELEASE Boost_LIBRARY_DIR
    Boost_SERIALIZATION_LIBRARY_DEBUG Boost_SERIALIZATION_LIBRARY_RELEASE
    Boost_LIBRARY_DIR_DEBUG Boost_LIBRARY_DIR_RELEASE
    _Boost_COMPONENTS_SEARCHED _Boost_INCLUDE_DIR_LAST
    _Boost_LIBRARY_DIR_LAST _Boost_USE_MULTITHREADED_LAST
    BOOST_IOSTREAMS_LINKS_LZMA
    BOOST_IOSTREAMS_LINKS_ZSTD
    BOOST_IOSTREAMS_USABLE # clean up check in configure_boost.cmake
    BOOST_SERIALIZATION_USABLE # clean up check in configure_boost.cmake
  )
