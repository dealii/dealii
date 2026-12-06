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


// This file is included in the global module fragment of boost.ccm, before
// any other BOOST header.
//
// GCC 16 crashes ("internal compiler error: Segmentation fault") when a
// module unit that imports dealii.external.boost instantiates
// boost::detail::variant::has_result_type<T>: the primary template has a
// member "typedef struct { char array[2]; } no;", and GCC fails to
// instantiate this unnamed struct from an imported template. This happens
// for every boost::apply_visitor() call, for example in the rtree visitors.
// Replace the primary template by a partial specialization that matches every
// type, computes the same value, and has no unnamed struct. It has to be
// declared before any other BOOST header instantiates the primary template.

#ifndef dealii_module_boost_has_result_type_h
#define dealii_module_boost_has_result_type_h

#include <boost/variant/detail/has_result_type.hpp>

#if defined(__GNUC__) && !defined(__clang__)
namespace boost::detail::variant
{
  template <typename T>
    requires true
  struct has_result_type<T>
  {
    static constexpr bool value = requires { typename T::result_type; };
  };
} // namespace boost::detail::variant
#endif

#endif
