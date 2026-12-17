// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 1998 - 2018 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#ifndef dealii_magic_numbers_h
#define dealii_magic_numbers_h

#include <deal.II/base/config.h>

DEAL_II_NAMESPACE_OPEN

// This is a list of magic numbers used throughout the library.
// They are collected in one file to avoid double usage.
// Naming convention: all names have to start with the sequence
// "mn_" denoting a magic number, then the library part follows
// (e.g. "tria_" or "dof_") and finally the purpose.

inline const unsigned int mn_tria_refine_flags_begin     = 0xa000;
inline const unsigned int mn_tria_refine_flags_end       = 0xa001;
inline const unsigned int mn_tria_coarsen_flags_begin    = 0xa010;
inline const unsigned int mn_tria_coarsen_flags_end      = 0xa011;
inline const unsigned int mn_tria_line_user_flags_begin  = 0xa100;
inline const unsigned int mn_tria_line_user_flags_end    = 0xa101;
inline const unsigned int mn_tria_quad_user_flags_begin  = 0xa110;
inline const unsigned int mn_tria_quad_user_flags_end    = 0xa111;
inline const unsigned int mn_tria_hex_user_flags_begin   = 0xa112;
inline const unsigned int mn_tria_hex_user_flags_end     = 0xa113;
inline const unsigned int mn_persistent_tria_flags_begin = 0xa200;
inline const unsigned int mn_persistent_tria_flags_end   = 0xa201;


DEAL_II_NAMESPACE_CLOSE

#endif
