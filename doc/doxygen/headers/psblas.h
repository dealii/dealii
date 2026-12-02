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



/**
 * @defgroup PSCToolkitWrappers PSCToolkitWrappers
 *
 * The classes in this group are wrappers around functionality provided by
 * the <a href="https://psctoolkit.github.io/">PSCToolkit</a> libraries,
 * namely PSBLAS for parallel sparse matrices and vectors, and AMG4PSBLAS for
 * algebraic multigrid preconditioners. They provide a modern object-oriented
 * interface that is compatible with the interfaces of the other linear
 * algebra classes in deal.II. All classes and functions in this group reside
 * in a namespace @p PSCToolkitWrappers.
 *
 * These classes are only available if a PSBLAS installation was detected
 * during configuration of deal.II. The preconditioner classes additionally
 * require an AMG4PSBLAS installation. Refer to the README file for more
 * details about this.
 *
 * @ingroup LAC
 */
