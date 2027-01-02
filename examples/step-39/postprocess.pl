## -----------------------------------------------------------------------------
##
## SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
## Copyright (C) 2010 - 2026 by the deal.II authors
##
## This file is part of the deal.II library.
##
## Detailed license information governing the source code and contributions
## can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
##
## -----------------------------------------------------------------------------

######################################################################
######################################################################
# Postprocess logstream output and create a data file for gnuplot
######################################################################

use strict;

my $step;     # The iteration step in the adaptive loop
my @dofs;     # The number of degrees of freedom in each step
my @error;    # The energy error of the solution
my @l2error;  # The L2-error of the solution
my @estimate; # The a posteriori error estimate
my @steps;    # The number of multigrid iteration steps

my $energy_order = 0.;
my $l2_order = 0.;

while(<>)
{
    $step = $1 if m/Step\s*(\d+)/;
    $dofs[$step] = $1 if m/DoFHandler\s*(\d+)/;
    $error[$step] = $1 if m/energy-error:\s*(\S+)/;
    $l2error[$step] = $1 if m/L2-error:\s*(\S+)/;
    $estimate[$step] = $1 if m/Estimate\s*(\S+)/;
    $steps[$step] = $1 if m/Converged in\s*(\S+) iterations/;
}

print '#step dofs error estimate l2error iterations efficiency order l2order', "\n";

for (my $i=0;$i<=$step;++$i)
{
    if ($i>0)
    {
	my $hlog = -1/2.* log($dofs[$i-1]/$dofs[$i]);
	$energy_order = log($error[$i-1]/$error[$i]) / $hlog;
	$l2_order = log($l2error[$i-1]/$l2error[$i]) / $hlog;
    }
    my $eff = $error[$i]/$estimate[$i];
    printf "%-3d\t%-7d\t%e\t%e\t%e\t%d\t%f\t%f\t%f\n", $i, $dofs[$i], $error[$i], $estimate[$i], $l2error[$i],
    $steps[$i], $eff, $energy_order, $l2_order;
}
