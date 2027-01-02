# Debugging with GDB {#DebuggingWithGDB}

[TOC]

deal.II comes with a simple set of pretty-printers
that provide descriptions to GDB (the GNU debugger) on how to usefully
print deal.II objects. For example, without
pretty-printing, GDB prints points as

@code{.sh}
(gdb) print point
$1 = {<dealii::Tensor<1, 2, double>> = {static dimension = <optimized out>,
static rank = <optimized out>, static n_independent_components = <optimized out>, values = {{
static dimension = <optimized out>, static rank = <optimized out>,
static n_independent_components = <optimized out>, value = 0}, {
static dimension = <optimized out>, static rank = <optimized out>,
static n_independent_components = <optimized out>, value = 0}}}, <No data fields>}
@endcode

but with pretty-printing enabled GDB prints

@code{.sh}
(gdb) print point
$1 = {0, 0}
@endcode

which is much easier to read.

## Setting up GDB

If you do not have a file `~/.gdbinit` yet, copy the pretty-printers from the source
directory of deal.II to this place:

@code{.sh}
cp contrib/utilities/dotgdbinit.py ~/.gdbinit
@endcode

If you already have this file, for example because you use the pretty-printers of
other projects as well, copy the pretty-printers to a separate file:

@code{.sh}
mkdir -p ~/.gdbscripts
cp contrib/utilities/dotgdbinit.py ~/.gdbscripts/dealii.gdb
@endcode

Then add the following line to `~/.gdbinit`:

@code{.sh}
source ~/.gdbscripts/dealii.gdb
@endcode

The new name must not end in `.py`. The file contains GDB commands around the Python
code, and GDB would otherwise read all of it as Python.
