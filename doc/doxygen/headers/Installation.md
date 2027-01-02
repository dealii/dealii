# Installing deal.II {#Installation}

[TOC]

This page describes how to compile this version of deal.II. In many cases you do not
have to: [packages, Docker images, and other ways to install deal.II](https://dealii.org/install/)
are listed on the website.

<a name="prerequisites"></a>
<a name="supported"></a>
<a name="additional-software"></a>

## Requirements

- A compiler that supports C++17. We regularly test GCC, Clang (also as part of Xcode
  on macOS), the Intel compiler, and Microsoft Visual Studio.
- CMake 3.16 or later.
- GNU make, Ninja, or another build tool that CMake supports.

All other libraries are optional; see @ref ExternalLibraries.

<a name="installation"></a>
<a name="unpacking"></a>
<a name="configuration"></a>

## Configuring, compiling, and installing

Unpack the source code, then run the following commands. The installation directory
must not be the directory with the source code.

@code{.sh}
tar xf dealii-X.Y.Z.tar.gz
mkdir build
cd build
cmake -DCMAKE_INSTALL_PREFIX=/path/to/install/dir ../dealii-X.Y.Z
make --jobs=4 install
make test
@endcode

This takes between a few minutes and an hour. Use one job for each processor core.
`make test` runs a few consistency checks, in parallel by itself.

- If the compiler stops with an internal compiler error or a segmentation fault, it
  has probably run out of memory. Run `make install` again with fewer jobs.
- Keep the source code. When an assertion fails in your program, you will want to look
  at the place in the library that triggered it. You can delete the build directory
  unless you plan to change deal.II.
- To change the configuration later, call `cmake` again in the same build directory.
  See @ref ConfigurationOptions for the details.

If you are new to deal.II, continue with the @ref Tutorial "tutorial". For your own
projects, see @ref CMakeUserProjects.

### Debug and optimized mode

These commands build two variants of the library:

- **Debug mode** contains information for debuggers and checks the arguments of almost
  all functions. In our experience, these checks find more than ninety percent of all
  errors right away, with the file name and line number of the problem. With GCC, this
  mode uses the flag `-Og`. If the debugger reports variables as optimized out,
  configure deal.II with `-DDEAL_II_HAVE_FLAG_Og=false` to use `-O0` instead.
- **Optimized mode** has no such checks. Programs run between 2 and 10 times faster.
  Use it once you know that your program works.

<a name="configuration-options"></a>
<a name="optional-compilation"></a>
<a name="optional"></a>

## Common options

Pass these options to `cmake`. @ref ConfigurationOptions describes all of them.

| Option | Effect |
|--------|--------|
| `-DDEAL_II_WITH_FOO=ON` or `OFF` | require or disable the library or feature `FOO` |
| `-DFOO_DIR=/path/to/foo` | use the library `FOO` from this directory |
| `-DDEAL_II_WITH_MPI=ON` | parallel computations with MPI; needs MPI 3.0 or later |
| `-DDEAL_II_WITH_TBB=OFF` | do not use the Threading Building Blocks |
| `-DDEAL_II_WITH_64BIT_INDICES=ON` | more than about four billion cells or unknowns, see @ref GlobalDoFIndex |
| `-DDEAL_II_UNITY_BUILD=ON` | compile a few large files instead of many small ones |

<a name="optional-software"></a>
@htmlonly <a name="trilinos"></a><a name="umfpack"></a> @endhtmlonly

### Optional libraries

By default, `cmake` enables all external libraries that it finds in the usual places.
See @ref ExternalLibraries for the list and for the required versions.

<a name="documentation"></a>

## Building the documentation

This needs Perl 5, [doxygen](https://www.doxygen.org/), and `dot` from
[Graphviz](https://graphviz.org/). Doxygen can take 15 to 20 minutes, without any
output during that time.

@code{.sh}
cmake -DDEAL_II_COMPONENT_DOCUMENTATION=ON -DCMAKE_INSTALL_PREFIX=/path/to/install/dir ../dealii-X.Y.Z
make documentation
make install
@endcode

- The documentation loads many images from dealii.org. To use it offline, run
  `contrib/utilities/makeofflinedoc.sh` in the directory `doc/doxygen/deal.II` of the
  installation. It downloads all images.
- Formulas are images by default. With `-DDEAL_II_DOXYGEN_USE_MATHJAX=ON`, the browser
  renders them with MathJax. Add `-DDEAL_II_DOXYGEN_USE_ONLINE_MATHJAX=OFF` to use a
  local copy of MathJax.
