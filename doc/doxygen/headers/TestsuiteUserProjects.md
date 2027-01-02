# Testsuites in user projects {#TestsuiteUserProjects}

[TOC]

deal.II comes with CMake macros for unit and regression tests. Its own
[testsuite](https://dealii.org/contribute/testsuite/) uses them, and this page
describes how to use them in your project.

<a name="overview"></a>

## Overview

A test runs a program and compares its output with a comparison file. There are two
kinds of tests:

- **A source file** with a `main()` function. It is compiled, linked to deal.II and
  to your own libraries, and run:

  @code{.sh}
  my_test_1.cc
  my_test_1.output
  @endcode

- **A parameter file**. A program of your project is run with the path of this file
  as its only argument:

  @code{.sh}
  my_test_2.prm
  my_test_2.output
  @endcode

  Parameter files can also end in `.json`. If the name ends in `.prm.in` or
  `.json.in`, CMake first replaces all strings <code>\@VARIABLE\@</code> by the
  value of the CMake variable. For example, <code>\@SOURCE_DIR\@</code> becomes the
  directory of the test.

A test passes if the program returns zero and the output matches:

- The comparison uses [numdiff](https://www.nongnu.org/numdiff/), which ignores
  small differences between numbers (1e-6 absolute, 1e-8 relative). Without
  numdiff, the tests are run but their output is not compared.
- The output is everything that the program prints to the screen, including error
  messages. If the program writes a file with the name `output` in its current
  directory, this file is compared instead.

The testsuite also needs bash and Perl.

<a name="examples"></a>
<a name="simple"></a>

## Simple configuration

As an example, we add a test to step-1. The project then has these files:

@code{.sh}
CMakeLists.txt
step-1.cc
tests/CMakeLists.txt
tests/my_test.output
tests/my_test.prm
@endcode

The top-level `CMakeLists.txt` has to call `enable_testing()` and include the
directory `tests`:

@code{.sh}
# CMakeLists.txt

cmake_minimum_required(VERSION 3.16.0)

find_package(deal.II 9.9.0 REQUIRED
  HINTS ${DEAL_II_DIR} ../ ../../ $ENV{DEAL_II_DIR}
  )

set(TARGET step-1)
set(TARGET_SRC step-1.cc)

deal_ii_initialize_cached_variables()
project(${TARGET} CXX)
deal_ii_invoke_autopilot()

enable_testing()
add_subdirectory(tests)
@endcode

In `tests/CMakeLists.txt`, the variable `TEST_TARGET` is the CMake target of the
program to run. The macro `deal_ii_pickup_tests` then defines a test for every
comparison file in this directory:

@code{.sh}
# tests/CMakeLists.txt

set(TEST_TARGET ${TARGET})
deal_ii_pickup_tests()
@endcode

step-1 does not read any parameters and prints two lines. An empty parameter file
and these two lines are therefore enough for a test:

@code{.sh}
$ touch tests/my_test.prm
$ echo "Grid written to grid-1.svg" >  tests/my_test.output
$ echo "Grid written to grid-2.svg" >> tests/my_test.output
@endcode

Configure the project and run the tests with `ctest`:

@code{.sh}
$ cmake .
[...]
$ ctest
Test project .../examples/step-1
    Start 1: test_dependency/step-1.executable
1/2 Test #1: test_dependency/step-1.executable ...   Passed    5.31 sec
    Start 2: tests/my_test.debug
2/2 Test #2: tests/my_test.debug .................   Passed    1.72 sec

100% tests passed, 0 tests failed out of 2
@endcode

The first entry only compiles the program, so that several tests can use it at the
same time.

- Run `cmake .` again after you have added a test.
- `ctest -j8` runs up to eight tests at the same time, `ctest -R my_test` only runs
  tests with a matching name, and `ctest --output-on-failure` shows why a test
  failed.
- Every test runs in its own directory below the build directory, here
  `tests/my_test.debug/serial`. You find the files `output` and `diff` there. If
  the test fails, they are called `failing_output` or `failing_diff`.

@htmlonly <a name="advanced"></a> @endhtmlonly

## Libraries and unit tests

Larger projects often consist of libraries and a main program. In this example, the
project has a library `support` and a program `step`. We want unit tests for the
library, and tests with parameter files for the program:

@code{.sh}
CMakeLists.txt

include/support.h
src/CMakeLists.txt
src/step.cc
src/support.cc

tests/step/CMakeLists.txt
tests/step/my_test_1.prm
tests/step/my_test_1.output

tests/support/CMakeLists.txt
tests/support/my_test_2.cc
tests/support/my_test_2.output
@endcode

The top-level `CMakeLists.txt` finds deal.II, enables testing, and includes the
subdirectories:

@code{.sh}
# top-level CMakeLists.txt

cmake_minimum_required(VERSION 3.16.0)

find_package(deal.II 9.9.0 REQUIRED
  HINTS ${DEAL_II_DIR} ../ ../../ $ENV{DEAL_II_DIR}
  )

deal_ii_initialize_cached_variables()
project(step CXX)
enable_testing()

add_subdirectory(src)
add_subdirectory(tests/step)
add_subdirectory(tests/support)
@endcode

The library and the program are defined in `src/CMakeLists.txt`. With `PUBLIC`,
everything that links to the library also finds its header files:

@code{.sh}
# src/CMakeLists.txt

add_library(support support.cc)
target_include_directories(support PUBLIC ${CMAKE_SOURCE_DIR}/include)
deal_ii_setup_target(support)

add_executable(step step.cc)
deal_ii_setup_target(step)
target_link_libraries(step support)
@endcode

See @ref CMakeUserProjects for details on these commands. The tests for the program
are set up as in the first example:

@code{.sh}
# tests/step/CMakeLists.txt

set(TEST_TARGET step)
deal_ii_pickup_tests()
@endcode

The tests for the library are source files. They are linked to deal.II and to all
libraries in `TEST_LIBRARIES`:

@code{.sh}
# tests/support/CMakeLists.txt

set(TEST_LIBRARIES support)
deal_ii_pickup_tests()
@endcode

If a test in a source file has to read another file, use the preprocessor variable
`SOURCE_DIR`, which contains the directory of the test:

@code{.cpp}
const std::string filename = std::string(SOURCE_DIR) + "/my_test_2.input";
@endcode

<a name="names"></a>

## Variants of a test

The name of the comparison file can contain keywords between the name of the test and
`.output`. They are separated by periods:

| Name | Effect |
|------|--------|
| `test.mpirun=4.output` | run with 4 MPI ranks |
| `test.threads=2.output` | use 2 threads |
| `test.debug.output`, `test.release.output` | only run for this build type |
| `test.with_petsc=on.output` | only run if deal.II is configured with PETSc |
| `test.with_trilinos.geq.14.0.output` | only run with Trilinos 14.0 or later |
| `test.exclusive.output` | do not run other tests at the same time |
| `test.expect=run.output` | the test has to fail when the program runs |
| `test.run_only` | only run the program, do not compare the output |
| `test.output.clang` | alternative output; one of the files has to match |

A test can have several comparison files, for example for different numbers of MPI
ranks. The documentation of the
[testsuite of deal.II](https://dealii.org/contribute/testsuite/) describes the
keywords in detail.

<a name="options"></a>

## Options

Set these variables in `CMakeLists.txt` before you call `deal_ii_pickup_tests`. All
except the first two can also be set on the command line of `cmake` or as environment
variables.

| Variable | Meaning |
|----------|---------|
| `TEST_LIBRARIES` | libraries or targets that tests in source files are linked to |
| `TEST_TARGET` | the program that is run with the parameter files |
| `TEST_TIME_LIMIT` | maximal run time of a test in seconds; 600 by default |
| `TEST_MPI_RANK_LIMIT` | leave out tests with more MPI ranks; 0 (no limit) by default |
| `TEST_THREAD_LIMIT` | leave out tests with more threads; 0 (no limit) by default |
| `TEST_PICKUP_REGEX` | only define tests whose name `directory/test` matches this regular expression |
| `NUMDIFF_DIR` | the directory in which numdiff is installed |

`TEST_LIBRARIES` and `TEST_TARGET` also exist with the suffixes `_DEBUG` and
`_RELEASE`, for settings that only apply to one build type. With the build type
`DebugRelease`, every test is defined twice, once for each library.
