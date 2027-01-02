# CMake in user projects {#CMakeUserProjects}

[TOC]

`cmake` is controlled by input files that by convention are
called `CMakeLists.txt`, listing both configuration commands
as well as dependencies between source files and targets.
This page presents some `CMakeLists.txt` examples for
potential use in your projects. There are three ways to use deal.II:

- the macro <a href="#cmakesimple">`deal_ii_setup_target`</a> sets up your targets with the
  compiler and the flags of deal.II,
- the [CMake targets](#cmaketargets) of deal.II work like those of any other
  library; use them if your project has its own compiler setup or uses several
  libraries,
- the ["autopilot"](#cmakeauto) is what the tutorial programs use.

(A detailed description of the
deal.II project configuration is given in the
page about [configuration options](@ref ConfigurationOptions).)

<a name="cmakesimple"></a>

## Simple CMakeLists.txt

In this section, we start out with a minimal `CMakeLists.txt`
based on the `deal_ii_setup_target` macro. This method gives
full control of what's happening and is easily extensible to more complex
projects, as exemplified in the subsections here and later in the section
on [advanced topics](#cmakeadvanced). Here is a full example:

@code{.sh}
cmake_minimum_required(VERSION 3.16.0)

find_package(deal.II 9.9.0 REQUIRED
  HINTS ${DEAL_II_DIR} ../ ../../ $ENV{DEAL_II_DIR}
  )
deal_ii_initialize_cached_variables()

project(myproject)

add_executable(mycode mycode.cc)
deal_ii_setup_target(mycode)
@endcode

The first line of this code makes sure that a sufficiently high
version of CMake is installed. 3.16.0 is the minimal version required
to set up deal.II, therefore it is safe to use this
number here.

Next, we find our deal.II installation with the help of the
`find_package` command. In this case requiring at least
version 9.9.0. The `HINTS` are a list of directories where the
install directory of deal.II is likely to be found. First, the location
possibly defined in the CMake variable `DEAL_II_DIR` is
considered. After that, we check whether we are in a subdirectory (first
and second level) of the deal.II installation and otherwise use the
environment variable `DEAL_II_DIR`. If all of these hints fail
the default system locations `/usr/` and
`/usr/local/` are considered. The list after
`HINTS` can be changed according to your preferences.

After finding the deal.II project, we fetch a set of cached variables
with the
<a href="#cmakeadvanced.cached_variables">`deal_ii_initialize_cached_variables`</a> macro. You
can inspect these for instance with `ccmake`.

Every `CMakeLists.txt` must contain a project definition,
which we do next.

Finally, the last two lines define the executable that is to be produced
and its source code. The
<a href="#cmakeadvanced.setup_target">`deal_ii_setup_target`</a> macro will set up necessary include
directories, compile flags, compile definitions, link flags and the link
interface.

<a name="cmakesimple.multiple"></a>

### Adding multiple executable targets

In order to specify multiple executable targets, simply repeat
the last two lines of the simple `CMakeLists.txt`:

@code{.sh}
add_executable(mycode2 mycode2.cc)
deal_ii_setup_target(mycode2)

add_executable(mycode3 mycode3.cc)
deal_ii_setup_target(mycode3)
@endcode

If the list gets longer, consider using
a <a href="#cmakeadvanced.foreach">loop</a>, possibly
with <a href="#cmakeadvanced.globs">GLOB</a>.

<a name="cmakesimple.libs"></a>

### Adding libraries and common source files

Adding a library is as simple as adding an executable target. We
specify the library name and then have to tell cmake that the
executables depend on it. The code in the simple file below the
project definition accordingly changes for instance to:

@code{.sh}
add_library(mylib libsrc1.cc libsrc2.cc libsrc3.cc)
deal_ii_setup_target(mylib)

add_executable(mycode mycode.cc)
deal_ii_setup_target(mycode)
target_link_libraries(mycode mylib)
@endcode

When you have <a href="#cmakesimple.multiple">multiple targets</a>,
repeat the last line of code for each of them. Accordingly,
a <a href="#cmakeadvanced.foreach">loop</a> becomes even more
attractive.

If you only have a single file or few files with common source
code, an alternative to creating a library might be the option:

@code{.sh}
add_executable(mycode mycode.cc common.cc)
deal_ii_setup_target(mycode)

add_executable(mycode2 mycode2.cc common.cc)
deal_ii_setup_target(mycode2)
@endcode

You should be aware though that in this case `common.cc` will
be compiled for each target, not only once. If you want to avoid this and
still don't want to use a shared library or static archive, another option
is to create an `OBJECT` "library":

@code{.sh}
add_library(common OBJECT common.cc)
deal_ii_setup_target(common)

add_executable(mycode mycode.cc $<TARGET_OBJECTS:common>)
deal_ii_setup_target(mycode)

add_executable(mycode2 mycode2.cc $<TARGET_OBJECTS:common>)
deal_ii_setup_target(mycode2)
@endcode

This will compile `common.cc` once for the object target
`common` and link the resulting object file into the two
executables.

<a name="cmakesimple.build_type"></a>

### Switching build types

The build type is controlled via the variable
`CMAKE_BUILD_TYPE`. If it is set to `Debug`
executables and libraries specified in your `CMakeLists.txt`
file will be compiled in debug mode and linked against the debug version of
the deal.II library. Contrary, `Release` will build in optimized
mode and link against the optimized release version of deal.II. You can set
`CMAKE_BUILD_TYPE` with the help of `ccmake` or via
`cmake` on the command line:

@code{.sh}
$ cmake -DCMAKE_BUILD_TYPE="Debug" .

$ cmake -DCMAKE_BUILD_TYPE="Release" .
@endcode

Alternatively, you can specify custom targets to switch the build type and
compile automatically:

@code{.sh}
add_custom_target(debug
  COMMAND ${CMAKE_COMMAND} -DCMAKE_BUILD_TYPE=Debug ${CMAKE_SOURCE_DIR}
  COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target all
  COMMENT "Switch CMAKE_BUILD_TYPE to Debug"
  )

add_custom_target(release
  COMMAND ${CMAKE_COMMAND} -DCMAKE_BUILD_TYPE=Release ${CMAKE_SOURCE_DIR}
  COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target all
  COMMENT "Switch CMAKE_BUILD_TYPE to Release"
  )
@endcode

With that, switching the build type and compiling the project can be done
very conveniently via:

@code{.sh}
$ make debug

$ make release
@endcode

<a name="cmakesimple.run"></a>

### Adding a "run" target

If you wish to have a "run" target for make, like in the deal.II
tutorial, specify one this way (obviously, a single "run" target can only
run a single executable):

@code{.sh}
add_custom_target(run COMMAND mycode
  COMMENT "Run with ${CMAKE_BUILD_TYPE} configuration"
  )
@endcode

<a name="cmaketargets"></a>

## Using the targets of deal.II

deal.II exports CMake targets. A target contains the include directories, the
compile definitions, the required C++ standard, and all libraries that deal.II
depends on. Your project only has to link to it:

@code{.sh}
cmake_minimum_required(VERSION 3.16.0)
project(myproject CXX)

find_package(deal.II 9.9.0 REQUIRED HINTS ${DEAL_II_DIR} $ENV{DEAL_II_DIR})

add_executable(mycode mycode.cc)
target_link_libraries(mycode PRIVATE dealii::dealii)
@endcode

Here, `find_package` comes after `project`. Configure the project with the
compiler that deal.II was compiled with, and choose a build type:

@code{.sh}
cmake -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release ..
@endcode

There are three targets:

| Target | Library | Compiler and linker flags of deal.II |
|--------|---------|--------------------------------------|
| `dealii::dealii` | debug or release, depending on the build type | yes |
| `dealii::dealii_debug` | debug | no |
| `dealii::dealii_release` | release | no |

- `dealii::dealii` needs the build type `Debug` or `Release`. With any other
  build type, or none, it does not link to a library, and the compiler does not
  find the header files. It also works with generators for several build types,
  for example `cmake -G "Ninja Multi-Config"`.
- With `dealii::dealii_debug` and `dealii::dealii_release`, you choose all flags
  yourself, including those for optimization and vectorization. To switch between
  them, use

  @code{.sh}
  target_link_libraries(mycode PRIVATE
    $<IF:$<CONFIG:Debug>,dealii::dealii_debug,dealii::dealii_release>)
  @endcode

- A target only exists if deal.II was compiled with this build type.
- The targets contain flags for the compiler of deal.II. Another compiler may
  reject them. To take over the compiler and the build type automatically, call
  `find_package(deal.II)` and
  <a href="#cmakeadvanced.cached_variables">`deal_ii_initialize_cached_variables`</a>
  before `project`, and `find_package(deal.II)` again after it.

If your own library uses deal.II in its header files, link it with `PUBLIC`. All
programs that link to your library then also get deal.II:

@code{.sh}
add_library(mylib source/mylib.cc)
target_include_directories(mylib PUBLIC include)
target_link_libraries(mylib PUBLIC dealii::dealii)

add_executable(mycode source/mycode.cc)
target_link_libraries(mycode PRIVATE mylib)
@endcode

**Note:** `deal_ii_setup_target` calls `target_link_libraries` without `PRIVATE`
or `PUBLIC`, and CMake does not allow both forms for the same target. For a target
that you set up with this macro, leave out the keyword in your own calls as well.

<a name="cmakeadvanced"></a>

## Advanced `CMakeLists.txt`

This section covers some advanced topics for a user
`CMakeLists.txt` file.

<a name="cmakeadvanced.layout"></a>

### Source directory layout

For complex projects it is desirable to organize source code and header
files in subdirectories. Assume the following project structure with a
library "mylib" and an executable "mycode":

@code{.sh}
mylib/source/*.cc
mylib/include/*.h

mycode/source/*.cc
mycode/include/*.h
@endcode

In this case the top level `CMakeLists.txt` file may be:

@code{.sh}
# top level CMakeLists.txt
cmake_minimum_required(VERSION 3.16.0)
find_package(deal.II 9.9.0 REQUIRED)

deal_ii_initialize_cached_variables()
project(myproject)

add_subdirectory(mylib)
add_subdirectory(mycode)
@endcode

The `add_subdirectory` statement will include the CMakeLists.txt
file in the specified subdirectory. In our case:

@code{.sh}
# mylib/CMakeLists.txt

add_library(mylib
  source/mylib1.cc
  source/mylib2.cc
  )
target_include_directories(mylib PUBLIC include)
deal_ii_setup_target(mylib)
@endcode

`PUBLIC` adds the directory `include` to `mylib` and to every target that links to
it. The configuration file for the executable therefore only needs its own include
directory:

@code{.sh}
# mycode/CMakeLists.txt

add_executable(mycode source/mycode.cc)
target_include_directories(mycode PRIVATE include)
deal_ii_setup_target(mycode)

target_link_libraries(mycode mylib)
@endcode

Please note that variables set in a `CMakeLists.txt` file are only visible in the
current directory and in its subdirectories. Targets are visible everywhere.

CMake defines the following variables for access to important directories:

@code{.sh}
CMAKE_SOURCE_DIR
  - the source directory (i.e. the directory of the top level
    CMakeLists.txt file)

CMAKE_BINARY_DIR
  - the (top level) build directory

CMAKE_CURRENT_SOURCE_DIR
  - the current source directory, i.e. location of the currently processed
    CMakeLists.txt file (top level or included via ADD_SUBDIRECTORY)

CMAKE_CURRENT_BINARY_DIR
  - the build (sub)directory corresponding to CMAKE_CURRENT_SOURCE_DIR
@endcode

<a name="cmakeadvanced.control"></a>

### Control statements

Control statements in CMake take the following form:

@code{.sh}
if(<expression>)
  ...
endif()
@endcode

or in long form:

@code{.sh}
if(<expression1>)
  ...
elseif(<expression2>)
  ...
else()
  ...
endif()
@endcode

Please note the (somehow uncommon) empty, opening and closing brackets
behind `else()` and `endif()`.
`<expression>` can take a multitude of different forms,
have a look at the
[CMake documentation](https://cmake.org/documentation) for a
complete list. Important examples are:

@code{.sh}
if(${variable})
  - the body will be evaluated if the variable "variable" is defined and
    synonymous to true, e.g. 1, TRUE, ON, YES (modulo case insensitivity)

if(variable MATCHES <regular expression>)
  - the body will be evaluated if the variable "variable" is defined and
    matches the specified regular expression

if("${variable}" STREQUAL "foobar")
  - the body will be evaluated if both strings are equal. Note that
    "${variable}" will be replaced by the content of the (string)
    variable "variable"
@endcode

An expression can be negated by prefixing `NOT`:

@code{.sh}
if(NOT <expression>)
  ...
endif()
@endcode

<a name="cmakeadvanced.foreach"></a>

Loops are implemented with the help of `while` and
`foreach` statements. The former takes the same
`<expression>` as the `if` statement:

@code{.sh}
while(<expression>)
  ...
endwhile()
@endcode

Given a variable `list` containing a list, the individual
elements `element` can be accessed with a `foreach`
statement:

@code{.sh}
foreach(element ${list})
  ...
endforeach()
@endcode

Note: It is also possible to specify the list directly:

@code{.sh}
foreach(element foo bar baz)
  # The variable element will iterate through foo, bar and baz.
endforeach()
@endcode

<a name="cmakeadvanced.globs"></a>

### File globs

A very common task is to pick up a list of source files from a
directory. You can either manage a list of source files in
`CMakeLists.txt` by hand, e.g. by manually updating all source
files for a given target, or you can use a glob to automate this process.
The following example will pick up every source file under
`SOURCE_DIR/source/` and add it to an executable:

@code{.sh}
file(GLOB sources ${CMAKE_SOURCE_DIR}/source/*.cc)
add_executable(mycode ${sources})
@endcode

CMake does not notice when a source file is added or removed. Either run `cmake .`
again by hand, or write `file(GLOB sources CONFIGURE_DEPENDS ...)`, which checks
the list of files in every build.

<a name="cmakeadvanced.setup_target"></a>

### `deal_ii_setup_target` revisited

The `deal_ii_setup_target` macro links a target to `dealii::dealii_debug` or
`dealii::dealii_release` and adds the warning, compiler, and linker flags of
deal.II to it. These flags only apply to the target itself, not to other targets
that link to it.

The macro chooses the library by the build type, which has to be `Debug` or
`Release`. Instead, you can add the argument `DEBUG` or `RELEASE` after the name of
the target. With the build type `DebugRelease`, this argument is required. If
deal.II was only compiled in release mode, the macro uses the release library for
`DEBUG` as well.

The flags come after those in `CMAKE_CXX_FLAGS` and therefore take precedence. To
change them, modify one of the following variables between `find_package` and
`deal_ii_setup_target`:

@code{.sh}
DEAL_II_WARNING_FLAGS
DEAL_II_CXX_FLAGS
DEAL_II_CXX_FLAGS_DEBUG
DEAL_II_CXX_FLAGS_RELEASE
DEAL_II_LINKER_FLAGS
DEAL_II_LINKER_FLAGS_DEBUG
DEAL_II_LINKER_FLAGS_RELEASE
@endcode

<a name="cmakeadvanced.cached_variables"></a>

### `deal_ii_initialize_cached_variables` revisited

The `deal_ii_initialize_cached_variables` macro is responsible
for setting up cached variables and has to be invoked before the
`project` call:

@code{.sh}
find_package(deal.II 9.9.0 REQUIRED)

deal_ii_initialize_cached_variables()

project(myproject)
@endcode

If `CMAKE_BUILD_TYPE` is not set, the macro sets it to `Debug`, or to `Release` if
deal.II was only compiled in release mode. It also replaces a build type that the
deal.II installation does not support.

Furthermore, this macro sets the C++ compiler to the one used for compiling
the deal.II library. The variables `CMAKE_CXX_FLAGS`,
`CMAKE_CXX_FLAGS_DEBUG`, and
`CMAKE_CXX_FLAGS_RELEASE` will be initialized with the empty
string.

Note: If you wish to override the flags set by the
`deal_ii_setup_target` macro you have to override the
corresponding `DEAL_II_*` variable instead. See the
documentation of <a href="#cmakeadvanced.setup_target">`deal_ii_setup_target`</a>
for further details.

<a name="cmakeadvanced.properties"></a>

### Customizing include directories and compile definitions

Add include directories and compile definitions to the target that needs them:

@code{.sh}
add_executable(mycode mycode.cc)
target_include_directories(mycode PRIVATE include1 include2)
target_compile_definitions(mycode PRIVATE FOO BAR="BAZ")
@endcode

Use `PUBLIC` instead of `PRIVATE` for a library if the programs that link to it
need them as well. See the [CMake documentation](https://cmake.org/documentation/)
for further details.

<a name="cmakeadvanced.external_libraries"></a>

### External libraries

For external libraries that provide a CMake project configuration or where
a CMake find module is available, including this external library in your
project is more or less straightforward. E.g. to require an external
project "foo" at least of version 8.0 write:

@code{.sh}
find_package(foo 8.0 REQUIRED)
@endcode

Alternatively, the version number and `REQUIRED` keyword can be omitted. Most
libraries define a target that you can link to. The documentation of the library
tells you its name:

@code{.sh}
add_executable(mycode mycode.cc)
deal_ii_setup_target(mycode)

target_link_libraries(mycode foo::foo)
@endcode

Older libraries define variables like `FOO_INCLUDE_DIRS` and `FOO_LIBRARIES`
instead:

@code{.sh}
target_include_directories(mycode PRIVATE ${FOO_INCLUDE_DIRS})
target_link_libraries(mycode ${FOO_LIBRARIES})
@endcode

Libraries that deal.II itself was configured with are already part of its targets.

<a name="cmakeadvanced.run"></a>

### The "run" target revisited

The simple run statement as explained <a href="#cmakesimple.run">above</a> will run the generated executable in the
build directory. Sometimes it is more desirable to run the executable in a
dedicated `run` directory within in the build directory which is
a copy of a skeleton `run` folder from the source directory:

@code{.sh}
# Copy folder run from the source to the build directory:
file(COPY ${CMAKE_SOURCE_DIR}/run DESTINATION ${CMAKE_BINARY_DIR})

add_executable(mycode mycode.cc)
set_property(TARGET mycode
  PROPERTY RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/run
  )
add_custom_target(run
  COMMAND mycode
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/run
  )
@endcode

Here, we modify the `RUNTIME_OUTPUT_DIRECTORY` property of our
target so that the executable is linked inside our designated
`run` folder, so that it is conveniently available as an
executable inside the run folder. Furthermore, we specify a
`WORKING_DIRECTORY` for the `run` target, so that
`make run` invokes the executable inside the intended run
directory.

<a name="cmakeadvanced.install"></a>

### Install a project

If you want the `make install` to install your project to
`CMAKE_INSTALL_PREFIX` (that may be set on command line or in
the cache during the configuration stage), add appropriate
`INSTALL` statements. To install e.g. a project consisting of a
library and an executable as well as a run folder:

@code{.sh}
# [...] all the target definitions

INSTALL(TARGETS mylib DESTINATION lib)
INSTALL(TARGETS mycode DESTINATION bin)

INSTALL(DIRECTORY run DESTINATION share/mycode/run)
@endcode

<a name="cmakeauto"></a>

## Autopilot style CMakeLists.txt

If you want a make interface similar to the deal.II library and
its tutorial, namely make targets for debug and release
versions, running the code and cleaning, the easiest way to
write a `CMakeLists.txt` file may be to use
an "autopilot" style macro. Here is a minimalistic example for the
step-1 tutorial program that can be used for simple
projects:

@code{.sh}
cmake_minimum_required(VERSION 3.16.0)

find_package(deal.II 9.9.0 REQUIRED
  HINTS
    ${DEAL_II_DIR} ../ ../../ $ENV{DEAL_II_DIR}
    # You can specify additional hints for search paths here, e.g.
    # $ENV{HOME}/workspace/deal.II
)

# Set the name of the project and target:
set(TARGET "step-1")

# Declare all source files the target consists of:
set(TARGET_SRC
  step-1.cc
  # You can specify additional files here!
)

deal_ii_initialize_cached_variables()
project(${TARGET} CXX)
deal_ii_invoke_autopilot()
@endcode

This `CMakeLists.txt` is intended for use with a small
project and *in-source* build (i.e., one does not create a separate
build directory as we recommend for the deal.II build
in the [installation instructions](@ref Installation)). Using this input file, you can run `cmake` in the
source directory as follows:

@code{.sh}
$ cd step-1
$ cmake .

[...]
###
#
#  Project  step-1  set up with  deal.II-9.9.0  found at
#      /usr
#
#  CMAKE_BUILD_TYPE:          Debug
#
#  You can now run
#       $ make                - to compile and link the program
#       $ make run            - to (compile, link and) run the program
#
#       $ make debug          - to switch the build type to 'Debug'
#       $ make release        - to switch the build type to 'Release'
#
#       $ make edit_cache     - to change (cached) configuration variables
#                               and rerun the configure and generate phases of CMake
#
#       $ make strip_comments - to strip the source files in this
#                               directory off their comments; this is irreversible
#       $ make clean          - to remove the generated executable as well as
#                               all intermediate compilation files
#       $ make runclean       - to remove all output generated by the program
#       $ make distclean      - to clean the directory from _all_ generated
#                               files (includes clean, runclean and the removal
#                               of the generated build system)
#       $ make info           - to view this message again
#
#  Have a nice day!
#
###
@endcode

There are two additional configuration options (in addition to
`TARGET` and `TARGET_SRC`) that can be set via
variables before `deal_ii_invoke_autopilot()` is called:

@code{.sh}
# (Optional)
# Specify a list of files (file globs) that will be removed
# with the "make runclean" and "make distclean" targets.
# (If empty, sensible default values will be used.)
set(CLEAN_UP_FILES
  # a custom list of globs, e.g. *.log *.vtk
)

# (Optional)
# A custom command line that should be invoked by "make run".
# (If empty, ./${TARGET} will be invoked.)
set(TARGET_RUN
  # a custom command line, e.g. mpirun -np 2 ${TARGET}
)
@endcode

<a name="dealiiconfig"></a>

## `deal.IIConfig.cmake`

Importing the deal.IIConfig.cmake file via `find_package`
will set the following variables and macros; all of the form
`DEAL_II_*`:

@code{.sh}
#
# General package information:
#

DEAL_II_PACKAGE_NAME
DEAL_II_PACKAGE_VERSION     - the full package version string, e.g. "9.9.0-pre"
DEAL_II_PACKAGE_VENDOR
DEAL_II_PACKAGE_DESCRIPTION

DEAL_II_VERSION             - numerical version number (with "pre" and "rc?"
                              replaced by "0"), e.g. "9.9.0"
DEAL_II_VERSION_MAJOR       - the major number, e.g. "9"
DEAL_II_VERSION_MINOR       - the minor version number, e.g. "9"
DEAL_II_VERSION_SUBMINOR    - the subminor version number, e.g. "0"

DEAL_II_GIT_CONFIG          - a file that defines the following variables; you have to
                              include() it yourself
DEAL_II_GIT_BRANCH          - name of the local git branch of the source directory
DEAL_II_GIT_REVISION        - full sha1 revision of the current git HEAD
DEAL_II_GIT_SHORTREV        - short sha1 revision of the current git HEAD

DEAL_II_BUILD_TYPE          - the configured build type, e.g. "DebugRelease"
DEAL_II_BUILD_TYPES         - an all caps list of available configurations,
                              e.g. "DEBUG;RELEASE"

#
# Information about component locations:
#

DEAL_II_PATH
DEAL_II_SHARE_RELDIR
DEAL_II_DOCREADME_RELDIR
DEAL_II_DOCHTML_RELDIR
DEAL_II_EXAMPLES_RELDIR
DEAL_II_EXECUTABLE_RELDIR
DEAL_II_INCLUDE_RELDIR
DEAL_II_LIBRARY_RELDIR
DEAL_II_PROJECT_CONFIG_RELDIR

DEAL_II_BUILD_DIR             - true if deal.II was picked up from a build
                                dir, false if the configuration is from an installation

#
# Compiler and linker configuration
#

DEAL_II_CXX_COMPILER         - the C++ compiler used to compile deal.II
DEAL_II_C_COMPILER           - the C compiler used to compile deal.II

DEAL_II_WARNING_FLAGS        - warning flags for all configurations

DEAL_II_CXX_FLAGS            - compile flags for all configurations
DEAL_II_CXX_FLAGS_DEBUG      - _additional_ compile flags for the debug configuration
DEAL_II_CXX_FLAGS_RELEASE    - _additional_ compile flags for the release configuration

DEAL_II_LINKER_FLAGS         - link flags for all configurations
DEAL_II_LINKER_FLAGS_DEBUG   - _additional_ link flags for debug configuration
DEAL_II_LINKER_FLAGS_RELEASE - _additional_ link flags for release configuration

#
# Information about MPI runtime for the mpi implementation used in the
# deal.II library
#

DEAL_II_MPIEXEC
DEAL_II_MPIEXEC_NUMPROC_FLAG
DEAL_II_MPIEXEC_PREFLAGS
DEAL_II_MPIEXEC_POSTFLAGS

#
# Information about library targets
#

DEAL_II_TARGET_CONFIG  - the target config file

DEAL_II_TARGET_DEBUG   - the name of the debug target: dealii::dealii_debug
DEAL_II_TARGET_RELEASE - the name of the release target: dealii::dealii_release
DEAL_II_TARGET         - full list of targets with "debug" and "optimized" keywords

#
# Feature configuration: The following booleans are set to "ON" or "OFF" depending
# on the current feature configuration (note that other variables are defined
# only if one of the following variable is "ON", for example DEAL_II_P4EST_VERSION
# is only defined if DEAL_II_WITH_P4EST is "ON"):
#

DEAL_II_WITH_64BIT_INDICES
DEAL_II_WITH_ADOLC
DEAL_II_WITH_AMG4PSBLAS
DEAL_II_WITH_ARBORX
DEAL_II_WITH_ARPACK
DEAL_II_WITH_ASSIMP
DEAL_II_WITH_BOOST
DEAL_II_WITH_CGAL
DEAL_II_WITH_COMPLEX_VALUES
DEAL_II_WITH_GINKGO
DEAL_II_WITH_GMSH
DEAL_II_WITH_GSL
DEAL_II_WITH_HDF5
DEAL_II_WITH_KOKKOS
DEAL_II_WITH_LAPACK
DEAL_II_WITH_MAGIC_ENUM
DEAL_II_WITH_METIS
DEAL_II_WITH_MPI
DEAL_II_WITH_MUMPS
DEAL_II_WITH_MUPARSER
DEAL_II_WITH_NETCDF
DEAL_II_WITH_OPENCASCADE
DEAL_II_WITH_P4EST
DEAL_II_WITH_PETSC
DEAL_II_WITH_PSBLAS
DEAL_II_WITH_SCALAPACK
DEAL_II_WITH_SLEPC
DEAL_II_WITH_SUNDIALS
DEAL_II_WITH_SYMENGINE
DEAL_II_WITH_TASKFLOW
DEAL_II_WITH_TBB
DEAL_II_WITH_TRILINOS
DEAL_II_WITH_UMFPACK
DEAL_II_WITH_VTK
DEAL_II_WITH_ZLIB
@endcode
