# External libraries {#ExternalLibraries}

[TOC]

All libraries except Boost and Kokkos are optional. By default, `cmake` enables every
library that it finds in the usual places. Most Linux distributions have packages for
them; install the development version, whose name usually ends in `-dev` or `-devel`.

With `X` from the last column of the table:

- `-DDEAL_II_WITH_X=OFF` disables a library, and `ON` stops with an error if the
  library is not found.
- `-DX_DIR=/path/to/x` selects a library that you compiled yourself. You can also set
  the environment variable `X_DIR`; the command line takes precedence.

A bundled library is part of the source code of deal.II and used if `cmake` finds no
other one.

<!-- The versions are checked in cmake/configure/ and cmake/modules/. -->
| Library | Used for | At least | Bundled | X |
|---------|----------|----------|---------|-----|
| [ADOL-C](https://github.com/coin-or/ADOL-C) | automatic differentiation | 2.6.4 |  | `ADOLC` |
| [ArborX](https://github.com/arborx/ArborX) | geometric search | 1.3 |  | `ARBORX` |
| [ARPACK](https://github.com/opencollab/arpack-ng) | eigenvalue problems |  |  | `ARPACK` |
| [Assimp](https://www.assimp.org/) | reading 3d models |  |  | `ASSIMP` |
| [BLAS and LAPACK](https://netlib.org/lapack/) | dense linear algebra |  |  | `LAPACK` |
| [Boost](https://www.boost.org/) | general utilities; required | 1.74 | yes | `BOOST` |
| [CGAL](https://www.cgal.org/) | computational geometry, mesh generation | 5 |  | `CGAL` |
| [Ginkgo](https://github.com/ginkgo-project/ginkgo) | linear algebra on CPUs and GPUs | 1.4 |  | `GINKGO` |
| [Gmsh](https://gmsh.info/) | mesh generation |  |  | `GMSH` |
| [GSL](https://www.gnu.org/software/gsl/) | special functions and other numerics |  |  | `GSL` |
| [HDF5](https://www.hdfgroup.org/solutions/hdf5/) | output in HDF5/XDMF format |  |  | `HDF5` |
| [Kokkos](#kokkos) | shared memory and GPU parallelism; required | 3.7 | yes | `KOKKOS` |
| [magic_enum](https://github.com/Neargye/magic_enum) | conversion between enums and strings |  | yes | `MAGIC_ENUM` |
| [METIS](https://github.com/KarypisLab/METIS) | graph partitioning | 5 |  | `METIS` |
| [MUMPS](https://mumps-solver.org) | parallel sparse direct solver |  |  | `MUMPS` |
| [muParser](https://beltoforion.de/en/muparser/) | functions given as text, for example in parameter files |  | yes | `MUPARSER` |
| [NetCDF](https://www.unidata.ucar.edu/software/netcdf/) | output in NetCDF format |  |  | `NETCDF` |
| [OpenCASCADE](#opencascade) | CAD geometries | 7.0 |  | `OPENCASCADE` |
| [p4est](#p4est) | distributed meshes | 2.2 |  | `P4EST` |
| [PETSc](#petsc) | parallel linear algebra | 3.7 |  | `PETSC` |
| [PSBLAS](https://psctoolkit.github.io/products/psblas/) | parallel linear algebra | 3.9 |  | `PSBLAS` |
| [AMG4PSBLAS](https://psctoolkit.github.io/) | multigrid preconditioners for PSBLAS | 1.2 |  | `AMG4PSBLAS` |
| [ScaLAPACK](https://www.netlib.org/scalapack/) | parallel dense linear algebra |  |  | `SCALAPACK` |
| [SLEPc](#slepc) | eigenvalue problems, needs PETSc | same minor version as PETSc |  | `SLEPC` |
| [SUNDIALS](https://computing.llnl.gov/projects/sundials) | ODE, DAE, and nonlinear solvers | 5.4 |  | `SUNDIALS` |
| [SymEngine](https://github.com/symengine/symengine) | symbolic differentiation | 0.6 |  | `SYMENGINE` |
| [Taskflow](https://taskflow.github.io/) | task-based parallelism | 3.10 | yes | `TASKFLOW` |
| [TBB](https://github.com/uxlfoundation/oneTBB) | task-based parallelism | 4.2 |  | `TBB` |
| [Trilinos](#trilinos) | parallel linear algebra and more | 13.2 |  | `TRILINOS` |
| [UMFPACK](https://people.engr.tamu.edu/davis/suitesparse.html) | sparse direct solver |  | yes | `UMFPACK` |
| [VTK](https://vtk.org/) | visualization toolkit | 9.0 |  | `VTK` |
| [zlib](https://zlib.net/) | compressed output |  |  | `ZLIB` |

- **ARPACK**: the link leads to ARPACK-NG, the maintained version.
- **BLAS and LAPACK**: optimized versions such as
  [OpenBLAS](https://github.com/OpenMathLib/OpenBLAS) or Intel MKL work as well.
- **Gmsh** has to be compiled with support for netgen, tetgen, and BLAS.
- **MUMPS** also needs BLAS, LAPACK, and ScaLAPACK. They have to be the same
  libraries that deal.II uses.
- **ScaLAPACK** may need `-DBLACS_DIR`.
- **UMFPACK** also needs LAPACK, and it has its own license.

The following sections describe what is special about some of the libraries. For
everything else, see the documentation of the library.

<a name="kokkos"></a>
<a name="Kokkos"></a>
<a name="CUDA"></a>

## Kokkos and GPUs

deal.II uses [Kokkos](https://kokkos.org/) for computations on GPUs, for example
in step-64 and step-104. The bundled version only supports the CPU. For GPUs,
you need an external Kokkos of version 4.0 or later, or Trilinos 14 or later
with Kokkos enabled. A Kokkos that comes with Trilinos and only runs on the CPU
can be as old as 3.4.

The easiest way to install Kokkos with support for GPUs is
[candi](https://github.com/dealii/candi): enable CUDA, HIP, or SYCL in
`candi.cfg` and install the package `kokkos`. To configure Kokkos for CUDA by
hand, use

@code{.sh}
cmake -DBUILD_SHARED_LIBS=ON -DKokkos_ENABLE_CUDA=ON -DKokkos_ENABLE_CUDA_CONSTEXPR=ON ..
@endcode

Kokkos has to support device lambdas (`Kokkos_ENABLE_CUDA_LAMBDA=ON`; this is
the default since Kokkos 4.0).

Then configure deal.II with this Kokkos and with a compiler that can compile
code for all enabled backends:

@code{.sh}
cmake -DKOKKOS_DIR=/path/to/kokkos -DCMAKE_CXX_COMPILER=/path/to/kokkos/bin/nvcc_wrapper <...>
@endcode

| Backend | Compiler |
|---------|----------|
| CUDA | `nvcc_wrapper` from Kokkos, or `clang++` |
| HIP | `hipcc` |
| SYCL | `icpx` |

With CUDA, compiler flags like `-march=native` can lead to compile errors in the
headers of the host compiler. Leave them out in that case.

### MPI with GPUs

Some MPI libraries can send data directly from the memory of a GPU ("CUDA-aware"
or "device-aware" MPI). This makes computations with more than one GPU
significantly faster. deal.II detects this from the header `mpi-ext.h`, which
not every MPI library has. If the detection fails, set the option yourself:

@code{.sh}
-DDEAL_II_MPI_WITH_DEVICE_SUPPORT=ON
@endcode

This skips the check. With an MPI library that is not device-aware, programs
then stop with segmentation faults in MPI functions.

<a name="opencascade"></a>

## OpenCASCADE

Besides `OPENCASCADE_DIR`, deal.II also reads the environment variables
`OCC_DIR` and `CASROOT`.

deal.II only needs four of the seven modules of OpenCASCADE. If you
[compile it yourself](https://github.com/Open-Cascade-SAS/OCCT/releases), you
can switch off the others:

@code{.sh}
cmake -DCMAKE_INSTALL_PREFIX=/path/to/opencascade \
      -DCMAKE_BUILD_TYPE=Release                  \
      -DBUILD_MODULE_DataExchange=ON              \
      -DBUILD_MODULE_FoundationClasses=ON         \
      -DBUILD_MODULE_ModelingAlgorithms=ON        \
      -DBUILD_MODULE_ModelingData=ON              \
      -DBUILD_MODULE_ApplicationFramework=OFF     \
      -DBUILD_MODULE_Draw=OFF                     \
      -DBUILD_MODULE_Visualization=OFF            \
      ..
@endcode

<a name="p4est"></a>

## p4est

p4est has to be compiled with support for MPI and zlib. The script
[p4est-setup.sh](https://github.com/dealii/dealii/blob/master/contrib/utilities/p4est-setup.sh)
compiles and installs a debug and an optimized version. Use this script and not
the one from the website of p4est. Put it in an empty directory together with the
[release of p4est](https://www.p4est.org/) and run

@code{.sh}
chmod u+x p4est-setup.sh
./p4est-setup.sh p4est-x.y.z.tar.gz /path/to/p4est
@endcode

Then configure deal.II with

@code{.sh}
cmake -DDEAL_II_WITH_MPI=ON -DDEAL_II_WITH_P4EST=ON -DP4EST_DIR=/path/to/p4est <...>
@endcode

<a name="petsc"></a>

## PETSc

step-17, step-18, and step-40 use PETSc for parallel linear algebra; step-77 uses
its nonlinear solvers.

PETSc is often compiled in its source directory. `PETSC_DIR` is then this
directory, and `PETSC_ARCH` is a name of your choice for the configuration. The
following commands also install hypre, whose algebraic multigrid preconditioner
is used in step-40:

@code{.sh}
cd petsc-x.y.z
export PETSC_DIR=`pwd`
export PETSC_ARCH=arch-opt
./configure --with-debugging=0 --with-x=0 --download-hypre
make all check
@endcode

deal.II finds PETSc through the same two environment variables, or through
`-DPETSC_DIR` and `-DPETSC_ARCH`.

- PETSc has to be compiled with MPI. Use the MPI library of your system or
  cluster; `--download-mpich` often causes linker errors or poor performance.
- Without `--with-debugging=0`, PETSc is compiled in debug mode, which is slower.
- For more than two billion unknowns, configure PETSc with
  `--with-64-bit-indices` and deal.II with `-DDEAL_II_WITH_64BIT_INDICES=ON`. If
  only one of them uses 64-bit indices, smaller problems still work, and deal.II
  throws an exception if an index is too large.
- If PETSc uses complex numbers, deal.II needs
  `-DDEAL_II_WITH_COMPLEX_VALUES=ON`.

The [PETSc manual](https://petsc.org/release/install/) describes all options.

<a name="slepc"></a>

## SLEPc

step-36 uses SLEPc to solve an eigenvalue problem. The major and minor version
of SLEPc and PETSc have to be the same, for example 3.24. Compile PETSc first,
and keep `PETSC_DIR` and `PETSC_ARCH` set:

@code{.sh}
cd slepc-x.y.z
export SLEPC_DIR=`pwd`
./configure
make
make check
@endcode

deal.II finds SLEPc through the environment variable or through `-DSLEPC_DIR`.

<a name="trilinos"></a>

## Trilinos

step-31 and step-32 use Trilinos for parallel linear algebra. deal.II works with
Trilinos 13.2 to 16.2; other versions have not been tested.

Trilinos has two sets of packages for linear algebra. deal.II needs all required
packages of at least one of them. Trilinos 17 has removed the Epetra packages.

| | Epetra | Tpetra |
|-|--------|--------|
| required | Epetra, Amesos, AztecOO, Ifpack, ML, Teuchos | Tpetra, Amesos2, Belos, Ifpack2 |
| optional | EpetraExt | |

These packages are optional and add more features:

- MueLu: TrilinosWrappers::PreconditionAMGMueLu and
  LinearAlgebra::TpetraWrappers::PreconditionAMGMueLu
- NOX: TrilinosWrappers::NOXSolver
- Sacado: automatic differentiation
- SEACAS: GridIn::read_exodusii()
- ROL, ShyLU_DDFROSch, Xpetra, Zoltan

The following commands compile Trilinos with both sets:

@code{.sh}
cd trilinos-x.y.z
mkdir build
cd build
cmake -DCMAKE_INSTALL_PREFIX=/path/to/trilinos \
      -DCMAKE_BUILD_TYPE=Release               \
      -DBUILD_SHARED_LIBS=ON                   \
      -DTPL_ENABLE_MPI=ON                      \
      -DTrilinos_ENABLE_THREAD_SAFE=ON         \
      -DTrilinos_ENABLE_COMPLEX=ON             \
      -DTrilinos_ENABLE_FLOAT=ON               \
      -DTrilinos_ENABLE_Amesos=ON              \
      -DTrilinos_ENABLE_AztecOO=ON             \
      -DTrilinos_ENABLE_Epetra=ON              \
      -DTrilinos_ENABLE_EpetraExt=ON           \
      -DTrilinos_ENABLE_Ifpack=ON              \
      -DTrilinos_ENABLE_ML=ON                  \
      -DTrilinos_ENABLE_Amesos2=ON             \
      -DTrilinos_ENABLE_Belos=ON               \
      -DTrilinos_ENABLE_Ifpack2=ON             \
      -DTrilinos_ENABLE_Tpetra=ON              \
      -DTrilinos_ENABLE_MueLu=ON               \
      -DTrilinos_ENABLE_NOX=ON                 \
      -DTrilinos_ENABLE_ROL=ON                 \
      -DTrilinos_ENABLE_Sacado=ON              \
      -DTrilinos_ENABLE_SEACAS=ON              \
      -DTrilinos_ENABLE_Teuchos=ON             \
      -DTrilinos_ENABLE_Zoltan=ON              \
      ..
make --jobs=4 install
@endcode

- Trilinos has to be compiled with MPI.
- If deal.II uses 64-bit indices, Tpetra needs `-DTpetra_INST_INT_LONG_LONG=ON`;
  otherwise it needs `-DTpetra_INST_INT_INT=ON`.
- TrilinosWrappers::SolverDirect can use other direct solvers if you enable them
  in Trilinos, for example with `-DTPL_ENABLE_MUMPS=ON`,
  `-DTPL_ENABLE_SuperLUDist=ON`, or `-DTPL_ENABLE_UMFPACK=ON`.
