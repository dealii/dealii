// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2027 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

// This program is based on the following article, which describes the method
// and the test case:
//   O. Marquis, M. Maier, B. Blais, "A discontinuous Petrov-Galerkin
//   finite-element framework for the simulation of microwave-heated flows",
//   Computer Methods in Applied Mechanics and Engineering 465 (2027) 119693,
//   https://doi.org/10.1016/j.cma.2026.119693

// @sect3{Include files}

// There is no new element type in this tutorial: FE_DGQ and FE_Nedelec are all
// we need, and the rest of the includes are well-known files that were used in
// step-40 and step-100. Just like in step-40, the program can use either PETSc
// or Trilinos for its parallel linear algebra, and the <code>LA</code>
// namespace defined below points to the one that is available.
#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/convergence_table.h>
#include <deal.II/base/function.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/timer.h>

#include <deal.II/lac/generic_linear_algebra.h>

namespace LA
{
#if defined(DEAL_II_WITH_PETSC) && !defined(DEAL_II_PETSC_WITH_COMPLEX) && \
  !(defined(DEAL_II_WITH_TRILINOS) && defined(FORCE_USE_OF_TRILINOS))
  using namespace dealii::LinearAlgebraPETSc;
#elif defined(DEAL_II_WITH_TRILINOS)
  using namespace dealii::LinearAlgebraTrilinos;
#else
#  error DEAL_II_WITH_PETSC or DEAL_II_WITH_TRILINOS required
#endif
} // namespace LA

#include <deal.II/distributed/grid_refinement.h>
#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools.h>

#include <complex>
#include <fstream>
#include <iostream>
#include <set>

namespace Step107
{
  using namespace dealii;

  // @sect3{Numbering of the fields}

  // As in step-100, we separate the real and imaginary components of our
  // spaces, which means that the complex fields $\mathbf{E}$ and $\mathbf{H}$
  // become four real vector fields. We will use the same order everywhere in
  // the program:
  // - $\Re(\mathbf{E})$;
  // - $\Im(\mathbf{E})$;
  // - $\Re(\mathbf{H})$;
  // - $\Im(\mathbf{H})$.
  //
  // The test functions follow the same convention, with $\mathbf{F}$, the test
  // function of Ampère's law, at the position of the electric field and
  // $\mathbf{I}$, the test function of Faraday's law, at the position of the
  // magnetic field. To avoid hardcoding these positions, we define an
  // enumeration that gives the position of the real part of each complex field.
  // The imaginary part is always the next one.
  enum Field : unsigned int
  {
    electric = 0,
    magnetic = 2
  };

  constexpr unsigned int n_fields = 4;

  // @sect3{Boundary values and source term}

  // Since there is no analytical solution to our problem, the only function
  // class that we need is the one that describes the electric field imposed at
  // the port, $\mathbf{E}_D = (\sin(\pi y), 0, 0)^T$. This function will be
  // applied to our space of skeleton unknowns, which has four vector fields and
  // therefore $4 \times 3 = 12$ components. All of them are zero, except for
  // the first one, which is the $x$ component of $\Re(\mathbf{E})$.
  template <int dim>
  class PortElectricField : public Function<dim>
  {
  public:
    PortElectricField()
      : Function<dim>(n_fields * dim)
    {}

    virtual double value(const Point<dim>  &p,
                         const unsigned int component) const override
    {
      return (component == 0) ? std::sin(numbers::PI * p[1]) : 0.;
    }
  };

  // The oven is empty, so the current density $\mathbf{J}$ is zero. As we did
  // with the source term of step-100, we nevertheless keep it in the program
  // for completeness, and one only has to modify this function to add a source.
  // Note that we use a simple function instead of a class derived from
  // TensorFunction, because the complex version of the latter is only available
  // if deal.II was configured with the support of complex numbers.
  template <int dim>
  Tensor<1, dim, std::complex<double>> current_density(const Point<dim> & /*p*/)
  {
    return Tensor<1, dim, std::complex<double>>();
  }

  // @sect3{The <code>LocalSystem</code> structure}

  // In the DPG method, most of the work is done locally on each cell, and it
  // requires quite a few objects. In step-100, they were all declared at the
  // beginning of the assembly function. Here, we need them in two different
  // functions, so we group them in a structure. This also has the advantage
  // that the memory is only allocated once and then reused for all the cells.

  // The first group of objects takes advantage of the fact that the four fields
  // of a given space use the same base functions. Consequently, we do not need
  // to evaluate the shape functions of the whole FESystem. Instead, we
  // initialize the FEValues objects with the finite element of a single field,
  // and we evaluate each base function only once. The matrices
  // <code>test_values</code>, <code>test_curls</code> and
  // <code>interior_values</code> store the result. In these matrices, each
  // column corresponds to a base function, and each row corresponds to one
  // component of the field at one quadrature point.

  // The matrices that follow, with names such as <code>value_curl</code>,
  // contain the integrals of the products of these base functions. They only
  // contain real numbers and they know nothing about the coefficients of the
  // equations. In the comments below, $\boldsymbol\phi_i$ denotes a test
  // function, $\mathbf{N}_j$ a trial function of the interior space and
  // $\hat{\boldsymbol\phi}_j$ a trial function of the skeleton space.

  // Finally, the last group contains the matrices of the DPG system, for which
  // we use the same names as in the introduction. Since they contain the four
  // fields, each of their dimensions is four times larger.
  template <int dim>
  struct LocalSystem
  {
    LocalSystem(const FiniteElement<dim> &fe_test,
                const FiniteElement<dim> &fe_interior,
                const FiniteElement<dim> &fe_skeleton);

    FEValues<dim>     fe_values_test;
    FEValues<dim>     fe_values_interior;
    FEFaceValues<dim> fe_face_values_test;
    FEFaceValues<dim> fe_face_values_skeleton;

    const unsigned int n_test;
    const unsigned int n_interior;
    const unsigned int n_skeleton;

    Vector<double>           JxW;
    LAPACKFullMatrix<double> test_values;
    LAPACKFullMatrix<double> test_curls;
    LAPACKFullMatrix<double> interior_values;

    // $(\boldsymbol\phi_i, \boldsymbol\phi_j)_K$:
    LAPACKFullMatrix<double> value_value;
    // $(\nabla\times\boldsymbol\phi_i, \nabla\times\boldsymbol\phi_j)_K$:
    LAPACKFullMatrix<double> curl_curl;
    // $(\boldsymbol\phi_i, \nabla\times\boldsymbol\phi_j)_K$:
    LAPACKFullMatrix<double> value_curl;
    // $(\nabla\times\boldsymbol\phi_i, \boldsymbol\phi_j)_K$:
    LAPACKFullMatrix<double> curl_value;
    // $(\boldsymbol\phi_i, \mathbf{N}_j)_K$:
    LAPACKFullMatrix<double> value_interior;
    // $(\nabla\times\boldsymbol\phi_i, \mathbf{N}_j)_K$:
    LAPACKFullMatrix<double> curl_interior;
    // $\langle \boldsymbol\phi_i, \mathbf{n} \times \hat{\boldsymbol\phi}_j
    // \rangle_{\partial K}$:
    LAPACKFullMatrix<double> value_trace;

    LAPACKFullMatrix<double> G;
    LAPACKFullMatrix<double> B;
    LAPACKFullMatrix<double> B_hat;
    Vector<double>           l;

    LAPACKFullMatrix<double> G_inverse_B;
    LAPACKFullMatrix<double> M1;
  };

  // The constructor only has to allocate the memory, but there is one detail
  // worth mentioning, which is the number of skeleton functions
  // <code>n_skeleton</code>. As stated in the introduction, we want to ignore
  // the degrees of freedom of the FE_Nedelec element that are located inside
  // the cell. This is easy to do because deal.II numbers the degrees of freedom
  // of the edges first, then the ones of the faces, and finally the ones of the
  // cell interior. Therefore, all we need to know is the index of the first
  // interior degree of freedom, which is exactly what
  // FiniteElementData::get_first_hex_index() provides.
  template <int dim>
  LocalSystem<dim>::LocalSystem(const FiniteElement<dim> &fe_test,
                                const FiniteElement<dim> &fe_interior,
                                const FiniteElement<dim> &fe_skeleton)
    : fe_values_test(fe_test,
                     QGauss<dim>(fe_test.degree + 1),
                     update_values | update_gradients |
                       update_quadrature_points | update_JxW_values)
    , fe_values_interior(fe_interior,
                         QGauss<dim>(fe_test.degree + 1),
                         update_values)
    , fe_face_values_test(fe_test,
                          QGauss<dim - 1>(fe_test.degree + 1),
                          update_values)
    , fe_face_values_skeleton(fe_skeleton,
                              QGauss<dim - 1>(fe_test.degree + 1),
                              update_values | update_normal_vectors |
                                update_JxW_values)
    , n_test(fe_test.n_dofs_per_cell())
    , n_interior(fe_interior.n_dofs_per_cell())
    , n_skeleton(fe_skeleton.get_first_hex_index())
    , JxW(dim * fe_values_test.n_quadrature_points)
    , test_values(JxW.size(), n_test)
    , test_curls(JxW.size(), n_test)
    , interior_values(JxW.size(), n_interior)
    , value_value(n_test, n_test)
    , curl_curl(n_test, n_test)
    , value_curl(n_test, n_test)
    , curl_value(n_test, n_test)
    , value_interior(n_test, n_interior)
    , curl_interior(n_test, n_interior)
    , value_trace(n_test, n_skeleton)
    , G(n_fields * n_test, n_fields * n_test)
    , B(n_fields * n_test, n_fields * n_interior)
    , B_hat(n_fields * n_test, n_fields * n_skeleton)
    , l(n_fields * n_test)
    , G_inverse_B(n_fields * n_test, n_fields * n_interior)
    , M1(n_fields * n_interior, n_fields * n_interior)
  {}

  // Next, we write a small helper function that will make the assembly much
  // easier to read. It adds the block $z A$ to one of the matrices $G$, $B$ or
  // $\hat{B}$, where $A$ is one of the real matrices described above and where
  // $z = a + ib$ is a complex coefficient. We have seen in the introduction
  // that multiplying by $z$ is equivalent to multiplying by the matrix
  // $\left(\begin{smallmatrix} a & -b \\ b & a \end{smallmatrix}\right)$ once
  // the real and imaginary parts are separated, and this is what the four lines
  // at the end of the function do. The two fields given as arguments select
  // where the block is located.
  void add_complex_block(LAPACKFullMatrix<double>       &matrix,
                         const Field                     row_field,
                         const Field                     column_field,
                         const std::complex<double>      z,
                         const LAPACKFullMatrix<double> &A)
  {
    const unsigned int row_real    = row_field * A.m();
    const unsigned int row_imag    = row_real + A.m();
    const unsigned int column_real = column_field * A.n();
    const unsigned int column_imag = column_real + A.n();

    for (unsigned int j = 0; j < A.n(); ++j)
      for (unsigned int i = 0; i < A.m(); ++i)
        {
          matrix(row_real + i, column_real + j) += z.real() * A(i, j);
          matrix(row_imag + i, column_real + j) += z.imag() * A(i, j);
          matrix(row_real + i, column_imag + j) -= z.imag() * A(i, j);
          matrix(row_imag + i, column_imag + j) += z.real() * A(i, j);
        }
  }

  // @sect3{The <code>DPGMaxwell</code> class declaration}

  // Next let's declare the main class of this program. If you are familiar with
  // step-100, you should recognize its structure, now combined with the
  // parallel data structures of step-40. There are, however, three differences
  // that are worth mentioning.

  // First, there is no DoFHandler for the test space. The test functions are
  // not shared between cells and the unknowns associated with them are
  // condensed locally. It follows that they never need a global number, and
  // that we can evaluate them with only a finite element and a cell of the
  // triangulation.

  // Second, the function <code>assemble_system()</code> does not have a
  // <code>solve_interior</code> flag anymore. The work that is common to the
  // assembly of the skeleton system and to the reconstruction of the interior
  // solution is now done by <code>assemble_local_system()</code>, which is
  // called by both <code>assemble_system()</code> and
  // <code>reconstruct_interior_solution()</code>.

  // Third, the function <code>refine_grid()</code> now refines the mesh
  // adaptively. The error indicators that it uses are computed by
  // <code>reconstruct_interior_solution()</code> and stored in the vector
  // <code>error_indicators</code>.

  // The constructor of the class takes the parameters that define the problem,
  // i.e., the degree of the trial space, the difference in degree between the
  // trial and test spaces, the angular frequency and the two material
  // properties. The latter are complex numbers to allow for materials that
  // absorb energy.
  template <int dim>
  class DPGMaxwell
  {
  public:
    DPGMaxwell(const unsigned int         degree,
               const unsigned int         delta_degree,
               const double               omega,
               const std::complex<double> epsilon_r,
               const std::complex<double> mu_r);

    void run(const unsigned int n_cycles);

  private:
    void make_grid();
    void setup_system();
    void assemble_local_system(
      const typename Triangulation<dim>::active_cell_iterator &cell,
      LocalSystem<dim>                                        &local) const;
    void assemble_system();
    void solve_linear_system_skeleton();
    void reconstruct_interior_solution();
    void refine_grid();
    void output_results(const unsigned int cycle);

    std::vector<types::global_dof_index> get_dof_indices_by_field(
      const typename DoFHandler<dim>::active_cell_iterator &cell,
      const unsigned int n_functions_per_field) const;

    const MPI_Comm mpi_communicator;

    parallel::distributed::Triangulation<dim> triangulation;

    const FESystem<dim> fe_trial_interior;
    DoFHandler<dim>     dof_handler_trial_interior;
    LA::MPI::Vector     solution_interior;

    const FESystem<dim>       fe_trial_skeleton;
    DoFHandler<dim>           dof_handler_trial_skeleton;
    AffineConstraints<double> constraints;
    LA::MPI::SparseMatrix     system_matrix;
    LA::MPI::Vector           system_rhs;
    LA::MPI::Vector           solution_skeleton;

    const FE_Nedelec<dim> fe_test;

    Vector<float> error_indicators;

    const std::complex<double> i_omega_epsilon;
    const std::complex<double> i_omega_mu;

    ConditionalOStream pcout;
    TimerOutput        computing_timer;
    ConvergenceTable   convergence_table;
  };

  // @sect3{<code>DPGMaxwell</code> constructor}

  // In the constructor, we assign the relevant finite elements to each space.
  // Both FESystem objects contain four copies of the element of a single field.
  // For the interior space, this element is itself an FESystem made of
  // <code>dim</code> FE_DGQ elements, whereas for the skeleton space it is an
  // FE_Nedelec element, which is already vector-valued. For the test space, the
  // element of a single field is all we need.

  // The constructor also verifies that the parameters make sense. The template
  // parameter <code>dim</code> must be equal to 3 because the curl of a vector
  // field is a different object in 2D, and, as in step-100, the
  // <code>delta_degree</code> needs to be at least 1 to ensure that the method
  // is well posed.
  template <int dim>
  DPGMaxwell<dim>::DPGMaxwell(const unsigned int         degree,
                              const unsigned int         delta_degree,
                              const double               omega,
                              const std::complex<double> epsilon_r,
                              const std::complex<double> mu_r)
    : mpi_communicator(MPI_COMM_WORLD)
    , triangulation(mpi_communicator,
                    Triangulation<dim>::limit_level_difference_at_vertices)
    , fe_trial_interior(FESystem<dim>(FE_DGQ<dim>(degree), dim), n_fields)
    , dof_handler_trial_interior(triangulation)
    , fe_trial_skeleton(FE_Nedelec<dim>(degree), n_fields)
    , dof_handler_trial_skeleton(triangulation)
    , fe_test(degree + delta_degree)
    , i_omega_epsilon(std::complex<double>(0., omega) * epsilon_r)
    , i_omega_mu(std::complex<double>(0., omega) * mu_r)
    , pcout(std::cout, Utilities::MPI::this_mpi_process(mpi_communicator) == 0)
    , computing_timer(mpi_communicator,
                      pcout,
                      TimerOutput::never,
                      TimerOutput::wall_times)
  {
    static_assert(dim == 3, "This program only works for dim==3.");

    AssertThrow(delta_degree >= 1,
                ExcMessage("The delta_degree needs to be at least 1."));
    AssertThrow(omega > 0,
                ExcMessage("The angular frequency must be positive."));
  }

  // @sect3{DPGMaxwell::make_grid}

  // To create the mesh of the Fichera oven, we work a bit like a sculptor. We
  // start from a block of $2 \times 2 \times 3$ unit cubes and remove the four
  // cubes that are not part of the geometry, i.e., one cube in the second layer
  // and three cubes in the third one. This is the purpose of the function
  // GridGenerator::create_triangulation_with_removed_cells(). The only thing we
  // have to do is to give it the set of cells to remove, which we identify with
  // the position of their center.

  // By default, all the boundary faces have a boundary id of 0, which we will
  // use for the perfectly conducting walls. We then only need to assign another
  // id to the top face, where the port is located.
  template <int dim>
  void DPGMaxwell<dim>::make_grid()
  {
    Triangulation<dim> block;
    GridGenerator::subdivided_hyper_rectangle(block,
                                              {2, 2, 3},
                                              Point<dim>(0., 0., 0.),
                                              Point<dim>(2., 2., 3.));

    std::set<typename Triangulation<dim>::active_cell_iterator> cells_to_remove;
    for (const auto &cell : block.active_cell_iterators())
      {
        const Point<dim> center = cell->center();

        const bool in_second_layer = (center[2] > 1. && center[2] < 2.);
        const bool in_third_layer  = (center[2] > 2.);

        if ((in_second_layer && center[0] > 1. && center[1] > 1.) ||
            (in_third_layer && (center[0] > 1. || center[1] > 1.)))
          cells_to_remove.insert(cell);
      }

    GridGenerator::create_triangulation_with_removed_cells(block,
                                                           cells_to_remove,
                                                           triangulation);

    for (const auto &face : triangulation.active_face_iterators())
      if (face->at_boundary() && std::abs(face->center()[2] - 3.) < 1e-12)
        face->set_boundary_id(1);
  }

  // @sect3{DPGMaxwell::setup_system}

  // This function distributes the degrees of freedom, builds the constraints
  // and initializes the matrix and the vectors. As in step-100, the global
  // linear system is posed exclusively in terms of the skeleton unknowns, so
  // the constraints, the sparsity pattern, the matrix and the right-hand side
  // are only built for the corresponding DoFHandler.
  template <int dim>
  void DPGMaxwell<dim>::setup_system()
  {
    TimerOutput::Scope t(computing_timer, "Setup");

    dof_handler_trial_interior.distribute_dofs(fe_trial_interior);
    dof_handler_trial_skeleton.distribute_dofs(fe_trial_skeleton);

    const IndexSet &locally_owned_dofs_interior =
      dof_handler_trial_interior.locally_owned_dofs();
    const IndexSet locally_relevant_dofs_interior =
      DoFTools::extract_locally_relevant_dofs(dof_handler_trial_interior);
    const IndexSet &locally_owned_dofs =
      dof_handler_trial_skeleton.locally_owned_dofs();
    const IndexSet locally_relevant_dofs =
      DoFTools::extract_locally_relevant_dofs(dof_handler_trial_skeleton);

    solution_interior.reinit(locally_owned_dofs_interior,
                             locally_relevant_dofs_interior,
                             mpi_communicator);
    solution_skeleton.reinit(locally_owned_dofs,
                             locally_relevant_dofs,
                             mpi_communicator);
    system_rhs.reinit(locally_owned_dofs, mpi_communicator);
    error_indicators.reinit(triangulation.n_active_cells());

    // We now have to build the constraints. We start with the hanging nodes,
    // and it is important to do so before imposing the boundary conditions.
    // Indeed, the functions of the VectorTools namespace do not modify the
    // constraints that already exist, so this order guarantees that an edge
    // that is both on the boundary and on a refinement interface is still
    // treated as a hanging one.

    // For the boundary conditions, we need to prescribe the tangential part of
    // $\hat{\mathbf{E}}$, and this is exactly what the function
    // VectorTools::project_boundary_values_curl_conforming_l2() does. It works
    // on one vector field at a time, which we select by giving the index of its
    // first component: 0 for the real part of the electric field and
    // <code>dim</code> for its imaginary part. We do not impose anything on
    // $\hat{\mathbf{H}}$, as this would overconstrain the problem.
    constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
    DoFTools::make_hanging_node_constraints(dof_handler_trial_skeleton,
                                            constraints);

    const Functions::ZeroFunction<dim> perfect_conductor(n_fields * dim);
    const PortElectricField<dim>       port_electric_field;
    for (const unsigned int first_component : {0, dim})
      {
        VectorTools::project_boundary_values_curl_conforming_l2(
          dof_handler_trial_skeleton,
          first_component,
          perfect_conductor,
          types::boundary_id(0),
          constraints);
        VectorTools::project_boundary_values_curl_conforming_l2(
          dof_handler_trial_skeleton,
          first_component,
          port_electric_field,
          types::boundary_id(1),
          constraints);
      }

    // The last constraints are specific to our choice of element for the
    // skeleton. The degrees of freedom located inside the cells have no meaning
    // for us, so we constrain them to zero. This also has the benefit of
    // removing them from the sparsity pattern.

    // Since we only visited the cells owned by the current process to build
    // some of these constraints, we finish by making sure that all the
    // processes agree on the constraints of the degrees of freedom they share.
    // Note that AffineConstraints::make_consistent_in_parallel() also closes
    // the constraints.
    const unsigned int first_interior_dof =
      fe_trial_skeleton.get_first_hex_index();
    std::vector<types::global_dof_index> dof_indices(
      fe_trial_skeleton.n_dofs_per_cell());
    for (const auto &cell : dof_handler_trial_skeleton.active_cell_iterators())
      if (cell->is_locally_owned())
        {
          cell->get_dof_indices(dof_indices);
          for (unsigned int i = first_interior_dof; i < dof_indices.size(); ++i)
            constraints.constrain_dof_to_zero(dof_indices[i]);
        }
    constraints.make_consistent_in_parallel(locally_owned_dofs,
                                            locally_relevant_dofs,
                                            mpi_communicator);

    // What remains is the same as in step-40. Note that the matrix of a
    // high-order method such as this one has a lot of nonzero entries per row,
    // and that the dynamic sparsity pattern uses a significant amount of
    // memory. Since it is a local variable, this memory is released at the end
    // of the function, before we start to assemble the matrix.
    DynamicSparsityPattern dsp(constraints.get_local_lines());
    DoFTools::make_sparsity_pattern(dof_handler_trial_skeleton,
                                    dsp,
                                    constraints,
                                    false);
    SparsityTools::distribute_sparsity_pattern(dsp,
                                               locally_owned_dofs,
                                               mpi_communicator,
                                               constraints.get_local_lines());
    system_matrix.reinit(locally_owned_dofs,
                         locally_owned_dofs,
                         dsp,
                         mpi_communicator);

    // Finally, we report the size of the problem. For the skeleton, the total
    // number of degrees of freedom would be misleading because many of them are
    // constrained, starting with the ones inside the cells. We therefore count
    // the ones that the linear solver really has to find.
    types::global_dof_index n_unconstrained_dofs = 0;
    for (const types::global_dof_index i : locally_owned_dofs)
      if (!constraints.is_constrained(i))
        ++n_unconstrained_dofs;
    n_unconstrained_dofs =
      Utilities::MPI::sum(n_unconstrained_dofs, mpi_communicator);

    pcout << "   Number of active cells:                "
          << triangulation.n_global_active_cells() << std::endl
          << "   Number of interior DoFs:               "
          << dof_handler_trial_interior.n_dofs() << std::endl
          << "   Number of unconstrained skeleton DoFs: "
          << n_unconstrained_dofs << std::endl;

    convergence_table.add_value("cells", triangulation.n_global_active_cells());
    convergence_table.add_value("dofs_interior",
                                dof_handler_trial_interior.n_dofs());
    convergence_table.add_value("dofs_skeleton", n_unconstrained_dofs);
  }

  // @sect3{DPGMaxwell::get_dof_indices_by_field}

  // In our local matrices, the unknowns are sorted by field: all the functions
  // of $\Re(\mathbf{E})$ come first, followed by all the functions of
  // $\Im(\mathbf{E})$, and so on. However, this is not how the FESystem class
  // orders its degrees of freedom, so we need a way to go from one order to the
  // other. This function takes care of it by returning the global indices of
  // the degrees of freedom of a cell in our own order.

  // To do so, we use FiniteElement::system_to_base_index(). For each degree of
  // freedom, this function tells us to which copy of the base element it
  // belongs, which is the index of the field, and which function it is within
  // this base element. The argument <code>n_functions_per_field</code> is there
  // to let us skip the last functions of each field, i.e., the ones inside the
  // cell for the skeleton space.
  template <int dim>
  std::vector<types::global_dof_index>
  DPGMaxwell<dim>::get_dof_indices_by_field(
    const typename DoFHandler<dim>::active_cell_iterator &cell,
    const unsigned int n_functions_per_field) const
  {
    const FiniteElement<dim>            &fe = cell->get_fe();
    std::vector<types::global_dof_index> dof_indices(fe.n_dofs_per_cell());
    cell->get_dof_indices(dof_indices);

    std::vector<types::global_dof_index> dof_indices_by_field(
      n_fields * n_functions_per_field);
    for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
      {
        const unsigned int field    = fe.system_to_base_index(i).first.second;
        const unsigned int function = fe.system_to_base_index(i).second;

        if (function < n_functions_per_field)
          dof_indices_by_field[field * n_functions_per_field + function] =
            dof_indices[i];
      }

    return dof_indices_by_field;
  }

  // @sect3{DPGMaxwell::assemble_local_system}

  // This function is the heart of the program. For a given cell, it assembles
  // the Gram matrix $G$, the matrices $B$ and $\hat{B}$, and the load vector
  // $l$. It then performs the operations that are needed by both the assembly
  // of the skeleton system and the reconstruction of the interior solution,
  // namely the computation of $G^{-1}B$ and the factorization of $M_1 =
  // B^\textsf{H} G^{-1} B$.
  template <int dim>
  void DPGMaxwell<dim>::assemble_local_system(
    const typename Triangulation<dim>::active_cell_iterator &cell,
    LocalSystem<dim>                                        &local) const
  {
    const FEValuesExtractors::Vector vector_field(0);

    local.G           = 0;
    local.B           = 0;
    local.B_hat       = 0;
    local.l           = 0;
    local.M1          = 0;
    local.value_trace = 0;

    // We first evaluate all the base functions at the quadrature points and
    // store them in our matrices. We also take advantage of this loop to
    // assemble the load vector $(\mathbf{F}, \mathbf{J})_K$.
    local.fe_values_test.reinit(cell);
    local.fe_values_interior.reinit(cell);

    for (const unsigned int q : local.fe_values_test.quadrature_point_indices())
      {
        const double JxW = local.fe_values_test.JxW(q);
        const Tensor<1, dim, std::complex<double>> J =
          current_density(local.fe_values_test.quadrature_point(q));

        for (unsigned int d = 0; d < dim; ++d)
          local.JxW(q * dim + d) = JxW;

        for (unsigned int i = 0; i < local.n_test; ++i)
          {
            const Tensor<1, dim> value =
              local.fe_values_test[vector_field].value(i, q);
            const Tensor<1, dim> curl =
              local.fe_values_test[vector_field].curl(i, q);

            for (unsigned int d = 0; d < dim; ++d)
              {
                local.test_values(q * dim + d, i) = value[d];
                local.test_curls(q * dim + d, i)  = curl[d];
              }

            const std::complex<double> value_J = value * J;
            local.l(electric * local.n_test + i) += value_J.real() * JxW;
            local.l((electric + 1) * local.n_test + i) += value_J.imag() * JxW;
          }

        for (unsigned int j = 0; j < local.n_interior; ++j)
          {
            const Tensor<1, dim> value =
              local.fe_values_interior[vector_field].value(j, q);

            for (unsigned int d = 0; d < dim; ++d)
              local.interior_values(q * dim + d, j) = value[d];
          }
      }

    // Now comes the computation of the integrals over the cell. The usual way
    // to proceed would be to write nested loops over the quadrature points and
    // the pairs of base functions. However, we have 300 test functions per
    // field with the default parameters, so these loops would take a lot of
    // time. Instead, we can notice that an integral such as
    // @f{align*}{
    //   (\boldsymbol\phi_i, \nabla\times\boldsymbol\phi_j)_K \approx
    //   \sum_q \sum_d \phi_{i,d}(\mathbf{x}_q) \, \text{JxW}_q
    //   \left(\nabla\times\boldsymbol\phi_j\right)_d(\mathbf{x}_q)
    // @f}
    // is nothing else than the product of three matrices, where the one in the
    // middle is diagonal and contains the quadrature weights. This is precisely
    // what LAPACKFullMatrix::Tmmult() computes when a vector is given as its
    // third argument, and it does it with the highly optimized matrix-matrix
    // product of the BLAS library.
    local.test_values.Tmmult(local.value_value, local.test_values, local.JxW);
    local.test_curls.Tmmult(local.curl_curl, local.test_curls, local.JxW);
    local.test_values.Tmmult(local.value_curl, local.test_curls, local.JxW);
    local.test_curls.Tmmult(local.curl_value, local.test_values, local.JxW);
    local.test_values.Tmmult(local.value_interior,
                             local.interior_values,
                             local.JxW);
    local.test_curls.Tmmult(local.curl_interior,
                            local.interior_values,
                            local.JxW);

    // The next step is to assemble the integrals over the faces that couple the
    // test space with the skeleton space. Here, ordinary loops are fast enough,
    // as long as we do not waste time on functions that do not contribute. On a
    // given face, the only functions with a tangential trace are the ones
    // associated with the face itself and with its edges, and
    // FiniteElement::face_to_cell_index() gives us their indices. With the
    // default parameters, this means that we only have to visit 40 test
    // functions out of 300 and 24 skeleton functions out of 108.
    for (const unsigned int face : cell->face_indices())
      {
        local.fe_face_values_test.reinit(cell, face);
        local.fe_face_values_skeleton.reinit(cell, face);

        const FiniteElement<dim> &fe_skeleton =
          local.fe_face_values_skeleton.get_fe();

        for (const unsigned int q :
             local.fe_face_values_skeleton.quadrature_point_indices())
          {
            const double         JxW = local.fe_face_values_skeleton.JxW(q);
            const Tensor<1, dim> normal =
              local.fe_face_values_skeleton.normal_vector(q);

            for (unsigned int face_j = 0;
                 face_j < fe_skeleton.n_dofs_per_face(face);
                 ++face_j)
              {
                const unsigned int j =
                  fe_skeleton.face_to_cell_index(face_j, face);
                const Tensor<1, dim> n_cross_phi_hat = cross_product_3d(
                  normal,
                  local.fe_face_values_skeleton[vector_field].value(j, q));

                for (unsigned int face_i = 0;
                     face_i < fe_test.n_dofs_per_face(face);
                     ++face_i)
                  {
                    const unsigned int i =
                      fe_test.face_to_cell_index(face_i, face);
                    local.value_trace(i, j) +=
                      local.fe_face_values_test[vector_field].value(i, q) *
                      n_cross_phi_hat * JxW;
                  }
              }
          }
      }

    // We finally have all the ingredients to build the DPG matrices. With our
    // helper function, this becomes very similar to writing the formulation on
    // paper, as each line below corresponds to one term of the blocks given in
    // the introduction. Remember that the first argument of our inner products
    // is the one that is conjugated, which is why the conjugates of
    // $i\omega\varepsilon_r$ and $i\omega\mu_r$ appear in the Gram matrix.

    // Note that we consider constant material properties here. If they were
    // different in each cell, one would only need to compute the coefficients
    // at this point, for instance from the material id of the cell. On the
    // other hand, if they varied inside the cells, they would have to be
    // included in the integrals above.
    add_complex_block(local.G,
                      electric,
                      electric,
                      1. + std::norm(i_omega_epsilon),
                      local.value_value);
    add_complex_block(local.G, electric, electric, 1., local.curl_curl);
    add_complex_block(local.G,
                      magnetic,
                      magnetic,
                      1. + std::norm(i_omega_mu),
                      local.value_value);
    add_complex_block(local.G, magnetic, magnetic, 1., local.curl_curl);

    add_complex_block(
      local.G, electric, magnetic, i_omega_epsilon, local.value_curl);
    add_complex_block(
      local.G, electric, magnetic, -std::conj(i_omega_mu), local.curl_value);
    add_complex_block(local.G,
                      magnetic,
                      electric,
                      std::conj(i_omega_epsilon),
                      local.curl_value);
    add_complex_block(
      local.G, magnetic, electric, -i_omega_mu, local.value_curl);

    add_complex_block(
      local.B, electric, electric, i_omega_epsilon, local.value_interior);
    add_complex_block(local.B, electric, magnetic, 1., local.curl_interior);
    add_complex_block(local.B, magnetic, electric, 1., local.curl_interior);
    add_complex_block(
      local.B, magnetic, magnetic, -i_omega_mu, local.value_interior);

    add_complex_block(local.B_hat, electric, magnetic, 1., local.value_trace);
    add_complex_block(local.B_hat, magnetic, electric, 1., local.value_trace);

    // The last part of the function deals with $G$ and $M_1$, which are both
    // symmetric and positive definite. In step-100, we computed their inverses.
    // This is convenient, but it is also more work than necessary, since we
    // only need to apply these inverses to other matrices and vectors. Here, we
    // compute their Cholesky factorizations and then use the
    // LAPACKFullMatrix::solve() function, which replaces the right-hand side
    // that we give it, be it a vector or a matrix, by the solution.
    local.G.set_property(LAPACKSupport::symmetric);
    local.G.compute_cholesky_factorization();

    local.G_inverse_B = local.B;
    local.G.solve(local.G_inverse_B);

    local.B.Tmmult(local.M1, local.G_inverse_B);
    local.M1.set_property(LAPACKSupport::symmetric);
    local.M1.compute_cholesky_factorization();
  }

  // @sect3{DPGMaxwell::assemble_system}

  // With the local DPG system at hand, what remains to be done to assemble the
  // global system is the static condensation presented in the introduction. We
  // use the symmetry of $G$ and $M_1$ to do it in as few operations as
  // possible. For instance, $M_2 = B^\textsf{H} G^{-1} \hat{B}$ is equal to
  // $(G^{-1}B)^\textsf{H} \hat{B}$, where $G^{-1}B$ is already known. In the
  // same way, the matrices $M_4$ and $M_5$ are never computed, because we only
  // need the vectors $M_4 l = (G^{-1}B)^\textsf{H} l$ and $M_5 l =
  // (G^{-1}\hat{B})^\textsf{H} l$.
  template <int dim>
  void DPGMaxwell<dim>::assemble_system()
  {
    TimerOutput::Scope t(computing_timer, "Assembly");

    LocalSystem<dim> local(fe_test,
                           fe_trial_interior.base_element(0),
                           fe_trial_skeleton.base_element(0));

    const unsigned int n_interior_dofs = n_fields * local.n_interior;
    const unsigned int n_skeleton_dofs = n_fields * local.n_skeleton;

    LAPACKFullMatrix<double> G_inverse_B_hat(local.B_hat.m(), n_skeleton_dofs);
    LAPACKFullMatrix<double> M2(n_interior_dofs, n_skeleton_dofs);
    LAPACKFullMatrix<double> M3(n_skeleton_dofs, n_skeleton_dofs);
    LAPACKFullMatrix<double> M1_inverse_M2(n_interior_dofs, n_skeleton_dofs);
    LAPACKFullMatrix<double> M2H_M1_inverse_M2(n_skeleton_dofs,
                                               n_skeleton_dofs);
    Vector<double>           M4_l(n_interior_dofs);
    Vector<double>           M5_l(n_skeleton_dofs);

    FullMatrix<double> cell_matrix(n_skeleton_dofs, n_skeleton_dofs);
    Vector<double>     cell_rhs(n_skeleton_dofs);

    std::vector<types::global_dof_index> dof_indices(
      fe_trial_skeleton.n_dofs_per_cell());

    for (const auto &cell : dof_handler_trial_skeleton.active_cell_iterators())
      if (cell->is_locally_owned())
        {
          assemble_local_system(cell, local);

          G_inverse_B_hat = local.B_hat;
          local.G.solve(G_inverse_B_hat);

          local.G_inverse_B.Tmmult(M2, local.B_hat);
          local.B_hat.Tmmult(M3, G_inverse_B_hat);
          local.G_inverse_B.Tvmult(M4_l, local.l);
          G_inverse_B_hat.Tvmult(M5_l, local.l);

          // We can now form the Schur complement $M_3 - M_2^\textsf{H} M_1^{-1}
          // M_2$, together with the corresponding right-hand side $M_5 l -
          // M_2^\textsf{H} M_1^{-1} M_4 l$, and distribute them to the global
          // system. For the right-hand side, we reuse the matrix $M_1^{-1} M_2$
          // since $M_2^\textsf{H} M_1^{-1} = (M_1^{-1} M_2)^\textsf{H}$.
          M1_inverse_M2 = M2;
          local.M1.solve(M1_inverse_M2);

          M2.Tmmult(M2H_M1_inverse_M2, M1_inverse_M2);
          M3.add(-1., M2H_M1_inverse_M2);
          cell_matrix = M3;

          M1_inverse_M2.Tvmult(cell_rhs, M4_l);
          cell_rhs.sadd(-1., 1., M5_l);

          constraints.distribute_local_to_global(
            cell_matrix,
            cell_rhs,
            get_dof_indices_by_field(cell, local.n_skeleton),
            system_matrix,
            system_rhs);

          // There is one last detail to take care of. The degrees of freedom
          // inside the cells are not part of the local matrix, so their rows in
          // the global matrix are empty, which makes it singular. The CG method
          // would not notice, because the corresponding entries of the
          // right-hand side are zero. Nonetheless, this would be a nasty
          // surprise for anyone who wants to add a preconditioner, so we put a
          // one on the diagonal of these rows.
          cell->get_dof_indices(dof_indices);
          for (unsigned int i = fe_trial_skeleton.get_first_hex_index();
               i < dof_indices.size();
               ++i)
            system_matrix.add(dof_indices[i], dof_indices[i], 1.);
        }

    system_matrix.compress(VectorOperation::add);
    system_rhs.compress(VectorOperation::add);
  }

  // @sect3{DPGMaxwell::solve_linear_system_skeleton}

  // As in step-100, this function has nothing specific to DPG per se. Even
  // though the original problem is indefinite, the linear system is symmetric
  // and positive definite, so we can use the Conjugate Gradient method. We do
  // not use any preconditioner, which means that the number of iterations can
  // be quite high. The tolerance is relative to the norm of the right-hand
  // side, so that the stopping criterion does not depend on the scaling of the
  // equations.
  template <int dim>
  void DPGMaxwell<dim>::solve_linear_system_skeleton()
  {
    TimerOutput::Scope t(computing_timer, "Solve");

    LA::MPI::Vector distributed_solution(
      dof_handler_trial_skeleton.locally_owned_dofs(), mpi_communicator);

    SolverControl solver_control(dof_handler_trial_skeleton.n_dofs(),
                                 1e-8 * system_rhs.l2_norm());
    SolverCG<LA::MPI::Vector> solver(solver_control);
    solver.solve(system_matrix,
                 distributed_solution,
                 system_rhs,
                 PreconditionIdentity());

    constraints.distribute(distributed_solution);
    solution_skeleton = distributed_solution;

    pcout << "   Number of CG iterations:               "
          << solver_control.last_step() << std::endl;
    convergence_table.add_value("iterations", solver_control.last_step());
  }

  // @sect3{DPGMaxwell::reconstruct_interior_solution}

  // Now that we know the solution on the skeleton, we can recover the one in
  // the interior of the cells with the relation $u_h = M_1^{-1} (M_4 l - M_2
  // \hat{u}_h)$. By replacing $M_4$ and $M_2$ by their definitions, we can
  // rewrite it as:
  // @f{align*}{
  //   u_h = M_1^{-1} (G^{-1}B)^\textsf{H} (l - \hat{B}\hat{u}_h).
  // @f}
  // This form is interesting because it only requires matrix-vector products,
  // and because $l - \hat{B}\hat{u}_h$ is already the first part of the
  // residual $r = l - \hat{B}\hat{u}_h - B u_h$.

  // This brings us to the error estimator. Once $u_h$ is known, we complete the
  // residual, compute its representation in the test space $\Psi^r = G^{-1} r$,
  // and obtain the indicator of the cell from $\eta_K^2 = (\Psi^r)^\textsf{H} G
  // \Psi^r = r^\textsf{H} \Psi^r$. Everything happens on the current cell, so
  // there is no need to store $\Psi^r$ in a global vector.
  template <int dim>
  void DPGMaxwell<dim>::reconstruct_interior_solution()
  {
    TimerOutput::Scope t(computing_timer, "Reconstruction");

    LocalSystem<dim> local(fe_test,
                           fe_trial_interior.base_element(0),
                           fe_trial_skeleton.base_element(0));

    Vector<double> cell_solution_skeleton(n_fields * local.n_skeleton);
    Vector<double> cell_solution_interior(n_fields * local.n_interior);
    Vector<double> residual(local.l.size());
    Vector<double> psi(local.l.size());
    Vector<double> tmp(local.l.size());

    LA::MPI::Vector distributed_solution(
      dof_handler_trial_interior.locally_owned_dofs(), mpi_communicator);

    double squared_estimate = 0.;

    for (const auto &cell : dof_handler_trial_interior.active_cell_iterators())
      if (cell->is_locally_owned())
        {
          assemble_local_system(cell, local);

          const std::vector<types::global_dof_index> dof_indices_skeleton =
            get_dof_indices_by_field(cell->as_dof_handler_iterator(
                                       dof_handler_trial_skeleton),
                                     local.n_skeleton);
          for (unsigned int i = 0; i < dof_indices_skeleton.size(); ++i)
            cell_solution_skeleton(i) =
              solution_skeleton(dof_indices_skeleton[i]);

          local.B_hat.vmult(tmp, cell_solution_skeleton);
          residual = local.l;
          residual -= tmp;

          local.G_inverse_B.Tvmult(cell_solution_interior, residual);
          local.M1.solve(cell_solution_interior);
          distributed_solution.add(get_dof_indices_by_field(cell,
                                                            local.n_interior),
                                   cell_solution_interior);

          local.B.vmult(tmp, cell_solution_interior);
          residual -= tmp;
          psi = residual;
          local.G.solve(psi);

          const double squared_indicator = residual * psi;
          error_indicators(cell->active_cell_index()) =
            std::sqrt(squared_indicator);
          squared_estimate += squared_indicator;
        }

    distributed_solution.compress(VectorOperation::add);
    solution_interior = distributed_solution;

    const double estimate =
      std::sqrt(Utilities::MPI::sum(squared_estimate, mpi_communicator));
    pcout << "   Error estimate:                        " << estimate
          << std::endl;
    convergence_table.add_value("estimate", estimate);
  }

  // @sect3{DPGMaxwell::refine_grid}

  // The error indicators are already available, so this function is quite
  // short. We use the same strategy as in the article on which this tutorial is
  // based. The cells are ranked according to their indicator, and we refine the
  // ones with the largest values until they account for 30% of the sum of all
  // the indicators. Similarly, we coarsen the cells with the smallest values
  // that account for 5% of it.
  template <int dim>
  void DPGMaxwell<dim>::refine_grid()
  {
    TimerOutput::Scope t(computing_timer, "Refinement");

    parallel::distributed::GridRefinement::refine_and_coarsen_fixed_fraction(
      triangulation, error_indicators, 0.3, 0.05);
    triangulation.execute_coarsening_and_refinement();
  }

  // @sect3{DPGMaxwell::output_results}

  // This function writes the interior solution in the VTU format, with one file
  // per group of processes, as in step-40. We also output the error indicators,
  // which are interesting to look at, and the subdomain of each process.
  // Because the fields are piecewise polynomials of degree 2 with the default
  // parameters, we ask for higher-order cells to get an accurate representation
  // of the solution.
  template <int dim>
  void DPGMaxwell<dim>::output_results(const unsigned int cycle)
  {
    TimerOutput::Scope t(computing_timer, "Output");

    std::vector<std::string> solution_names;
    for (const std::string name : {"E_real", "E_imag", "H_real", "H_imag"})
      solution_names.insert(solution_names.end(), dim, name);

    const std::vector<DataComponentInterpretation::DataComponentInterpretation>
      component_interpretation(
        n_fields * dim,
        DataComponentInterpretation::component_is_part_of_vector);

    DataOut<dim> data_out;
    data_out.attach_dof_handler(dof_handler_trial_interior);
    data_out.add_data_vector(solution_interior,
                             solution_names,
                             DataOut<dim>::type_dof_data,
                             component_interpretation);

    Vector<float> subdomain(triangulation.n_active_cells());
    subdomain = triangulation.locally_owned_subdomain();
    data_out.add_data_vector(subdomain, "subdomain");
    data_out.add_data_vector(error_indicators, "error_indicator");

    DataOutBase::VtkFlags flags;
    flags.write_higher_order_cells = true;
    data_out.set_flags(flags);

    data_out.build_patches(fe_trial_interior.degree);
    data_out.write_vtu_with_pvtu_record(
      "./", "solution", cycle, mpi_communicator, 2, 8);
  }

  // @sect3{DPGMaxwell::run}

  // This function is the main loop of the program using all the previously
  // defined functions. We start from the eight cells of the coarse mesh, and
  // let the error estimator decide where to refine for the subsequent cycles.

  // What we are interested in at the end is how the error estimate decreases as
  // the mesh is refined. For this purpose, the convergence table is not only
  // printed on the screen, but also written to the file
  // <code>error_estimate.dat</code> in a format that Gnuplot can read. The
  // script <code>plot_error_estimate.gpl</code>, which is located in the same
  // directory as the source code of this program, uses it to plot the error
  // estimate as a function of the number of degrees of freedom and to compare
  // it with the results of other codes. Since the last cycles take much more
  // time than the first ones, we update the file after each cycle so that the
  // plot can be made while the program is still running.
  template <int dim>
  void DPGMaxwell<dim>::run(const unsigned int n_cycles)
  {
    const bool is_root =
      (Utilities::MPI::this_mpi_process(mpi_communicator) == 0);

    pcout << "Running on " << Utilities::MPI::n_mpi_processes(mpi_communicator)
          << " MPI rank(s)." << std::endl;

    for (unsigned int cycle = 0; cycle < n_cycles; ++cycle)
      {
        pcout << "Cycle " << cycle << ':' << std::endl;
        convergence_table.add_value("cycle", cycle);

        if (cycle == 0)
          make_grid();
        else
          refine_grid();

        setup_system();
        assemble_system();
        solve_linear_system_skeleton();
        reconstruct_interior_solution();
        output_results(cycle);

        convergence_table.set_precision("estimate", 5);
        if (is_root)
          {
            std::ofstream output("error_estimate.dat");
            convergence_table.write_text(
              output, TableHandler::table_with_separate_column_description);
          }

        computing_timer.print_summary();
        computing_timer.reset();
      }

    if (is_root)
      convergence_table.write_text(std::cout);
  }
} // namespace Step107

// @sect3{The <code>main</code> function}

// This is the main function of the program. It initializes MPI, defines the
// necessary variables for our Fichera oven, i.e., the <code>degree</code> $p$
// of the trial space, the degree difference <code>delta_degree</code> between
// the test and trial spaces, the angular frequency <code>omega</code>, the
// relative material properties <code>epsilon_r</code> and <code>mu_r</code>,
// and the number of adaptation cycles, and finally calls the run method of the
// <code>DPGMaxwell</code> class.
int main(int argc, char *argv[])
{
  try
    {
      dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc,
                                                                  argv,
                                                                  1);

      const unsigned int         degree       = 2;
      const unsigned int         delta_degree = 1;
      const double               omega        = 5.;
      const std::complex<double> epsilon_r    = 1.;
      const std::complex<double> mu_r         = 1.;
      const unsigned int         n_cycles     = 7;

      Step107::DPGMaxwell<3> dpg_maxwell(
        degree, delta_degree, omega, epsilon_r, mu_r);
      dpg_maxwell.run(n_cycles);
    }
  catch (std::exception &exc)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Exception on processing: " << std::endl
                << exc.what() << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }
  catch (...)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Unknown exception!" << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }

  return 0;
}
