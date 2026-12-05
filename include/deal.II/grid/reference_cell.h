// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2020 - 2026 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#ifndef dealii_tria_reference_cell_h
#define dealii_tria_reference_cell_h

#include <deal.II/base/config.h>

#include <deal.II/base/array_view.h>
#include <deal.II/base/geometry_info.h>
#include <deal.II/base/ndarray.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/base/utilities.h>

#include <deal.II/grid/refinement_choice.h>
#include <deal.II/grid/tria_orientation.h>

#include <boost/container/small_vector.hpp>

#include <iosfwd>
#include <string>

DEAL_II_NAMESPACE_OPEN

// Forward declarations
#ifndef DOXYGEN
template <int dim, int spacedim>
class Mapping;

template <int dim>
class Quadrature;

template <int dim>
class ReferenceCell;
#endif


namespace internal
{
  /**
   * A helper function to create a ReferenceCell object from an integer.
   * ReferenceCell objects are "singletons" (actually, "multitons" -- there are
   * multiple, but they are only a handful and these are all that can be used).
   * What is then necessary is to have a way to create these with their internal
   * id to distinguish the few possible ones in existence. We could do this via
   * a public constructor of ReferenceCell, but that would allow users to create
   * ones outside the range we envision, and we don't want to do that. Rather,
   * the constructor that takes an integer is made `private` but we have this
   * one function in an internal namespace that is a friend of the class and can
   * be used to create the objects.
   */
  template <int dim>
  constexpr ReferenceCell<dim>
  make_reference_cell_from_int(const std::uint8_t kind);
} // namespace internal



/**
 * A type that describes the kinds of reference cells that can be
 * used.  This includes quadrilaterals and hexahedra (i.e.,
 * "hypercubes"), triangles and tetrahedra (simplices), and the
 * pyramids and wedges necessary when using mixed 3d meshes. This
 * class then describes geometric, topological, and other kinds of
 * information about these kinds of reference cells. This includes how
 * many vertices or faces a certain kind of reference cell has
 * (topological information), where these vertices lie, what the
 * cell's volume or center of mass is (geometric information), and how
 * to output these cells in various output formats or what appropriate
 * quadrature rules are. The documentation of this class is separated
 * into a number of sections to group the many member functions into
 * different categories such as those mentioned above.
 *
 * Objects of this type should not be created in user code, and as a
 * consequence the class does not have a user-accessible constructor
 * other than the default constructor (which creates an invalid object).
 * Rather, there is a finite number of specific reference cell objects
 * defined in the ReferenceCells namespace that completely enumerate
 * all of the possible values. User codes should therefore rely
 * exclusively on assigning ReferenceCell objects from these special
 * objects, and comparing against those special objects.
 *
 * The purposes and intents of this class are described in the
 * @ref GlossReferenceCell "reference cell"
 * glossary entry.
 *
 * @ingroup grid geomprimitives reordering
 */
template <int dim>
class ReferenceCell
{
public:
  /**
   * Return the correct ReferenceCell for a given structural
   * dimension and number of vertices. For example, if `dim==2` and
   * `n_vertices==4`, this function will return ReferenceCells::Quadrilateral.
   * But if `dim==3` and `n_vertices==4`, it will return
   * ReferenceCells::Tetrahedron.
   *
   * @deprecated Use ReferenceCells::n_vertices_to_reference_cell() instead.
   */
  DEAL_II_DEPRECATED_WITH_COMMENT(
    "Use ReferenceCells::n_vertices_to_reference_cell() instead")
  static ReferenceCell
  n_vertices_to_type(const int dim_, const unsigned int n_vertices);

  /**
   * Default constructor. Initialize this object as an invalid object. The
   * end result is that the current object equals ReferenceCells::Invalid.
   *
   * Generally, ReferenceCell objects are created by assignment from
   * the special objects in namespace ReferenceCells, which is the only
   * way to obtain a valid object.
   */
  constexpr ReferenceCell();

  /**
   * @name Querying information about the kind of reference cells
   * @{
   */

  /**
   * Return `true` if the object is a ReferenceCells::Vertex,
   * ReferenceCells::Line, ReferenceCells::Quadrilateral, or
   * ReferenceCells::Hexahedron.
   */
  constexpr bool
  is_hyper_cube() const;

  /**
   * Return true if the object is a Vertex, Line, Triangle, or Tetrahedron.
   */
  constexpr bool
  is_simplex() const;

  /**
   * Return the dimension of the reference cell represented by the current
   * object. This value, of course, simply equals the `dim` template
   * argument of this class.
   */
  constexpr unsigned int
  get_dimension() const;

  /**
   * @}
   */

  /**
   * @name Shape functions, mappings, quadratures defined on a reference cell
   * @{
   */

  /**
   * Compute the value of the $i$-th linear shape function at location $\xi$
   * for the current reference-cell type.
   *
   * For ReferenceCells::Vertex, the reference cell is a zero-dimensional point
   * in a zero-dimensional space: i.e., asking about the value of a polynomial
   * doesn't make sense since there cannot be any independent variables. To
   * enable dimension-independent programming we define the zero-dimensional
   * value to be 1.
   */
  double
  d_linear_shape_function(const Point<dim> &xi, const unsigned int i) const;

  /**
   * Compute the gradient of the $i$-th linear shape function at location
   * $\xi$ for the current reference-cell type.
   */
  Tensor<1, dim>
  d_linear_shape_function_gradient(const Point<dim>  &xi,
                                   const unsigned int i) const;

  /**
   * Return a default mapping of degree @p degree matching the current
   * reference cell. If this reference cell is a hypercube, then the returned
   * mapping is a MappingQ; otherwise, it is an object of type
   * MappingFE initialized with FE_SimplexP (if the reference cell is a
   * triangle or tetrahedron), with FE_PyramidP (if the reference
   * cell is a pyramid), or with FE_WedgeP (if the reference cell is
   * a wedge).
   */
  template <int spacedim = dim>
  std::unique_ptr<Mapping<dim, spacedim>>
  get_default_mapping(const unsigned int degree) const;

  /**
   * Return a default linear mapping matching the current reference cell.
   * If this reference cell is a hypercube, then the returned mapping
   * is a MappingQ1; otherwise, it is an object of type MappingFE
   * initialized with FE_SimplexP (if the reference cell is a triangle or
   * tetrahedron), with FE_PyramidP (if the reference cell is a
   * pyramid), or with FE_WedgeP (if the reference cell is a wedge).
   * In other words, the term "linear" in the name of the function has to be
   * understood as $d$-linear (i.e., bilinear or trilinear) for some of the
   * coordinate directions.
   */
  template <int spacedim = dim>
  const Mapping<dim, spacedim> &
  get_default_linear_mapping() const;

  /**
   * Return a Gauss-type quadrature matching the given reference cell (QGauss,
   * QGaussSimplex, QGaussPyramid, QGaussWedge).
   *
   * @param[in] n_points_1d The number of quadrature points in each direction
   * (QGauss) or an indication of what polynomial degree needs to be
   * integrated exactly for the other types.
   */
  Quadrature<dim>
  get_gauss_type_quadrature(const unsigned n_points_1d) const;

  /**
   * Return a quadrature object that has a single quadrature point at the
   * barycenter of the cell with quadrature weight equal to the volume of the
   * reference cell. This quadrature formula is exact for integrals of constant
   * and linear integrands.
   *
   * The object returned by this function generalizes what the QMidpoint class
   * represents to other reference cells.
   */
  Quadrature<dim>
  get_midpoint_quadrature() const;

  /**
   * Return a quadrature rule whose quadrature points are the vertices of the
   * given reference cell. For 1d line segments, this corresponds to the
   * quadrature points of the trapezoidal rule, which by taking tensor products
   * easily generalizes also to other hypercube elements (see also QTrapezoid).
   * For all reference cell shapes, the quadrature points are ordered
   * in the same order as the vertices of the reference cell.
   *
   * @note The weights of the quadrature object are left unfilled and
   *   consequently the object cannot usefully be used for actually
   *   computing integrals. This is in contrast to, for example, the QTrapezoid
   *   class that correctly sets quadrature weights.
   */
  const Quadrature<dim> &
  get_nodal_type_quadrature() const;

  /**
   * @}
   */

  /**
   * @name Querying the number of building blocks of a reference cell
   * @{
   */

  /**
   * Return the number of vertices that make up the reference
   * cell in question. A vertex is a "corner" (a zero-dimensional
   * object) of the reference cell.
   */
  constexpr unsigned int
  n_vertices() const;

  /**
   * Return an object that can be thought of as an array containing all
   * indices from zero to n_vertices().
   */
  std_cxx20::ranges::iota_view<unsigned int, unsigned int>
  vertex_indices() const;

  /**
   * Return the location of the `v`th vertex of the reference
   * cell that corresponds to the current object.
   *
   * Because the ReferenceCell class does not have a `dim` argument,
   * it has to be explicitly specified in the call to this function.
   */
  Point<dim>
  vertex(const unsigned int v) const;

  /**
   * Return the number of lines that make up the reference
   * cell in question. A line is an "edge" (a one-dimensional
   * object) of the reference cell.
   */
  constexpr unsigned int
  n_lines() const;

  /**
   * Return an object that can be thought of as an array containing all
   * indices from zero to n_lines().
   */
  std_cxx20::ranges::iota_view<unsigned int, unsigned int>
  line_indices() const;

  /**
   * Return the number of faces that make up the reference
   * cell in question. A face is a `(dim-1)`-dimensional
   * object bounding the reference cell.
   */
  constexpr unsigned int
  n_faces() const;

  /**
   * Return an object that can be thought of as an array containing all
   * indices from zero to n_faces().
   */
  std_cxx20::ranges::iota_view<unsigned int, unsigned int>
  face_indices() const;

  /**
   * Return an object that can be thought of as an array containing the indices
   * of the given cell's faces of the desired type @p face_ref_type. Indices
   * form a continuous range that is empty in case no face of such type exists.
   */
  std_cxx20::ranges::iota_view<unsigned int, unsigned int>
  face_indices_by_type(const ReferenceCell<dim - 1> &face_ref_type) const;

  /**
   * Return the number of refinement directions of the cell.
   */
  constexpr unsigned int
  n_isotropic_refinement_choices() const;

  /**
   * Return the refinement possibility @p ref_choice.
   */
  IsotropicRefinementChoice
  get_isotropic_refinement_choice(const unsigned int ref_choice) const;

  /**
   * Return the number of cells one would get by isotropically
   * refining the current cell. Here, "isotropic refinement"
   * means that we subdivide in each "direction" of a cell.
   * For example, a square would be refined into four children
   * by introducing new vertices along each edge and a new
   * vertex in the cell center. For triangles, one would introduce
   * new vertices at the center of each edge, and connect them to
   * obtain four children. Similar constructions can be done for
   * the other reference cell types.
   */
  constexpr unsigned int
  n_isotropic_children() const;

  /**
   * Return the number of cells one would get by refining the current cell
   * with @p refinement_choice, which must be compatible with the current cell
   * (see is_compatible_with()).
   */
  unsigned int
  n_children(const RefinementChoice<dim> &refinement_choice) const;

  /**
   * Return the number of cells one would get by refining the
   * current cell with the given refinement case.
   *
   * @deprecated Use the version of this function which takes a
   * RefinementChoice instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT(
    "Use the version of this function which takes a RefinementChoice instead.")
  unsigned int
  n_children(const RefinementCase<dim> ref_case) const;

  /**
   * Return the number of cells one would get by isotropically refining the
   * current cell.
   *
   * @deprecated Use n_isotropic_children() instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT("Use n_isotropic_children() instead.")
  unsigned int
  n_children() const;

  /**
   * Return an object that can be thought of as an array containing all
   * indices from zero to n_isotropic_children().
   */
  std_cxx20::ranges::iota_view<unsigned int, unsigned int>
  isotropic_child_indices() const;

  /**
   * Convert an internal::SubfaceCase into its equivalent RefinementChoice.
   * For example, SubfacePossibilities<3>::Possibilities::y1x2x is
   * geometrically equivalent to RefinementChoices::Isotropic<2>.
   *
   * @return A pair consisting of the equivalent subface number and refinement
   * choice.
   *
   * @note In 1d faces cannot be refined - however, to enable dimension-independent
   * programming, this function always returns `(0, isotropic_refinement)`.
   *
   * @note In 2d, since there is only one possible kind of refinement
   * (isotropic), deal.II has historically ignored @p subface_case in this
   * context and only read @p subface_no. Hence, in 2d, this function does the
   * same thing and returns `(subface_no, isotropic_refinement)`.
   *
   * @note In 3d, for backwards compatibility, we treat
   * internal::SubfaceCase::case_none as internal::SubfaceCase::case_isotropic.
   */
  std::pair<unsigned int, RefinementChoice<dim - 1>>
  equivalent_refinement_choice(
    const types::geometric_orientation combined_face_orientation,
    const internal::SubfaceCase<dim>   subface_case,
    const unsigned int                 subface_no) const;

  /**
   * Same as equivalent_refinement_choice(), but return a RefinementCase.
   *
   * @deprecated Use equivalent_refinement_choice() instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT(
    "Use equivalent_refinement_choice() instead.")
  std::pair<unsigned int, RefinementCase<dim - 1>>
  equivalent_refinement_case(
    const types::geometric_orientation combined_face_orientation,
    const internal::SubfaceCase<dim>   subface_case,
    const unsigned int                 subface_no) const;

  /**
   * Return an ArrayView of the possible ways (e.g., RefinementChoices::CutX)
   * in which the current ReferenceCell may be refined. This ArrayView does
   * not include RefinementChoices::None. For example, for a tetrahedron this
   * returns RefinementChoices::Cut49, RefinementChoices::Cut57, and
   * RefinementChoices::Cut68 and for a triangle this returns
   * RefinementChoices::Isotropic.
   */
  ArrayView<const RefinementChoice<dim>>
  refinement_choices() const;

  /**
   * Return an array index, starting at zero, for @p refinement_choice. This
   * is the position of @p refinement_choice in the array returned by
   * refinement_choices() and is useful for storing data which depends on how
   * a cell is refined (e.g., prolongation and restriction matrices).
   *
   * @p refinement_choice must be compatible with the current cell (see
   * is_compatible_with()) and may not be RefinementChoices::None.
   */
  unsigned int
  refinement_choice_index(const RefinementChoice<dim> &refinement_choice) const;

  /**
   * Return an ArrayView of the possible refinements (e.g.,
   * `RefinementPossibilities<2>::cut_x`) of the current ReferenceCell. This
   * ArrayView will not include `RefinementPossibilities<dim>::no_refinement`:
   * instead, for elements which do not yet support refinement (e.g.,
   * ReferenceCell<dim>::Pyramid) the ArrayView will be empty.
   *
   * @deprecated Use refinement_choices() instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT("Use refinement_choices() instead.")
  ArrayView<const RefinementCase<dim>>
  refinement_cases() const;

  /**
   * Return whether or not the current ReferenceCell may be refined with
   * @p refinement_choice. RefinementChoices::None is compatible with every
   * ReferenceCell. Hypercubes support every non-tetrahedral RefinementChoice
   * (e.g., RefinementChoices::CutX or RefinementChoices::Isotropic) and
   * tetrahedra only support RefinementChoices::Cut49,
   * RefinementChoices::Cut57, and RefinementChoices::Cut68. All other
   * ReferenceCells only support RefinementChoices::Isotropic.
   */
  constexpr bool
  is_compatible_with(const RefinementChoice<dim> &refinement_choice) const;

  /**
   * Return the reference-cell type of face @p face_index of the current
   * object. For example, if the current object is
   * ReferenceCells::Tetrahedron, then `face_index` must be
   * in the interval $[0,4)$ and the function will always return
   * ReferenceCells::Triangle. If the current object is
   * ReferenceCells::Hexahedron, then `face_index` must be
   * in the interval $[0,6)$ and the function will always return
   * ReferenceCells::Quadrilateral. For wedges and pyramids, the
   * returned object may be either ReferenceCells::Triangle or
   * ReferenceCells::Quadrilateral, depending on the given index.
   */
  constexpr ReferenceCell<dim - 1>
  face_reference_cell(const unsigned int face_index) const;

  /**
   * @}
   */

  /**
   * @name Relationships between objects in the cell and on faces
   * @{
   */

  /**
   * Return which child cells are adjacent to a certain face of the
   * parent cell.
   *
   * For example, in 2d the layout of a quadrilateral cell is as follows:
   * @verbatim
   *      3
   *   2-->--3
   *   |     |
   * 0 ^     ^ 1
   *   |     |
   *   0-->--1
   *      2
   * @endverbatim
   * Vertices and faces are indicated with their numbers, faces also with
   * their directions.
   *
   * Now, when refined, the layout is like this:
   * @verbatim
   * *---*---*
   * | 2 | 3 |
   * *---*---*
   * | 0 | 1 |
   * *---*---*
   * @endverbatim
   *
   * Thus, the child cells on face 0 are (ordered in the direction of the
   * face) 0 and 2, on face 3 they are 2 and 3, etc.
   *
   * For three spatial dimensions, the exact order of the children is laid
   * down in the general documentation of this class.
   *
   * The <tt>face_orientation</tt> argument is meant exclusively for
   * quadrilaterals and hexahedra at the moment. It determines how this function
   * handles faces oriented in the standard and non-standard orientation. It
   * represents a bit-code for the overall <tt>face_orientation</tt>,
   * <tt>face_flip</tt> and <tt>face_rotation</tt> and defaults to the standard
   * orientation. The concept of combined orientations is explained in this
   * @ref GlossCombinedOrientation "glossary" entry.
   */
  unsigned int
  child_cell_on_face(
    const unsigned int                 face,
    const unsigned int                 subface,
    const types::geometric_orientation combined_orientation) const;

  /**
   * Same as above, but for a cell refined with @p cell_refinement_choice
   * whose face @p face_no is refined with @p face_refinement_choice. The face
   * refinement may be finer than the one induced by the cell's refinement
   * (e.g., if a neighbor is refined): in that case @p subface refers to the
   * finer refinement of the face and the returned child is the one which
   * contains that subface.
   *
   * This is the equivalent of GeometryInfo::child_cell_on_face().
   *
   * @note Faces of one-dimensional cells (i.e., vertices) cannot be
   * refined, so this function may only be called for dim > 1.
   */
  unsigned int
  child_cell_on_face(
    const unsigned int                 face_no,
    const unsigned int                 subface,
    const types::geometric_orientation combined_orientation,
    const RefinementChoice<dim>       &cell_refinement_choice,
    const RefinementChoice<dim - 1>   &face_refinement_choice) const;

  /**
   * Return the refinement of face @p face_no created by refining the current
   * cell with @p cell_refinement_choice. The face's orientation relative to
   * the cell is given by @p combined_orientation.
   *
   * Faces of cells which are refined isotropically (including the three
   * tetrahedral refinements RefinementChoices::Cut49,
   * RefinementChoices::Cut57, and RefinementChoices::Cut68) are refined
   * isotropically.
   *
   * This is the equivalent of GeometryInfo::face_refinement_case().
   *
   * @note Faces of one-dimensional cells (i.e., vertices) cannot be
   * refined, so this function may only be called for dim > 1.
   */
  RefinementChoice<dim - 1>
  face_refinement_choice(
    const RefinementChoice<dim>       &cell_refinement_choice,
    const unsigned int                 face_no,
    const types::geometric_orientation combined_orientation) const;

  /**
   * Return the minimal refinement of the current cell which refines face
   * @p face_no (with orientation @p combined_orientation) at least with
   * @p face_refinement_choice.
   *
   * @note Since a tetrahedron can be refined in three distinct ways, this
   * function is not defined for tetrahedra.
   *
   * This is the equivalent of
   * GeometryInfo::min_cell_refinement_case_for_face_refinement().
   *
   * @note Faces of one-dimensional cells (i.e., vertices) cannot be
   * refined, so this function may only be called for dim > 1.
   */
  RefinementChoice<dim>
  min_cell_refinement_choice_for_face_refinement(
    const RefinementChoice<dim - 1>   &face_refinement_choice,
    const unsigned int                 face_no,
    const types::geometric_orientation combined_orientation) const;

  /**
   * Return the refinement of line @p line_no created by refining the current
   * cell with @p cell_refinement_choice.
   *
   * This is the equivalent of GeometryInfo::line_refinement_case().
   */
  RefinementChoice<1>
  line_refinement_choice(const RefinementChoice<dim> &cell_refinement_choice,
                         const unsigned int           line_no) const;

  /**
   * Return the minimal refinement of the current cell which refines line
   * @p line_no.
   *
   * @note Since a tetrahedron can be refined in three distinct ways, this
   * function is not defined for tetrahedra.
   *
   * This is the equivalent of
   * GeometryInfo::min_cell_refinement_case_for_line_refinement().
   */
  RefinementChoice<dim>
  min_cell_refinement_choice_for_line_refinement(
    const unsigned int line_no) const;

  /**
   * For a given vertex in a cell, return a pair of a face index and a
   * vertex index within this face.
   *
   * @note In practice, a vertex is of course generally part of more than one
   *   face, and one could return different faces and the corresponding
   *   index within. Which face this function chooses is often not of
   *   importance (and not exposed by this function on purpose).
   */
  std::array<unsigned int, 2>
  standard_vertex_to_face_and_vertex_index(const unsigned int vertex) const;

  /**
   * For a given line in a cell, return a pair of a face index and a
   * line index within this face.
   *
   * @note In practice, a line is of course generally part of more than one
   *   face, and one could return different faces and the corresponding
   *   index within. Which face this function chooses is often not of
   *   importance (and not exposed by this function on purpose).
   */
  std::array<unsigned int, 2>
  standard_line_to_face_and_line_index(const unsigned int line) const;

  /**
   * Map line vertex number to cell vertex number, i.e., return the cell vertex
   * number of the <tt>vertex</tt>th vertex of line <tt>line</tt>.
   *
   * The order of the lines, as well as their direction (which in turn
   * determines which vertices are first and second on a line) is the canonical
   * one in deal.II, as described in the general documentation of this class.
   */
  unsigned int
  line_to_cell_vertices(const unsigned int line,
                        const unsigned int vertex) const;

  /**
   * Map face line number to cell line number. In other words, for a given
   * face and a line (edge) of this face, return the how many'th line within
   * this cell we are talking about.
   *
   * If the current object is ReferenceCells::Vertex or ReferenceCells::Line,
   * then this function throws an exception because for these reference cells,
   * faces have no lines. For two-dimensional reference cells (i.e., if the
   * current object is ReferenceCells::Triangle or
   * ReferenceCells::Quadrilateral), each face consists of (is identical to)
   * exactly one line and the function consequently returns `face`. For
   * three-dimensional reference cells, each face is bounded by several lines
   * and the the function's mapping is more complicated.
   *
   * @pre `face < this->n_faces()`
   * @pre `line < this->face_reference_cell(face).n_lines()`
   * @post The return value `r` satisfies `r<n_lines()`.
   */
  unsigned int
  face_to_cell_lines(const unsigned int                 face,
                     const unsigned int                 line,
                     const types::geometric_orientation face_orientation) const;

  /**
   * Map face vertex number to cell vertex number. In other words, for a given
   * face and a vertex of this face, return the how many'th vertex within
   * this cell we are talking about.
   *
   * If the current object is ReferenceCells::Vertex,
   * then this function throws an exception because vertex objects have no
   * faces. For ReferenceCells::Line, the faces each have (and are identical to)
   * one vertex and so the function simply returns `face`. For two- and
   * three-dimensional reference cells each face is bounded by several vertices
   * and the the function's mapping is more complicated.
   *
   * @pre `face < this->n_faces()`
   * @pre `vertex < this->face_reference_cell(face).n_vertices()`
   * @post The return value `r` satisfies `r<n_vertices()`.
   */
  unsigned int
  face_to_cell_vertices(
    const unsigned int                 face,
    const unsigned int                 vertex,
    const types::geometric_orientation face_orientation) const;

  /**
   * Map the vertex number of a specific line of a face to cell vertex number.
   * In other words, for a given face, a line (edge) of this face, and a vertex
   * of this line, return the how many'th vertex within
   * this cell we are talking about.
   *
   * If the current object is ReferenceCells::Vertex or ReferenceCells::Line,
   * then this function throws an exception because these objects have no
   * faces or because the faces are points that have no lines. For
   * two-dimensional reference cells, each face is composed of (and is identical
   * to) exactly one line and so the function simply returns
   * `face_to_cell_vertices(face, vertex, face_orientation)`. For
   * three-dimensional reference cells each face is bounded by several vertices
   * and the the function's mapping is more complicated.
   *
   * @pre `face < this->n_faces()`
   * @pre `line < this->face_reference_cell(face).n_lines()`
   * @pre `vertex < 2`
   * @post The return value `r` satisfies `r<n_vertices()`.
   */
  unsigned int
  face_and_line_to_cell_vertices(
    const unsigned int                 face,
    const unsigned int                 line,
    const unsigned int                 vertex,
    const types::geometric_orientation face_orientation) const;

  /**
   * For a given face, in standard orientation, return the location of one
   * of its vertices in the ambient space of the cell. For example, for a
   * square or triangular 2d cell, the zeroth vertex of its zeroth face
   * is located at $(0,0)$ -- a location in 2d space.
   *
   * @param[in] face The number of face. This number must be between zero
   *   and `n_faces()`.
   * @param[in] vertex The number of the vertex within the face. This number
   *   must be between zero and `face_reference_cell(face).n_vertices()`.
   * @return The location of the vertex so identified in `dim`-dimensional
   *   space.
   *
   * @post The output of calling `reference_cell.face_vertex_location<dim>(f,v)`
   *   is identical to calling
   *   `reference_cell.vertex<dim>(
   *       reference_cell.face_to_cell_vertices(
                   f, v, numbers::default_geometric_orientation))`.
   */
  Point<dim>
  face_vertex_location(const unsigned int face,
                       const unsigned int vertex) const;

  /**
   * For a given subface, in standard orientation, return the location of one of
   * its vertices.
   *
   * @param[in] face_no Index of the face.
   *
   * @param[in] subface_no Index of the subface within that face.
   *
   * @param[in] subface_vertex_no Index of the vertex within the subface.
   *
   * @param[in] face_refinement_choice The way in which the current face is
   * refined.
   */
  Point<dim>
  subface_vertex_location(
    const unsigned int               face_no,
    const unsigned int               subface_no,
    const unsigned int               subface_vertex_no,
    const RefinementChoice<dim - 1> &face_refinement_choice) const;

  /**
   * Same as above, but with the refinement of the face given by a
   * RefinementCase.
   *
   * @deprecated Use the version of this function which takes a
   * RefinementChoice instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT(
    "Use the version of this function which takes a RefinementChoice instead.")
  Point<dim>
  subface_vertex_location(
    const unsigned int            face_no,
    const unsigned int            subface_no,
    const unsigned int            subface_vertex_no,
    const RefinementCase<dim - 1> face_refinement_case) const;

  /**
   * Get vertex index of vertex @p vertex belonging to face @p face of the
   * current cell while accounting for orientation @p face_orientation .
   */
  unsigned int
  standard_to_real_face_vertex(
    const unsigned int                 vertex,
    const unsigned int                 face,
    const types::geometric_orientation face_orientation) const;

  /**
   * Get line index of line @p line belonging to face @p face of the
   * current cell while accounting for orientation @p face_orientation .
   */
  unsigned int
  standard_to_real_face_line(
    const unsigned int                 line,
    const unsigned int                 face,
    const types::geometric_orientation face_orientation) const;

  /**
   * @brief Convert a line orientation defined relative to a face to the
   * canonical per-cell line orientation.
   *
   * Line orientations are used in both face and line contexts. Since a line is
   * always shared by two faces, it may need to be reversed (relative to the
   * first face) on the second face to guarantee that the per-face lines always
   * point in their canonical directions (e.g., so that lines 0 and 1 of a
   * quadrilateral point up and lines 2 and 3 point right) and that the vertex
   * ordering on that line remains correct.
   *
   * To achieve this, this function computes the per-cell line orientation based
   * on the face's number, orientation and line number.
   *
   * @param[in] face_line_no The index of the line on the face.
   *
   * @param[in] face_no The number of the face.
   *
   * @param[in] face_orientation The orientation of the face.
   *
   * @param[in] line_orientation The orientation of the line on the given face.
   */
  types::geometric_orientation
  face_to_cell_line_orientation(
    const unsigned int                 face_line_no,
    const unsigned int                 face_no,
    const types::geometric_orientation face_orientation,
    const types::geometric_orientation line_orientation) const;

  /**
   * @brief Return the index of the face opposite to a given face on the reference cell.
   *
   * This function returns the face index that is considered opposite to
   * @p face_no on the reference cell. For hypercube elements, faces come
   * in natural opposite pairs, such as left/right or top/bottom for a
   * quadrilateral.
   *
   * For simplex reference cells, the notion of an opposite face is not
   * geometrically meaningful. In these cases, the function returns the next
   * face index by cycling through the indices.
   *
   * For pyramid reference cells, the function returns the index of the
   * quadrilateral face when given the face index of the quadrilateral. For the
   * triangular faces, it returns the opposite triangular face index.
   *
   * For wedge reference cells, the function returns the opposite triangular
   * face when one of the triangular face indices is given. For quadrilateral
   * faces of a wedge, again the function cycles through the face indices of the
   * quadrilaterals.
   *
   * @param[in] face_no Index of a face of the current cell.
   * @return Index of the face considered opposite to @p face_no on the
   *         reference cell.
   */
  unsigned int
  opposite_face_index(const unsigned int face_no) const;

  /**
   * @}
   */

  /**
   * @name Geometric properties of reference cells
   * @name Querying the number of building blocks of a reference cell
   * @{
   */

  /**
   * Return the $d$-dimensional volume of the reference cell that corresponds
   * to the current object, where $d$ is the dimension of the space it lives
   * in. For example, since the quadrilateral reference cell is $[0,1]^2$,
   * its volume is one, whereas the volume of the reference triangle is
   * 0.5 because it occupies the area $\{0 \le x,y \le 1, x+y\le 1\}$.
   *
   * For ReferenceCells::Vertex, the reference cell is a zero-dimensional
   * point in a zero-dimensional space. As a consequence, one cannot
   * meaningfully define a volume for it. The function returns one for
   * this case, because this makes it possible to define useful quadrature
   * rules based on the center of a reference cell and its volume.
   */
  double
  volume() const;

  /**
   * Return the $d - 1$-dimensional measure of the face of a reference cell that
   * corresponds to the current object, where $d$ is the dimension of the space
   * it lives in.
   *
   * In this context the measure of a face depends on both the type of reference
   * cell as well as the face number (i.e., `*this` and @p face_no). For
   * example, the measures of the sides of a ReferenceCells::Triangle are $1$,
   * $\sqrt{2}$, and $1$, respectively, whereas the measures of the sides of a
   * ReferenceCells::Quadrilateral are all $1$.
   *
   * @note Like ReferenceCell<dim>::volume(), this function defines vertices to have
   * a measure of $1$ to enable the definition of one-dimensional face
   * quadratures.
   */
  double
  face_measure(const unsigned int face_no) const;

  /**
   * Return the barycenter (i.e., the center of mass) of the reference
   * cell that corresponds to the current object. The function is not
   * called `center()` because one can define the center of an object
   * in a number of different ways whereas the barycenter of a
   * reference cell $K$ is unambiguously defined as
   * @f[
   *   \mathbf x_K = \frac{1}{V} \int_K \mathbf x \; dx
   * @f]
   * where $V$ is the volume of the reference cell (see also the volume()
   * function).
   */
  Point<dim>
  barycenter() const;

  /**
   * Return true if the given point is inside the reference cell of the present
   * space dimension up to some tolerance. This function accepts an additional
   * parameter (which defaults to zero) which specifies by how much the point
   * position may actually be outside the true reference cell. This is useful
   * because in practice we may often not be able to compute the coordinates of
   * a point in reference coordinates exactly, but only up to numerical
   * roundoff. For example, strictly speaking one would expect that for points
   * on the boundary of the reference cell, the function would return `true` if
   * the tolerance was zero. But in practice, this may or may not actually be
   * true; for example, the point $(1/3, 2/3)$ is on the boundary of the
   * reference triangle because $1/3+2/3 \le 1$, but since neither of its
   * coordinates are exactly representable in floating point arithmetic, the
   * floating point representations of $1/3$ and $2/3$ may or may not add up to
   * anything that is less than or equal to one.
   *
   * The tolerance parameter may be less than zero, indicating that the point
   * should be safely inside the cell.
   */
  bool
  contains_point(const Point<dim> &p, const double tolerance = 0) const;

  /**
   * Return the point on the surface of the reference cell closest (in the
   * Euclidean norm) to @p p.
   */
  Point<dim>
  closest_point(const Point<dim> &p) const;

  /**
   * Return $i$-th unit tangent vector to a face of the reference cell.
   * The vectors are arranged in such an order that the
   * cross product between the two vectors returns the face normal vector.
   *
   * @pre $i$ must be between zero and `dim-1`.
   */
  Tensor<1, dim>
  face_tangent_vector(const unsigned int face_no, const unsigned int i) const;

  /**
   * Return the unit normal vector of a face of the reference cell.
   */
  Tensor<1, dim>
  face_normal_vector(const unsigned int face_no) const;

  /**
   * Return the number of orientations for a face in the ReferenceCell. For
   * example, for hexahedra this is 8 for every face since quadrilaterals have
   * 8 possible orientations.
   */
  unsigned int
  n_face_orientations(const unsigned int face_no) const;

  /**
   * Determine the orientation of the current entity described by its
   * vertices @p vertices_1 relative to an entity described by @p vertices_0.
   * The two arrays given as arguments can be arrays of global vertex
   * indices or local vertex indices, arrays of vertex locations, or
   * arrays of any other objects identifying the vertices and the order
   * in which they are encountered in a cell.
   *
   * The size of the arrays, i.e., the template argument `N`,
   * must be equal to or larger than the number of vertices of the current
   * entity. If it is larger, only those elements of the input and output
   * arrays are read from or written to that correspond to valid vertex
   * indices.
   *
   * @deprecated Use get_combined_orientation() instead.
   */
  template <typename T, std::size_t N>
  DEAL_II_DEPRECATED types::geometric_orientation
  compute_orientation(const std::array<T, N> &vertices_0,
                      const std::array<T, N> &vertices_1) const;

  /**
   * Determine the relative orientation of the current entity described by its
   * vertices @p vertices_1 relative to an entity described by @p vertices_0.
   * Relative orientations are special cases of permutations since every
   * vertex has to appear in the list of vertices of a reoriented cell
   * as well; however, not every permutation can denote the same cell:
   * For example, a square's vertices can be rotated by 90, 180, or
   * 270 degrees, and the cell can be inverted (in essence looking
   * at it from the other side), but one can't just exchange the order of two
   * adjacent vertices because then the resulting cell is no longer a square
   * but an object with two edges that cross each other.
   *
   * The two arrays given as arguments can be arrays of global vertex
   * indices or local vertex indices, arrays of vertex locations, or
   * arrays of any other objects identifying the vertices and the order
   * in which they are encountered in a cell.
   *
   * The size of the input arrays must be equal to the number of vertices of
   * the current entity.
   *
   * @returns A number that describes a relative orientation. For more
   * information see
   * @ref GlossCombinedOrientation "the combined orientation glossary entry".
   */
  template <typename T>
  types::geometric_orientation
  get_combined_orientation(const ArrayView<const T> &vertices_0,
                           const ArrayView<const T> &vertices_1) const;

  /**
   * This is the inverse function to get_combined_orientation(): Given a set of
   * vertex-associated objects (such as vertex indices, locations, etc.) and
   * a desired orientation permutation, return the permuted vertex information.
   *
   * The size of the input array must be equal to the number of vertices of
   * the current entity. The output is an array or permuted quantities of
   * the same size. It is a vector that can store up to and including as many
   * elements as cells can have vertices (namely eight, as in the case of
   * hexahedra in 3d).
   */
  template <typename T>
  boost::container::small_vector<T, 8>
  permute_by_combined_orientation(
    const ArrayView<const T>          &vertices,
    const types::geometric_orientation orientation) const;

  /**
   * Return the inverse orientation. This is the value such that calling
   * permute_by_combined_orientation() with <tt>o</tt> and then calling it again
   * with get_inverse_combined_orientation(o) is the identity operation.
   */
  types::geometric_orientation
  get_inverse_combined_orientation(
    const types::geometric_orientation orientation) const;

  /**
   * Return a vector of faces a given @p vertex_index belongs to.
   */
  ArrayView<const unsigned int>
  faces_for_given_vertex(const unsigned int vertex_index) const;

  /**
   * Return a two-dimensional array `new_quad_lines`, where `new_quad_lines[q]`
   * lists the lines building up the q'th quad required for isotropic
   * refinement. For technical reasons, `new_quad_lines[q]` is of size (12, 4),
   * but only the first (n_faces(), n_lines()) entries are used, with the rest
   * being set to numbers::invalid_unsigned_int.
   *
   * The chosen isotropic refinement is provided by @p refinement_choice,
   * which must be compatible with the current ReferenceCell (see
   * is_compatible_with()) and not RefinementChoices::None.
   */
  const ndarray<unsigned int, 13, 4> &
  new_isotropic_child_face_lines(
    const RefinementChoice<dim> &refinement_choice) const;

  /**
   * Same as above, but with the refinement choice given by its index (see
   * get_isotropic_refinement_choice()).
   *
   * @deprecated Use the version of this function which takes a
   * RefinementChoice instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT(
    "Use the version of this function which takes a RefinementChoice instead.")
  const ndarray<unsigned int, 13, 4> &
  new_isotropic_child_face_lines(const unsigned int refinement_choice) const;

  /**
   * Return a three-dimensional array `quad_lines_vertices`, where
   * `quad_lines_vertices[q][l]` lists the pairs of vertices defining the l'th
   * line of the q'th quad. It is used during isotropic refinement to determine
   * the orientation of the l'th line in the q'th quad. For technical reasons,
   * `quad_lines_vertices` is of the given size but only some entries are used
   * (see occurrences within execute_refinement_isotropic() in tria.cc for more
   * details).
   *
   * The chosen isotropic refinement is provided by @p refinement_choice,
   * which must be compatible with the current ReferenceCell (see
   * is_compatible_with()) and not RefinementChoices::None.
   */
  const ndarray<unsigned int, 13, 4, 2> &
  new_isotropic_child_face_line_vertices(
    const RefinementChoice<dim> &refinement_choice) const;

  /**
   * Same as above, but with the refinement choice given by its index (see
   * get_isotropic_refinement_choice()).
   *
   * @deprecated Use the version of this function which takes a
   * RefinementChoice instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT(
    "Use the version of this function which takes a RefinementChoice instead.")
  const ndarray<unsigned int, 13, 4, 2> &
  new_isotropic_child_face_line_vertices(
    const unsigned int refinement_choice) const;

  /**
   * Return a two-dimensional array `cell_quads`, where `cell_quads[c]` lists
   * the quads of the c'th new child required for isotropic refinement. For
   * technical reasons, `cell_quads[c]` is of size 6, but only the first
   * n_faces() entries are used, with the rest being set to
   * numbers::invalid_unsigned_int.
   *
   * The chosen isotropic refinement is provided by @p refinement_choice,
   * which must be compatible with the current ReferenceCell (see
   * is_compatible_with()) and not RefinementChoices::None.
   */
  const ndarray<unsigned int, 10, 6> &
  new_isotropic_child_cell_faces(
    const RefinementChoice<dim> &refinement_choice) const;

  /**
   * Same as above, but with the refinement choice given by its index (see
   * get_isotropic_refinement_choice()).
   *
   * @deprecated Use the version of this function which takes a
   * RefinementChoice instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT(
    "Use the version of this function which takes a RefinementChoice instead.")
  const ndarray<unsigned int, 10, 6> &
  new_isotropic_child_cell_faces(const unsigned int refinement_choice) const;

  /**
   * Return a two-dimensional array `cell_vertices`, where `cell_vertices[c]`
   * lists the vertices of the c'th new child required for isotropic refinement.
   * For technical reasons, `cell_vertices[c]` is of size 8, but only the first
   * n_vertices() entries are used, with the rest being set to
   * numbers::invalid_unsigned_int.
   *
   * The chosen isotropic refinement is provided by @p refinement_choice,
   * which must be compatible with the current ReferenceCell (see
   * is_compatible_with()) and not RefinementChoices::None.
   */
  const ndarray<unsigned int, 10, 8> &
  new_isotropic_child_cell_vertices(
    const RefinementChoice<dim> &refinement_choice) const;

  /**
   * Same as above, but with the refinement choice given by its index (see
   * get_isotropic_refinement_choice()).
   *
   * @deprecated Use the version of this function which takes a
   * RefinementChoice instead.
   */
  DEAL_II_DEPRECATED_EARLY_WITH_COMMENT(
    "Use the version of this function which takes a RefinementChoice instead.")
  const ndarray<unsigned int, 10, 8> &
  new_isotropic_child_cell_vertices(const unsigned int refinement_choice) const;

  /**
   * @}
   */

  /**
   * @name Translating between deal.II indexing and formats used by other programs
   * @{
   */

  /**
   * Map an ExodusII vertex number to a deal.II vertex number.
   */
  unsigned int
  exodusii_vertex_to_deal_vertex(const unsigned int vertex_n) const;

  /**
   * Map an ExodusII face number to a deal.II face number.
   */
  unsigned int
  exodusii_face_to_deal_face(const unsigned int face_n) const;

  /**
   * Map a UCD vertex number to a deal.II vertex number.
   */
  unsigned int
  ucd_vertex_to_deal_vertex(const unsigned int vertex_n) const;

  /**
   * Map a UNV vertex number to a deal.II vertex number.
   */
  unsigned int
  unv_vertex_to_deal_vertex(const unsigned int vertex_n) const;

  /**
   * Return a VTK linear shape constant that corresponds to the reference cell.
   */
  unsigned int
  vtk_linear_type() const;

  /**
   * Return a VTK quadratic shape constant that corresponds to the reference
   * cell.
   */
  unsigned int
  vtk_quadratic_type() const;

  /**
   * Return a VTK Lagrange shape constant that corresponds to the reference
   * cell.
   */
  unsigned int
  vtk_lagrange_type() const;

  /**
   * Given a set of node indices of the form $(i)$ or $(i,j)$ or $(i,j,k)$
   * (depending on whether the reference cell is in 1d, 2d, or 3d), return
   * the index the VTK format uses for this node for cells that are
   * subdivided as many times in each of the coordinate directions as
   * described by the second argument. For a uniformly subdivided cell,
   * the second argument is an array whose elements will all be equal.
   *
   * The last argument, @p legacy_format, indicates whether to use the
   * old, VTK legacy format (when `true`) or the new, VTU format (when
   * `false`).
   */
  unsigned int
  vtk_lexicographic_to_node_index(
    const std::array<unsigned, dim> &node_indices,
    const std::array<unsigned, dim> &nodes_per_direction,
    const bool                       legacy_format) const;

  /**
   * Map a VTK vertex number to a deal.II vertex number.
   */
  unsigned int
  vtk_vertex_to_deal_vertex(const unsigned int vertex_index) const;

  /**
   * Return the GMSH element type code that corresponds to the reference cell.
   */
  unsigned int
  gmsh_element_type() const;

  /**
   * @}
   */

  /**
   * @name Other functions
   * @{
   */

  /**
   * Return a text representation of the reference cell represented by the
   * current object.
   */
  std::string
  to_string() const;

  /**
   * Conversion operator to an integer.
   */
  constexpr
  operator std::uint8_t() const;

  /**
   * Operator for equality comparison.
   */
  constexpr bool
  operator==(const ReferenceCell<dim> &type) const;

  /**
   * Operator for equality comparison against an object with a
   * dimension other than `dim` (which the compiler would do
   * with the overload of the operator above). Since the
   * dimensions do not match, the comparison is necessarily
   * `false`.
   */
  template <int dim2>
  constexpr bool
  operator==(const ReferenceCell<dim2> &type) const;

  /**
   * Operator for inequality comparison.
   */
  constexpr bool
  operator!=(const ReferenceCell<dim> &type) const;

  /**
   * Operator for inequality comparison against an object with a
   * dimension other than `dim` (which the compiler would do
   * with the overload of the operator above). Since the
   * dimensions do not match, the two objects cannot be the same
   * and this overload consequently always returns `true`.
   */
  template <int dim2>
  constexpr bool
  operator!=(const ReferenceCell<dim2> &type) const;

  /**
   * Write and read the data of this object from a stream for the purpose
   * of serialization using the [BOOST serialization
   * library](https://www.boost.org/doc/libs/1_74_0/libs/serialization/doc/index.html).
   */
  template <class Archive>
  void
  serialize(Archive &archive, const unsigned int /*version*/);

  /**
   * Return the number of bytes used by an instance of this class.
   */
  static constexpr std::size_t
  memory_consumption();

  /**
   * @}
   */

private:
  /**
   * Convert an index into the old list of isotropic refinement choices
   * (see get_isotropic_refinement_choice()) into a RefinementChoice.
   */
  RefinementChoice<dim>
  isotropic_refinement_choice_from_index(const unsigned int index) const;

  /**
   * The variable that stores what this object actually corresponds to.
   */
  std::uint8_t kind;

  /**
   * Constructor. This is the constructor used to create the different
   * `static` member variables of this class. It is `private` but can
   * be called by a function in an internal namespace that is a `friend`
   * of this class.
   */
  explicit constexpr ReferenceCell(const std::uint8_t kind);

  /**
   * Table containing all 'vertex' permutations for a vertex. Defined
   * analogously to line_vertex_permutations et al to make things work the same
   * way in 1d.
   */
  static constexpr ndarray<unsigned int, 1, 1> vertex_vertex_permutations = {
    {{{0}}}};

  /**
   * Table containing all vertex permutations for a line.
   */
  static constexpr ndarray<unsigned int, 3, 4> line_vertex_permutations = {
    {{{0, 1, numbers::invalid_unsigned_int, numbers::invalid_unsigned_int}}, //
     {{1, 0, numbers::invalid_unsigned_int, numbers::invalid_unsigned_int}}}};

  /**
   * Table containing all vertex permutations for all rotations of a triangle.
   */
  static constexpr ndarray<unsigned int, 6, 4> triangle_vertex_permutations = {
    {{{0, 1, 2, numbers::invalid_unsigned_int}},
     {{0, 2, 1, numbers::invalid_unsigned_int}},
     {{2, 0, 1, numbers::invalid_unsigned_int}},
     {{2, 1, 0, numbers::invalid_unsigned_int}},
     {{1, 2, 0, numbers::invalid_unsigned_int}},
     {{1, 0, 2, numbers::invalid_unsigned_int}}}};

  /**
   * Table containing all vertex permutations for all rotations of a
   * quadrilateral.
   */
  static constexpr ndarray<unsigned int, 8, 4>
    quadrilateral_vertex_permutations = {{
      {{0, 1, 2, 3}},
      {{0, 2, 1, 3}},
      {{2, 0, 3, 1}},
      {{2, 3, 0, 1}},
      {{3, 2, 1, 0}},
      {{3, 1, 2, 0}},
      {{1, 3, 0, 2}},
      {{1, 0, 3, 2}},
    }};

  /**
   * Table containing all line permutations for all rotations of a triangle.
   */
  static constexpr ndarray<unsigned int, 6, 3> triangle_line_permutations = {
    {{{0, 1, 2}},
     {{2, 1, 0}},
     {{2, 0, 1}},
     {{1, 0, 2}},
     {{1, 2, 0}},
     {{0, 2, 1}}}};

  /**
   * Table containing all line permutations for all rotations of a
   * quadrilateral.
   */
  static constexpr ndarray<unsigned int, 8, 4> quadrilateral_line_permutations =
    {{
      {{0, 1, 2, 3}},
      {{2, 3, 0, 1}},
      {{3, 2, 0, 1}},
      {{0, 1, 3, 2}},
      {{1, 0, 3, 2}},
      {{3, 2, 1, 0}},
      {{2, 3, 1, 0}},
      {{1, 0, 2, 3}},
    }};

  /**
   * A kind of constructor -- not quite private because it can be
   * called by anyone, but at least hidden in an internal namespace.
   */
  template <int dim_>
  friend constexpr ReferenceCell<dim_>
  internal::make_reference_cell_from_int(const std::uint8_t);

  template <int dim_>
  friend std::ostream &
  operator<<(std::ostream &out, const ReferenceCell<dim_> &reference_cell);

  template <int dim_>
  friend std::istream &
  operator>>(std::istream &in, ReferenceCell<dim_> &reference_cell);
};


/**
 * Output operator that writes the @p reference_cell object to the stream
 * in a text format in which the object is represented by an integer. The
 * details of which integer value represents each kind of reference cell
 * is unimportant and consequently not specified. If you want a string
 * representation of what a ReferenceCell is, use
 * ReferenceCell<dim>::to_string().
 */
template <int dim>
std::ostream &
operator<<(std::ostream &out, const ReferenceCell<dim> &reference_cell);

/**
 * Input operator that reads the @p reference_cell object from the stream
 * in a text format in which the object is represented by an integer. Which
 * specific integer value represents which reference cell is unspecified,
 * but the function uses the same translation as the corresponding
 * output `operator<<`.
 */
template <int dim>
std::istream &
operator>>(std::istream &in, ReferenceCell<dim> &reference_cell);



template <int dim>
inline constexpr ReferenceCell<dim>::ReferenceCell(const std::uint8_t kind)
  : kind(kind)
{}



template <int dim>
inline constexpr ReferenceCell<dim>::
operator std::uint8_t() const
{
  return kind;
}



template <int dim>
inline constexpr bool
ReferenceCell<dim>::operator==(const ReferenceCell<dim> &type) const
{
  return kind == type.kind;
}



template <int dim>
template <int dim2>
inline constexpr bool
ReferenceCell<dim>::operator==(const ReferenceCell<dim2> &) const
{
  return false;
}



template <int dim>
inline constexpr bool
ReferenceCell<dim>::operator!=(const ReferenceCell<dim> &type) const
{
  return kind != type.kind;
}



template <int dim>
template <int dim2>
inline constexpr bool
ReferenceCell<dim>::operator!=(const ReferenceCell<dim2> &) const
{
  return true;
}



namespace internal
{
  template <int dim>
  inline constexpr ReferenceCell<dim>
  make_reference_cell_from_int(const std::uint8_t kind)
  {
#ifndef DEAL_II_CXX14_CONSTEXPR_BUG
    // Make sure these are the only indices from which objects can be
    // created.
    Assert((kind == std::numeric_limits<std::uint8_t>::max()) || (kind < 8),
           ExcInternalError());
#endif

    // Call the private constructor, which we can from here because this
    // function is a 'friend'.
    return ReferenceCell<dim>(kind);
  }
} // namespace internal



/**
 * A namespace in which we define objects that correspond to specific
 * reference cells. The objects defined here are a complete enumeration
 * of all possible reference cells that can be used in deal.II.
 *
 * @relates ReferenceCell
 */
namespace ReferenceCells
{
  constexpr ReferenceCell<0> Vertex =
    internal::make_reference_cell_from_int<0>(0);
  constexpr ReferenceCell<1> Line =
    internal::make_reference_cell_from_int<1>(1);
  constexpr ReferenceCell<2> Triangle =
    internal::make_reference_cell_from_int<2>(2);
  constexpr ReferenceCell<2> Quadrilateral =
    internal::make_reference_cell_from_int<2>(3);
  constexpr ReferenceCell<3> Tetrahedron =
    internal::make_reference_cell_from_int<3>(4);
  constexpr ReferenceCell<3> Pyramid =
    internal::make_reference_cell_from_int<3>(5);
  constexpr ReferenceCell<3> Wedge =
    internal::make_reference_cell_from_int<3>(6);
  constexpr ReferenceCell<3> Hexahedron =
    internal::make_reference_cell_from_int<3>(7);

  template <int dim>
  constexpr ReferenceCell<dim> Invalid =
    internal::make_reference_cell_from_int<dim>(
      std::numeric_limits<std::uint8_t>::max());

  /**
   * Returns a vector containing all available reference cells of dimension
   * `dim`.
   */
  template <int dim>
  constexpr const std::vector<ReferenceCell<dim>>
  get_reference_cells_in_dim();

  /**
   * Return the correct simplex reference cell type for the given dimension
   * `dim`. Depending on the template argument `dim`, this function returns a
   * reference to either Vertex, Line, Triangle, or Tetrahedron.
   */
  template <int dim>
  constexpr const ReferenceCell<dim> &
  get_simplex();

  /**
   * Return the correct hypercube reference cell type for the given dimension
   * `dim`. Depending on the template argument `dim`, this function returns a
   * reference to either Vertex, Quadrilateral, or Hexahedron.
   */
  template <int dim>
  constexpr const ReferenceCell<dim> &
  get_hypercube();

  /**
   * Return the number of different Reference Cells that are available for
   * dimension `dim`.
   */
  template <int dim>
  constexpr unsigned int
  n_reference_cells_in_dim();

  /**
   * Given the number of vertices a reference cell has (provided as
   * a function argument), and the dimension the reference cell lives in
   * (provided as a template argument), return the ReferenceCell object
   * that corresponds to this input. For example, if you call
   * `ReferenceCells::n_vertices_to_reference_cell<2>(4)`, you will get
   * ReferenceCells::Quadrilateral because the only 2d reference cell
   * with four vertices is a quadrilateral. On the other hand, if you call
   * `ReferenceCells::n_vertices_to_reference_cell<3>(4)`, you will get
   * ReferenceCells::Tetrahedron because the only 3d reference cell
   * with four vertices is a tetrahedron.
   */
  template <int dim>
  ReferenceCell<dim>
  n_vertices_to_reference_cell(const unsigned int n_vertices);

  /**
   * Return the maximum number of vertices an object of dimension `dim`
   * can have. This is always the number of vertices of a
   * `dim`-dimensional hypercube.
   *
   * @see ReferenceCells::max_n_faces()
   */
  template <int dim>
  constexpr unsigned int
  max_n_vertices();

  /**
   * Return the maximum number of lines an object of dimension `dim` can
   * have. This is always the number of lines of a `dim`-dimensional
   * hypercube.
   *
   * @see ReferenceCells::max_n_faces()
   */
  template <int dim>
  constexpr unsigned int
  max_n_lines();

  /**
   * Return the maximum number of faces an object of dimension `dim` can
   * have. This is always the number of faces of a `dim`-dimensional
   * hypercube.
   *
   * @note The primary use case of this and the other maxima functions is to
   * enable simple array indexing to per-face data by cell index and face
   * number, e.g.,
   *
   * @code
   *     cell->index() * ReferenceCells::max_n_faces<dim>() + face_no;
   * @endcode
   *
   * is a unique index to the `face_no`th face of the current cell.
   */
  template <int dim>
  constexpr unsigned int
  max_n_faces();

  /**
   * Return the maximum number of children an object of dimension `dim`
   * can have.
   *
   * @note If a cell is refined anisotropically, the actual number of children
   * may be less than the value given here.
   *
   * @see ReferenceCells::max_n_faces()
   */
  template <int dim>
  constexpr unsigned int
  max_n_children();
} // namespace ReferenceCells



template <int dim>
inline constexpr ReferenceCell<dim>::ReferenceCell()
  : ReferenceCell(ReferenceCells::Invalid<dim>)
{}



template <int dim>
template <class Archive>
inline void
ReferenceCell<dim>::serialize(Archive &archive, const unsigned int /*version*/)
{
  archive & kind;
}



template <int dim>
inline constexpr std::size_t
ReferenceCell<dim>::memory_consumption()
{
  return sizeof(ReferenceCells::Invalid<dim>);
}



template <int dim>
inline ArrayView<const unsigned int>
ReferenceCell<dim>::faces_for_given_vertex(const unsigned int vertex) const
{
  AssertIndexRange(vertex, n_vertices());
  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    return {&GeometryInfo<1>::vertex_to_face[vertex][0], 1};
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Quadrilateral:
            return {&GeometryInfo<2>::vertex_to_face[vertex][0], 2};
          case ReferenceCells::Triangle:
            {
              static constexpr ndarray<unsigned int, 3, 2> table = {
                {{{0, 2}}, {{0, 1}}, {{1, 2}}}};
              return table[vertex];
            }
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static constexpr ndarray<unsigned int, 4, 3> table = {
                {{{0, 1, 2}}, {{0, 1, 3}}, {{0, 2, 3}}, {{1, 2, 3}}}};

              return table[vertex];
            }
          case ReferenceCells::Pyramid:
            {
              static constexpr unsigned int X = numbers::invalid_unsigned_int;
              static constexpr ndarray<unsigned int, 5, 4> table = {
                {{{0, 1, 3, X}},
                 {{0, 2, 3, X}},
                 {{0, 1, 4, X}},
                 {{0, 2, 4, X}},
                 {{1, 2, 3, 4}}}};

              return {&table[vertex][0], vertex == 4 ? 4u : 3u};
            }
          case ReferenceCells::Wedge:
            {
              AssertIndexRange(vertex, 6);
              static constexpr ndarray<unsigned int, 6, 3> table = {
                {{{0, 2, 4}},
                 {{0, 2, 3}},
                 {{0, 3, 4}},
                 {{1, 2, 4}},
                 {{1, 2, 3}},
                 {{1, 3, 4}}}};

              return table[vertex];
            }
          case ReferenceCells::Hexahedron:
            return {&GeometryInfo<3>::vertex_to_face[vertex][0], 3};
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }
  else
    DEAL_II_NOT_IMPLEMENTED();

  return {};
}



template <int dim>
const ndarray<unsigned int, 13, 4> &
ReferenceCell<dim>::new_isotropic_child_face_lines(
  const RefinementChoice<dim> &refinement_choice) const
{
  Assert(refinement_choice != RefinementChoices::None<dim> &&
           is_compatible_with(refinement_choice),
         ExcMessage("The given RefinementChoice is not valid for this "
                    "ReferenceCell."));

  const unsigned int X = numbers::invalid_unsigned_int;
  if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            switch (refinement_choice.new_tetrahedron_line())
              {
                case 0:
                  {
                    // new line is (6,8)
                    static constexpr ndarray<unsigned int, 13, 4> table_68 = {
                      {{{2, 3, 8, X}},
                       {{0, 9, 5, X}},
                       {{1, 6, 11, X}},
                       {{4, 10, 7, X}},
                       {{2, 12, 5, X}},
                       {{1, 9, 12, X}},
                       {{4, 8, 12, X}},
                       {{6, 12, 10, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}}}};
                    return table_68;
                  }
                case 1:
                  {
                    // new line is (5,7)
                    static constexpr ndarray<unsigned int, 13, 4> table_57 = {
                      {{{2, 3, 8, X}},
                       {{0, 9, 5, X}},
                       {{1, 6, 11, X}},
                       {{4, 10, 7, X}},
                       {{0, 3, 12, X}},
                       {{1, 12, 8, X}},
                       {{4, 12, 9, X}},
                       {{7, 11, 12, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}}}};
                    return table_57;
                  }
                case 2:
                  {
                    // new line is (4,9)
                    static constexpr ndarray<unsigned int, 13, 4> table_49 = {
                      {{{2, 3, 8, X}},
                       {{0, 9, 5, X}},
                       {{1, 6, 11, X}},
                       {{4, 10, 7, X}},
                       {{0, 12, 11, X}},
                       {{2, 6, 12, X}},
                       {{3, 12, 7, X}},
                       {{5, 10, 12, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}},
                       {{X, X, X, X}}}};
                    return table_49;
                  }
                default:
                  DEAL_II_ASSERT_UNREACHABLE();
              }

          case ReferenceCells::Pyramid:
            {
              static constexpr ndarray<unsigned int, 13, 4>
                new_quad_lines_pyramid = {
                  {{{0, 10, 16, X}}, // child 0
                   {{2, 16, 6, X}},
                   {{0, 17, 12, X}}, // child 1
                   {{3, 7, 17, X}},
                   {{1, 18, 15, X}}, // child 2
                   {{2, 4, 18, X}},
                   {{1, 13, 19, X}}, // child 3
                   {{3, 19, 9, X}},
                   {{5, 8, 11, 14}},  // child 9 (top)
                   {{11, 17, 16, X}}, // child 8 (upside down)
                   {{14, 18, 19, X}},
                   {{5, 16, 18, X}},
                   {{8, 19, 17, X}}}};
              return new_quad_lines_pyramid;
            }

          case ReferenceCells::Wedge:
            {
              static constexpr ndarray<unsigned int, 13, 4>
                new_quad_lines_wedge = {{{{2, 20, 11, X}}, // mid tri
                                         {{3, 6, 18, X}},
                                         {{19, 7, 10, X}},
                                         {{19, 20, 18, X}},
                                         {{4, 0, 14, 18}}, // lower
                                         {{0, 8, 12, 20}},
                                         {{8, 4, 13, 19}},
                                         {{5, 1, 18, 15}}, // upper
                                         {{1, 9, 20, 17}},
                                         {{9, 5, 19, 16}},
                                         {{X, X, X, X}},
                                         {{X, X, X, X}},
                                         {{X, X, X, X}}}};
              return new_quad_lines_wedge;
            }

          case ReferenceCells::Hexahedron:
            {
              static constexpr ndarray<unsigned int, 13, 4> new_quad_lines_hex =
                {{{{10, 28, 16, 24}},
                  {{28, 14, 17, 25}},
                  {{11, 29, 24, 20}},
                  {{29, 15, 25, 21}},
                  {{18, 26, 0, 28}},
                  {{26, 22, 1, 29}},
                  {{19, 27, 28, 4}},
                  {{27, 23, 29, 5}},
                  {{2, 24, 8, 26}},
                  {{24, 6, 9, 27}},
                  {{3, 25, 26, 12}},
                  {{25, 7, 27, 13}},
                  {{X, X, X, X}}}};
              return new_quad_lines_hex;
            }

          default:
            DEAL_II_ASSERT_UNREACHABLE();
        }
    }
  else
    // We should never get here except in the 3d case.
    DEAL_II_ASSERT_UNREACHABLE();

  static constexpr ndarray<unsigned int, 13, 4> empty{};
  return empty;
}



template <int dim>
inline const ndarray<unsigned int, 13, 4> &
ReferenceCell<dim>::new_isotropic_child_face_lines(
  const unsigned int refinement_choice) const
{
  return new_isotropic_child_face_lines(
    isotropic_refinement_choice_from_index(refinement_choice));
}



template <int dim>
const ndarray<unsigned int, 13, 4, 2> &
ReferenceCell<dim>::new_isotropic_child_face_line_vertices(
  const RefinementChoice<dim> &refinement_choice) const
{
  Assert(refinement_choice != RefinementChoices::None<dim> &&
           is_compatible_with(refinement_choice),
         ExcMessage("The given RefinementChoice is not valid for this "
                    "ReferenceCell."));

  const unsigned int X = numbers::invalid_unsigned_int;
  if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            switch (refinement_choice.new_tetrahedron_line())
              {
                case 0:
                  {
                    // new line is (6, 8)
                    static constexpr ndarray<unsigned int, 13, 4, 2> table_68 =
                      {{{{{{6, 4}}, {{4, 7}}, {{7, 6}}, {{X, X}}}},
                        {{{{4, 5}}, {{5, 8}}, {{8, 4}}, {{X, X}}}},
                        {{{{5, 6}}, {{6, 9}}, {{9, 5}}, {{X, X}}}},
                        {{{{7, 8}}, {{8, 9}}, {{9, 7}}, {{X, X}}}},
                        {{{{4, 6}}, {{6, 8}}, {{8, 4}}, {{X, X}}}},
                        {{{{6, 5}}, {{5, 8}}, {{8, 6}}, {{X, X}}}},
                        {{{{8, 7}}, {{7, 6}}, {{6, 8}}, {{X, X}}}},
                        {{{{9, 6}}, {{6, 8}}, {{8, 9}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}}}};
                    return table_68;
                  }
                case 1:
                  {
                    // new line is (5, 7)
                    static constexpr ndarray<unsigned int, 13, 4, 2> table_57 =
                      {{{{{{6, 4}}, {{4, 7}}, {{7, 6}}, {{X, X}}}},
                        {{{{4, 5}}, {{5, 8}}, {{8, 4}}, {{X, X}}}},
                        {{{{5, 6}}, {{6, 9}}, {{9, 5}}, {{X, X}}}},
                        {{{{7, 8}}, {{8, 9}}, {{9, 7}}, {{X, X}}}},
                        {{{{5, 4}}, {{4, 7}}, {{7, 5}}, {{X, X}}}},
                        {{{{6, 5}}, {{5, 7}}, {{7, 6}}, {{X, X}}}},
                        {{{{8, 7}}, {{7, 5}}, {{5, 8}}, {{X, X}}}},
                        {{{{7, 9}}, {{9, 5}}, {{5, 7}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}}}};
                    return table_57;
                  }
                case 2:
                  {
                    // new line is (4, 9)
                    static constexpr ndarray<unsigned int, 13, 4, 2> table_49 =
                      {{{{{{6, 4}}, {{4, 7}}, {{7, 6}}, {{X, X}}}},
                        {{{{4, 5}}, {{5, 8}}, {{8, 4}}, {{X, X}}}},
                        {{{{5, 6}}, {{6, 9}}, {{9, 5}}, {{X, X}}}},
                        {{{{7, 8}}, {{8, 9}}, {{9, 7}}, {{X, X}}}},
                        {{{{5, 4}}, {{4, 9}}, {{9, 5}}, {{X, X}}}},
                        {{{{4, 6}}, {{6, 9}}, {{9, 4}}, {{X, X}}}},
                        {{{{7, 4}}, {{4, 9}}, {{9, 7}}, {{X, X}}}},
                        {{{{4, 8}}, {{8, 9}}, {{9, 4}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                        {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}}}};
                    return table_49;
                  }
                default:
                  DEAL_II_ASSERT_UNREACHABLE();
              }

          case ReferenceCells::Pyramid:
            {
              static constexpr ndarray<unsigned int, 13, 4, 2>
                quad_lines_vertices_pyramid = {
                  {// child 0
                   {{{{13, 7}}, {{7, 9}}, {{9, 13}}, {{X, X}}}},
                   {{{{5, 13}}, {{13, 9}}, {{9, 5}}, {{X, X}}}},
                   // child 1
                   {{{{7, 13}}, {{13, 10}}, {{10, 7}}, {{X, X}}}},
                   {{{{13, 6}}, {{6, 10}}, {{10, 13}}, {{X, X}}}},
                   // child 2
                   {{{{8, 13}}, {{13, 11}}, {{11, 8}}, {{X, X}}}},
                   {{{{13, 5}}, {{5, 11}}, {{11, 13}}, {{X, X}}}},
                   // child 3
                   {{{{13, 8}}, {{8, 12}}, {{12, 13}}, {{X, X}}}},
                   {{{{6, 13}}, {{13, 12}}, {{12, 6}}, {{X, X}}}},
                   // child 9 (top)
                   {{{{9, 11}}, {{10, 12}}, {{9, 10}}, {{11, 12}}}},
                   // child 8 (upside down)
                   {{{{9, 10}}, {{10, 13}}, {{13, 9}}, {{X, X}}}},
                   {{{{12, 11}}, {{11, 13}}, {{13, 12}}, {{X, X}}}},
                   {{{{11, 9}}, {{9, 13}}, {{13, 11}}, {{X, X}}}},
                   {{{{10, 12}}, {{12, 13}}, {{13, 10}}, {{X, X}}}}}};
              return quad_lines_vertices_pyramid;
            }

          case ReferenceCells::Wedge:
            {
              static constexpr ndarray<unsigned int, 13, 4, 2>
                quad_lines_vertices_wedge = {
                  {// mid tri
                   {{{{12, 15}}, {{15, 17}}, {{17, 12}}, {{X, X}}}},
                   {{{{15, 13}}, {{13, 16}}, {{16, 15}}, {{X, X}}}},
                   {{{{17, 16}}, {{16, 14}}, {{14, 17}}, {{X, X}}}},
                   {{{{16, 17}}, {{17, 15}}, {{15, 16}}, {{X, X}}}},
                   // lower
                   {{{{7, 16}}, {{6, 15}}, {{7, 6}}, {{16, 15}}}},
                   {{{{6, 15}}, {{8, 17}}, {{6, 8}}, {{15, 17}}}},
                   {{{{8, 17}}, {{7, 16}}, {{8, 7}}, {{17, 16}}}},
                   // upper
                   {{{{16, 10}}, {{15, 9}}, {{16, 15}}, {{10, 9}}}},
                   {{{{15, 9}}, {{17, 11}}, {{15, 17}}, {{9, 11}}}},
                   {{{{17, 11}}, {{16, 10}}, {{17, 16}}, {{11, 10}}}},
                   {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                   {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}},
                   {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}}}};
              return quad_lines_vertices_wedge;
            }

          case ReferenceCells::Hexahedron:
            {
              static constexpr ndarray<unsigned int, 13, 4, 2>
                quad_lines_vertices_hex = {
                  {{{{{10, 22}}, {{24, 26}}, {{10, 24}}, {{22, 26}}}},
                   {{{{24, 26}}, {{11, 23}}, {{24, 11}}, {{26, 23}}}},
                   {{{{22, 14}}, {{26, 25}}, {{22, 26}}, {{14, 25}}}},
                   {{{{26, 25}}, {{23, 15}}, {{26, 23}}, {{25, 15}}}},
                   {{{{8, 24}}, {{20, 26}}, {{8, 20}}, {{24, 26}}}},
                   {{{{20, 26}}, {{12, 25}}, {{20, 12}}, {{26, 25}}}},
                   {{{{24, 9}}, {{26, 21}}, {{24, 26}}, {{9, 21}}}},
                   {{{{26, 21}}, {{25, 13}}, {{26, 25}}, {{21, 13}}}},
                   {{{{16, 20}}, {{22, 26}}, {{16, 22}}, {{20, 26}}}},
                   {{{{22, 26}}, {{17, 21}}, {{22, 17}}, {{26, 21}}}},
                   {{{{20, 18}}, {{26, 23}}, {{20, 26}}, {{18, 23}}}},
                   {{{{26, 23}}, {{21, 19}}, {{26, 21}}, {{23, 19}}}},
                   {{{{X, X}}, {{X, X}}, {{X, X}}, {{X, X}}}}}};
              return quad_lines_vertices_hex;
            }
          default:
            DEAL_II_ASSERT_UNREACHABLE();
        }
    }
  else
    // We should never get here except in the 3d case.
    DEAL_II_ASSERT_UNREACHABLE();

  static constexpr ndarray<unsigned int, 13, 4, 2> empty{};
  return empty;
}



template <int dim>
inline const ndarray<unsigned int, 13, 4, 2> &
ReferenceCell<dim>::new_isotropic_child_face_line_vertices(
  const unsigned int refinement_choice) const
{
  return new_isotropic_child_face_line_vertices(
    isotropic_refinement_choice_from_index(refinement_choice));
}



template <int dim>
const ndarray<unsigned int, 10, 6> &
ReferenceCell<dim>::new_isotropic_child_cell_faces(
  const RefinementChoice<dim> &refinement_choice) const
{
  Assert(refinement_choice != RefinementChoices::None<dim> &&
           is_compatible_with(refinement_choice),
         ExcMessage("The given RefinementChoice is not valid for this "
                    "ReferenceCell."));

  const unsigned int X = numbers::invalid_unsigned_int;
  if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            switch (refinement_choice.new_tetrahedron_line())
              {
                case 0:
                  {
                    // new line is (6, 8)
                    static constexpr ndarray<unsigned int, 10, 6> table_68 = {{
                      {{8, 13, 16, 0, X, X}},
                      {{9, 12, 1, 21, X, X}},
                      {{10, 2, 17, 20, X, X}},
                      {{3, 14, 18, 22, X, X}},
                      {{11, 5, 1, 4, X, X}},
                      {{15, 6, 0, 4, X, X}},
                      {{19, 3, 7, 6, X, X}},
                      {{23, 7, 5, 2, X, X}},
                      {{X, X, X, X, X, X}},
                      {{X, X, X, X, X, X}},
                    }};
                    return table_68;
                  }
                case 1:
                  {
                    // new line is (5, 7)
                    static constexpr ndarray<unsigned int, 10, 6> table_57 = {{
                      {{8, 13, 16, 0, X, X}},
                      {{9, 12, 1, 21, X, X}},
                      {{10, 2, 17, 20, X, X}},
                      {{3, 14, 18, 22, X, X}},
                      {{11, 5, 4, 0, X, X}},
                      {{15, 6, 4, 1, X, X}},
                      {{19, 7, 2, 5, X, X}},
                      {{23, 3, 6, 7, X, X}},
                      {{X, X, X, X, X, X}},
                      {{X, X, X, X, X, X}},
                    }};
                    return table_57;
                  }
                case 2:
                  {
                    // new line is (4, 9)
                    static constexpr ndarray<unsigned int, 10, 6> table_49 = {{
                      {{8, 13, 16, 0, X, X}},
                      {{9, 12, 1, 21, X, X}},
                      {{10, 2, 17, 20, X, X}},
                      {{3, 14, 18, 22, X, X}},
                      {{11, 2, 4, 5, X, X}},
                      {{15, 3, 6, 7, X, X}},
                      {{19, 6, 5, 0, X, X}},
                      {{23, 7, 1, 4, X, X}},
                      {{X, X, X, X, X, X}},
                      {{X, X, X, X, X, X}},
                    }};
                    return table_49;
                  }
                default:
                  DEAL_II_ASSERT_UNREACHABLE();
              }

          case ReferenceCells::Pyramid:
            {
              static constexpr ndarray<unsigned int, 10, 6> cell_quads_pyramid =
                {{
                  {{13, 17, 0, 26, 1, X}}, // bottom pyramids
                  {{14, 2, 22, 25, 3, X}}, //
                  {{15, 18, 4, 5, 29, X}}, //
                  {{16, 6, 21, 7, 30, X}}, //
                  {{11, 5, 20, 1, X, X}},  // bottom wedges
                  {{12, 7, 3, 24, X, X}},  //
                  {{9, 0, 28, 2, X, X}},   //
                  {{10, 4, 6, 32, X, X}},  //
                  {{8, 9, 10, 11, 12, X}}, // upside down pyramid
                  {{8, 19, 23, 27, 31, X}} // top pyramid
                }};
              return cell_quads_pyramid;
            }

          case ReferenceCells::Wedge:
            {
              // Considerations that went into creating this table
              // - Keep aspect ratio of 1.0 if parent had 1.0 (this is why the
              //   centre wedge is rotated by 180 degrees compared to the
              //   parent)
              // - Order of children is similar to the order of a reference
              //   triangle in the x-y-plane (i.e. like the top triangle of the
              //   parent)
              static constexpr ndarray<unsigned int, 10, 6> cell_quads_wedge = {
                {
                  {{23, 0, 10, 5, 19, X}}, // bottom children
                  {{22, 1, 11, 14, 4, X}}, //
                  {{24, 2, 6, 15, 18, X}}, //
                  {{25, 3, 6, 5, 4, X}},   //
                  {{0, 26, 12, 8, 21, X}}, // top children
                  {{1, 27, 13, 16, 7, X}}, //
                  {{2, 28, 9, 17, 20, X}}, //
                  {{3, 29, 9, 8, 7, X}},   //
                  {{X, X, X, X, X, X}},
                  {{X, X, X, X, X, X}},
                }};
              return cell_quads_wedge;
            }

          case ReferenceCells::Hexahedron:
            {
              static constexpr ndarray<unsigned int, 10, 6> cell_quads_hex = {{
                {{12, 0, 20, 4, 28, 8}},  // bottom children
                {{0, 16, 22, 6, 29, 9}},  //
                {{13, 1, 4, 24, 30, 10}}, //
                {{1, 17, 6, 26, 31, 11}}, //
                {{14, 2, 21, 5, 8, 32}},  // top children
                {{2, 18, 23, 7, 9, 33}},  //
                {{15, 3, 5, 25, 10, 34}}, //
                {{3, 19, 7, 27, 11, 35}}, //
                {{X, X, X, X, X, X}},
                {{X, X, X, X, X, X}},
              }};
              return cell_quads_hex;
            }
          default:
            DEAL_II_ASSERT_UNREACHABLE();
        }
    }
  else
    // We should never get here except in the 3d case.
    DEAL_II_ASSERT_UNREACHABLE();

  static constexpr ndarray<unsigned int, 10, 6> empty{};
  return empty;
}



template <int dim>
inline const ndarray<unsigned int, 10, 6> &
ReferenceCell<dim>::new_isotropic_child_cell_faces(
  const unsigned int refinement_choice) const
{
  return new_isotropic_child_cell_faces(
    isotropic_refinement_choice_from_index(refinement_choice));
}



template <int dim>
const ndarray<unsigned int, 10, 8> &
ReferenceCell<dim>::new_isotropic_child_cell_vertices(
  const RefinementChoice<dim> &refinement_choice) const
{
  Assert(refinement_choice != RefinementChoices::None<dim> &&
           is_compatible_with(refinement_choice),
         ExcMessage("The given RefinementChoice is not valid for this "
                    "ReferenceCell."));

  constexpr unsigned int X = numbers::invalid_unsigned_int;
  if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            switch (refinement_choice.new_tetrahedron_line())
              {
                case 0:
                  {
                    // new line is (6,8)
                    static constexpr ndarray<unsigned int, 10, 8> table_68 = {{
                      {{0, 4, 6, 7, X, X, X, X}},
                      {{4, 1, 5, 8, X, X, X, X}},
                      {{6, 5, 2, 9, X, X, X, X}},
                      {{7, 8, 9, 3, X, X, X, X}},
                      {{5, 6, 4, 8, X, X, X, X}},
                      {{7, 8, 4, 6, X, X, X, X}},
                      {{9, 7, 6, 8, X, X, X, X}},
                      {{8, 9, 5, 6, X, X, X, X}},
                      {{X, X, X, X, X, X, X, X}},
                      {{X, X, X, X, X, X, X, X}},
                    }};
                    return table_68;
                  }
                case 1:
                  {
                    // new line is (5,7)
                    static constexpr ndarray<unsigned int, 10, 8> table_57 = {{
                      {{0, 4, 6, 7, X, X, X, X}},
                      {{4, 1, 5, 8, X, X, X, X}},
                      {{6, 5, 2, 9, X, X, X, X}},
                      {{7, 8, 9, 3, X, X, X, X}},
                      {{5, 6, 4, 7, X, X, X, X}},
                      {{7, 8, 4, 5, X, X, X, X}},
                      {{9, 7, 6, 5, X, X, X, X}},
                      {{8, 9, 5, 7, X, X, X, X}},
                      {{X, X, X, X, X, X, X, X}},
                      {{X, X, X, X, X, X, X, X}},
                    }};
                    return table_57;
                  }
                case 2:
                  {
                    // new line is (4,9)
                    static constexpr ndarray<unsigned int, 10, 8> table_49 = {{
                      {{0, 4, 6, 7, X, X, X, X}},
                      {{4, 1, 5, 8, X, X, X, X}},
                      {{6, 5, 2, 9, X, X, X, X}},
                      {{7, 8, 9, 3, X, X, X, X}},
                      {{5, 6, 4, 9, X, X, X, X}},
                      {{7, 8, 4, 9, X, X, X, X}},
                      {{9, 7, 6, 4, X, X, X, X}},
                      {{8, 9, 5, 4, X, X, X, X}},
                      {{X, X, X, X, X, X, X, X}},
                      {{X, X, X, X, X, X, X, X}},
                    }};
                    return table_49;
                  }

                default:
                  DEAL_II_ASSERT_UNREACHABLE();
              }
          case ReferenceCells::Pyramid:
            {
              static constexpr ndarray<unsigned int, 10, 8>
                cell_vertices_pyramid = {{
                  {{0, 7, 5, 13, 9, X, X, X}},    // bottom pyramid
                  {{7, 1, 13, 6, 10, X, X, X}},   //
                  {{5, 13, 2, 8, 11, X, X, X}},   //
                  {{13, 6, 8, 3, 12, X, X, X}},   //
                  {{11, 13, 9, 5, X, X, X, X}},   // bottom wedges
                  {{13, 12, 10, 6, X, X, X, X}},  //
                  {{9, 13, 10, 7, X, X, X, X}},   //
                  {{13, 11, 12, 8, X, X, X, X}},  //
                  {{9, 11, 10, 12, 13, X, X, X}}, // upside down pyramid
                  {{9, 10, 11, 12, 4, X, X, X}},  // top pyramid
                }};
              return cell_vertices_pyramid;
            }

          case ReferenceCells::Wedge:
            {
              static constexpr ndarray<unsigned int, 10, 8>
                cell_vertices_wedge = {{
                  {{0, 6, 8, 12, 15, 17, X, X}},   // bottom children
                  {{6, 1, 7, 15, 13, 16, X, X}},   //
                  {{8, 7, 2, 17, 16, 14, X, X}},   //
                  {{7, 8, 6, 16, 17, 15, X, X}},   //
                  {{12, 15, 17, 3, 9, 11, X, X}},  // top children
                  {{15, 13, 16, 9, 4, 10, X, X}},  //
                  {{17, 16, 14, 11, 10, 5, X, X}}, //
                  {{16, 17, 15, 10, 11, 9, X, X}}, //
                  {{X, X, X, X, X, X, X, X}},
                  {{X, X, X, X, X, X, X, X}},
                }};
              return cell_vertices_wedge;
            }

          case ReferenceCells::Hexahedron:
            {
              static constexpr ndarray<unsigned int, 10, 8> cell_vertices_hex =
                {{
                  {{0, 10, 8, 24, 16, 22, 20, 26}},  // bottom children
                  {{10, 1, 24, 9, 22, 17, 26, 21}},  //
                  {{8, 24, 2, 11, 20, 26, 18, 23}},  //
                  {{24, 9, 11, 3, 26, 21, 23, 19}},  //
                  {{16, 22, 20, 26, 4, 14, 12, 25}}, // top children
                  {{22, 17, 26, 21, 14, 5, 25, 13}}, //
                  {{20, 26, 18, 23, 12, 25, 6, 15}}, //
                  {{26, 21, 23, 19, 25, 13, 15, 7}}, //
                  {{X, X, X, X, X, X, X, X}},
                  {{X, X, X, X, X, X, X, X}},
                }};
              return cell_vertices_hex;
            }

          default:
            DEAL_II_ASSERT_UNREACHABLE();
        }
    }
  else
    // We should never get here except in the 3d case.
    DEAL_II_ASSERT_UNREACHABLE();

  static constexpr ndarray<unsigned int, 10, 8> empty{};
  return empty;
}



template <int dim>
inline const ndarray<unsigned int, 10, 8> &
ReferenceCell<dim>::new_isotropic_child_cell_vertices(
  const unsigned int refinement_choice) const
{
  return new_isotropic_child_cell_vertices(
    isotropic_refinement_choice_from_index(refinement_choice));
}



template <int dim>
inline constexpr bool
ReferenceCell<dim>::is_hyper_cube() const
{
  return (*this == ReferenceCells::Vertex || *this == ReferenceCells::Line ||
          *this == ReferenceCells::Quadrilateral ||
          *this == ReferenceCells::Hexahedron);
}



template <int dim>
inline constexpr bool
ReferenceCell<dim>::is_simplex() const
{
  return (*this == ReferenceCells::Vertex || *this == ReferenceCells::Line ||
          *this == ReferenceCells::Triangle ||
          *this == ReferenceCells::Tetrahedron);
}



template <int dim>
inline constexpr unsigned int
ReferenceCell<dim>::get_dimension() const
{
  return dim;
}



template <int dim>
Quadrature<dim>
ReferenceCell<dim>::get_midpoint_quadrature() const
{
  return Quadrature<dim>(std::vector<Point<dim>>({barycenter()}),
                         std::vector<double>({volume()}));
}



template <int dim>
inline constexpr unsigned int
ReferenceCell<dim>::n_vertices() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return 1;
  else if constexpr (dim == 1)
    return 2;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            return 3;
          case ReferenceCells::Quadrilateral:
            return 4;
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return 4;
          case ReferenceCells::Pyramid:
            return 5;
          case ReferenceCells::Wedge:
            return 6;
          case ReferenceCells::Hexahedron:
            return 8;
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }
  else
    DEAL_II_NOT_IMPLEMENTED();

  return numbers::invalid_unsigned_int;
}



template <int dim>
inline constexpr unsigned int
ReferenceCell<dim>::n_lines() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return 0;
  else if constexpr (dim == 1)
    return 1;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            return 3;
          case ReferenceCells::Quadrilateral:
            return 4;
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return 6;
          case ReferenceCells::Pyramid:
            return 8;
          case ReferenceCells::Wedge:
            return 9;
          case ReferenceCells::Hexahedron:
            return 12;
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }
  else
    DEAL_II_NOT_IMPLEMENTED();

  return numbers::invalid_unsigned_int;
}



template <int dim>
Point<dim>
ReferenceCell<dim>::vertex(const unsigned int v) const
{
  AssertIndexRange(v, n_vertices());
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return Point<dim>();
  else if constexpr (dim == 1)
    {
      static const Point<dim> vertices[2] = {
        Point<dim>(),              // the origin
        Point<dim>::unit_vector(0) // unit point along x-axis
      };
      return vertices[v];
    }
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              static const Point<dim> vertices[3] = {
                Point<dim>(),               // the origin
                Point<dim>::unit_vector(0), // unit point along x-axis
                Point<dim>::unit_vector(1)  // unit point along y-axis
              };
              return vertices[v];
            }
          case ReferenceCells::Quadrilateral:
            {
              static const Point<dim> vertices[4] = {
                // First the two points on the x-axis
                Point<dim>(),
                Point<dim>::unit_vector(0),
                // Then these two points shifted in the y-direction
                Point<dim>() + Point<dim>::unit_vector(1),
                Point<dim>::unit_vector(0) + Point<dim>::unit_vector(1)};
              return vertices[v];
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static const Point<dim> vertices[4] = {
                Point<dim>(),               // the origin
                Point<dim>::unit_vector(0), // unit point along x-axis
                Point<dim>::unit_vector(1), // unit point along y-axis
                Point<dim>::unit_vector(2)  // unit point along z-axis
              };
              return vertices[v];
            }
          case ReferenceCells::Pyramid:
            {
              static const Point<dim> vertices[5] = {
                Point<dim>{-1.0, -1.0, 0.0},
                Point<dim>{+1.0, -1.0, 0.0},
                Point<dim>{-1.0, +1.0, 0.0},
                Point<dim>{+1.0, +1.0, 0.0},
                Point<dim>{+0.0, +0.0, 1.0}};
              return vertices[v];
            }
          case ReferenceCells::Wedge:
            {
              static const Point<dim> vertices[6] = {
                // First the three points on the triangular base of the
                // wedge:
                Point<dim>(),
                Point<dim>::unit_vector(0),
                Point<dim>::unit_vector(1),
                // And now everything shifted in the z-direction again
                Point<dim>() + Point<dim>::unit_vector(2),
                Point<dim>::unit_vector(0) + Point<dim>::unit_vector(2),
                Point<dim>::unit_vector(1) + Point<dim>::unit_vector(2)};
              return vertices[v];
            }
          case ReferenceCells::Hexahedron:
            {
              static const Point<dim> vertices[8] = {
                // First the two points on the x-axis
                Point<dim>(),
                Point<dim>::unit_vector(0),
                // Then these two points shifted in the y-direction
                Point<dim>() + Point<dim>::unit_vector(1),
                Point<dim>::unit_vector(0) + Point<dim>::unit_vector(1),
                // And now all four points shifted in the z-direction
                Point<dim>() + Point<dim>::unit_vector(2),
                Point<dim>::unit_vector(0) + Point<dim>::unit_vector(2),
                Point<dim>() + Point<dim>::unit_vector(1) +
                  Point<dim>::unit_vector(2),
                Point<dim>::unit_vector(0) + Point<dim>::unit_vector(1) +
                  Point<dim>::unit_vector(2)};
              return vertices[v];
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return Point<dim>();
}



template <int dim>
inline constexpr unsigned int
ReferenceCell<dim>::n_faces() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return 0;
  else if constexpr (dim == 1)
    return 2;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            return 3;
          case ReferenceCells::Quadrilateral:
            return 4;
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return 4;
          case ReferenceCells::Pyramid:
            return 5;
          case ReferenceCells::Wedge:
            return 5;
          case ReferenceCells::Hexahedron:
            return 6;
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline std_cxx20::ranges::iota_view<unsigned int, unsigned int>
ReferenceCell<dim>::face_indices() const
{
  return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(0U,
                                                                  n_faces());
}



template <int dim>
inline std_cxx20::ranges::iota_view<unsigned int, unsigned int>
ReferenceCell<dim>::face_indices_by_type(
  const ReferenceCell<dim - 1> &face_ref_type) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  Assert(face_ref_type != ReferenceCells::Invalid<dim - 1>,
         ExcNotImplemented());

  if constexpr (dim == 0)
    {
      return this->face_indices(); // no faces
    }
  else if constexpr (dim == 1)
    {
      return this->face_indices();
    }
  else if constexpr (dim == 2)
    {
      return this->face_indices();
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              if (face_ref_type == ReferenceCells::Triangle)
                return this->face_indices();
              else
                return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(
                  0U, 0U);
            }
          case ReferenceCells::Pyramid:
            {
              if (face_ref_type == ReferenceCells::Triangle)
                return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(
                  1U, 5U);
              else
                return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(
                  0U, 1U);
            }
          case ReferenceCells::Wedge:
            {
              if (face_ref_type == ReferenceCells::Triangle)
                return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(
                  0U, 2U);
              else
                return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(
                  2U, 5U);
            }
          case ReferenceCells::Hexahedron:
            {
              if (face_ref_type == ReferenceCells::Quadrilateral)
                return this->face_indices();
              else
                return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(
                  0U, 0U);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(0U, 0U);
}



template <int dim>
inline constexpr unsigned int
ReferenceCell<dim>::n_isotropic_refinement_choices() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return 1;
  else if constexpr (dim == 1)
    return 1;
  else if constexpr (dim == 2)
    return 1;
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return 3;
          case ReferenceCells::Pyramid:
            return 1;
          case ReferenceCells::Wedge:
            return 1;
          case ReferenceCells::Hexahedron:
            return 1;
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline constexpr bool
ReferenceCell<dim>::is_compatible_with(
  const RefinementChoice<dim> &refinement_choice) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  // None is always compatible:
  if (refinement_choice == RefinementChoices::None<dim>)
    return true;

  // First cover the special Tetrahedron choices:
  if constexpr (dim == 3)
    {
      if (*this == ReferenceCells::Tetrahedron)
        return refinement_choice.is_tetrahedral();
      else if (refinement_choice.is_tetrahedral())
        return false;
    }

  // Then hypercubes:
  if (this->is_hyper_cube())
    return true;
  // Finally, Wedge and Pyramid only support isotropic refinement:
  return refinement_choice == RefinementChoices::Isotropic<dim>;
}



template <int dim>
inline RefinementChoice<dim>
ReferenceCell<dim>::isotropic_refinement_choice_from_index(
  const unsigned int index) const
{
  if constexpr (dim == 3)
    if (*this == ReferenceCells::Tetrahedron)
      {
        AssertIndexRange(index, 3);
        constexpr std::array<RefinementChoice<3>, 3> choices = {
          {RefinementChoices::Cut68<3>,
           RefinementChoices::Cut57<3>,
           RefinementChoices::Cut49<3>}};
        return choices[index];
      }

  // All other ReferenceCells support exactly one kind of isotropic refinement
  AssertIndexRange(index, 1);
  return RefinementChoices::Isotropic<dim>;
}



template <int dim>
inline IsotropicRefinementChoice
ReferenceCell<dim>::get_isotropic_refinement_choice(
  const unsigned int ref_choice) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(ref_choice, n_isotropic_refinement_choices());

  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 2)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              constexpr ndarray<IsotropicRefinementChoice, 3>
                isotropic_ref_choices = {
                  {IsotropicRefinementChoice::cut_tet_68,
                   IsotropicRefinementChoice::cut_tet_57,
                   IsotropicRefinementChoice::cut_tet_49}};
              return isotropic_ref_choices[ref_choice];
            }
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return IsotropicRefinementChoice::cut_tet_68;
}



template <int dim>
inline constexpr unsigned int
ReferenceCell<dim>::n_isotropic_children() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return 1;
  else if constexpr (dim == 1)
    return 2;
  else if constexpr (dim == 2)
    return 4;
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return 8;
          case ReferenceCells::Pyramid:
            return 10;
          case ReferenceCells::Wedge:
            return 8;
          case ReferenceCells::Hexahedron:
            return 8;
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::n_children(
  const RefinementChoice<dim> &refinement_choice) const
{
  Assert(is_compatible_with(refinement_choice),
         ExcMessage("The given RefinementChoice is not valid for this "
                    "ReferenceCell."));
  if (refinement_choice == RefinementChoices::None<dim>)
    return 0;
  // simplices, wedges, and pyramids do not support anisotropic refinement
  if (refinement_choice == RefinementChoices::Isotropic<dim> ||
      !this->is_hyper_cube())
    return n_isotropic_children();

  Assert(refinement_choice.is_anisotropic(), ExcInternalError());
  // Each cut doubles the number of children
  unsigned int n = 1;
  for (unsigned int d = 0; d < dim; ++d)
    if (refinement_choice & RefinementChoice<dim>::cut_axis(d))
      n *= 2;
  return n;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::n_children() const
{
  return n_isotropic_children();
}



template <int dim>
unsigned int
ReferenceCell<dim>::n_children(const RefinementCase<dim> ref_case) const
{
  // Use GeometryInfo here to keep it the single source of truth
  if (this->is_hyper_cube())
    return GeometryInfo<dim>::n_children(ref_case);

  // TODO: Rewrite once refinement cases are cleaned up
  // For all other cells, we assume that only isotropic refinement is
  // implemented. This is a strong assumption that should be removed as soon as
  // the issue regarding the uniqueness of refinement cases is resolved.
  //
  // This is a short outline of the issue: Different refinement options are
  // stored as an enum, primarily focusing on hypercubes. They therefore are (to
  // some extent) unsuitable for other cell types. For example, there are
  // multiple ways to isotropically refine a tetrahedron. Distinguishing between
  // these required the introduction of the additional
  // `IsotropicRefinementChoice` enum. However, this leads to a conflict where
  // the same integer value is assigned to multiple different refinement options
  // across the existing refinement cases. The most critical conflict is likely
  // `IsotropicRefinementChoice::isotropic_refinement` shadowing
  // `RefinementPossibilities<~>::no_refinement`.
  // The following code attempts to circumvent this mess by predicting whether
  // the given refinement case is isotropic and then returning either the number
  // of isotropic children or `0` (see below for why `0` is used).

  // Detect isotropic refinement.
  // Only in 3D and only for Tetrahedrons we have ambiguity. But first assume
  // that we don't have a tet.
  bool is_isotropic =
    (ref_case == RefinementPossibilities<dim>::isotropic_refinement);

  // check if assumption of line above was correct, else apply fix for tet
  if constexpr (dim == 3) // check for dim first (only 3D relevant for tet)
    if (*this == ReferenceCells::Tetrahedron) // tets
      is_isotropic =
        ((ref_case == //
          RefinementPossibilities<dim>::isotropic_refinement) ||
         // We must not check
         // `IsotropicRefinementChoice::isotropic_refinement`
         // because it coincides with
         // `RefinementPossibilities<dim>::no_refinement`
         // (both are 0).
         (ref_case ==
          static_cast<typename RefinementPossibilities<dim>::Possibilities>(
            IsotropicRefinementChoice::cut_tet_68)) || //
         (ref_case ==
          static_cast<typename RefinementPossibilities<dim>::Possibilities>(
            IsotropicRefinementChoice::cut_tet_57)) || //
         (ref_case ==
          static_cast<typename RefinementPossibilities<dim>::Possibilities>(
            IsotropicRefinementChoice::cut_tet_49)));


  // return the according value
  if (is_isotropic)
    return n_isotropic_children();

  // Unsupported case

  // DEAL_II_NOT_IMPLEMENTED();
  // We must return some data. Many parts of the code aren't aware
  // which refinement cases are actually supported, calling this
  // function with impossible refinement cases and expecting some
  // output. One example is the constructor of `FiniteElement`.
  return 0;
}



template <int dim>
inline std_cxx20::ranges::iota_view<unsigned int, unsigned int>
ReferenceCell<dim>::isotropic_child_indices() const
{
  return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(
    0U, n_isotropic_children());
}



template <int dim>
inline std_cxx20::ranges::iota_view<unsigned int, unsigned int>
ReferenceCell<dim>::vertex_indices() const
{
  return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(0U,
                                                                  n_vertices());
}



template <int dim>
inline std_cxx20::ranges::iota_view<unsigned int, unsigned int>
ReferenceCell<dim>::line_indices() const
{
  return std_cxx20::ranges::iota_view<unsigned int, unsigned int>(0U,
                                                                  n_lines());
}



template <int dim>
inline ArrayView<const RefinementChoice<dim>>
ReferenceCell<dim>::refinement_choices() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0 || dim == 1)
    {
      // Like equivalent_refinement_choice(), to better enable generic
      // programming, return a value implying vertices can be refined since 1d
      // Triangulations can be refined.
      static constexpr std::array<RefinementChoice<dim>, 1> choices{
        {RefinementChoices::Isotropic<dim>}};
      return make_array_view(choices);
    }
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              static constexpr std::array<RefinementChoice<2>, 1> choices{
                {RefinementChoices::Isotropic<2>}};
              return make_array_view(choices);
            }
          case ReferenceCells::Quadrilateral:
            {
              static constexpr std::array<RefinementChoice<2>, 3> choices{
                {RefinementChoices::CutX<2>,
                 RefinementChoices::CutY<2>,
                 RefinementChoices::Isotropic<2>}};
              return make_array_view(choices);
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static constexpr std::array<RefinementChoice<3>, 3> choices{
                {RefinementChoices::Cut49<3>,
                 RefinementChoices::Cut57<3>,
                 RefinementChoices::Cut68<3>}};
              return make_array_view(choices);
            }
          case ReferenceCells::Pyramid:
          case ReferenceCells::Wedge:
            {
              static constexpr std::array<RefinementChoice<3>, 1> choices{
                {RefinementChoices::Isotropic<3>}};
              return make_array_view(choices);
            }
          case ReferenceCells::Hexahedron:
            {
              static constexpr std::array<RefinementChoice<3>, 7> choices{
                {RefinementChoices::CutX<3>,
                 RefinementChoices::CutY<3>,
                 RefinementChoices::CutXY<3>,
                 RefinementChoices::CutZ<3>,
                 RefinementChoices::CutXZ<3>,
                 RefinementChoices::CutYZ<3>,
                 RefinementChoices::Isotropic<3>}};
              return make_array_view(choices);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return ArrayView<const RefinementChoice<dim>>();
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::refinement_choice_index(
  const RefinementChoice<dim> &refinement_choice) const
{
  Assert(refinement_choice != RefinementChoices::None<dim>,
         ExcMessage("RefinementChoices::None does not have an index."));
  Assert(is_compatible_with(refinement_choice),
         ExcMessage("The given RefinementChoice is not valid for this "
                    "ReferenceCell."));

  const auto choices = refinement_choices();
  for (unsigned int i = 0; i < choices.size(); ++i)
    if (choices[i] == refinement_choice)
      return i;

  DEAL_II_ASSERT_UNREACHABLE();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline ArrayView<const RefinementCase<dim>>
ReferenceCell<dim>::refinement_cases() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    {
      // Like equivalent_refinement_case(), to better enable generic
      // programming, return a value implying vertices can be refined since 1d
      // Triangulations can be refined.
      static constexpr std::array<RefinementCase<0>, 1> possibilities{
        {RefinementPossibilities<0>::isotropic_refinement}};
      return make_array_view(possibilities);
    }
  else if constexpr (dim == 1)
    {
      static constexpr std::array<RefinementCase<1>, 1> possibilities{
        {RefinementPossibilities<1>::isotropic_refinement}};
      return make_array_view(possibilities);
    }
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              static constexpr std::array<RefinementCase<2>, 1> possibilities{
                {RefinementPossibilities<2>::isotropic_refinement}};
              return make_array_view(possibilities);
            }
          case ReferenceCells::Quadrilateral:
            {
              static constexpr std::array<RefinementCase<2>, 3> possibilities{
                {RefinementPossibilities<2>::cut_x,
                 RefinementPossibilities<2>::cut_y,
                 RefinementPossibilities<2>::isotropic_refinement}};
              return make_array_view(possibilities);
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
          case ReferenceCells::Pyramid:
          case ReferenceCells::Wedge:
            {
              static constexpr std::array<RefinementCase<3>, 1> possibilities{
                {RefinementPossibilities<3>::isotropic_refinement}};
              return make_array_view(possibilities);
            }
          case ReferenceCells::Hexahedron:
            {
              static constexpr std::array<RefinementCase<3>, 7> possibilities{
                {RefinementPossibilities<3>::cut_x,
                 RefinementPossibilities<3>::cut_y,
                 RefinementPossibilities<3>::cut_xy,
                 RefinementPossibilities<3>::cut_z,
                 RefinementPossibilities<3>::cut_xz,
                 RefinementPossibilities<3>::cut_yz,
                 RefinementPossibilities<3>::isotropic_refinement}};
              return make_array_view(possibilities);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return ArrayView<RefinementCase<dim>>();
}



template <int dim>
inline constexpr ReferenceCell<dim - 1>
ReferenceCell<dim>::face_reference_cell(const unsigned int face_no) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face_no, n_faces());

  if constexpr (dim == 0)
    return ReferenceCells::Invalid<dim - 1>;
  else if constexpr (dim == 1)
    return ReferenceCells::Vertex;
  else if constexpr (dim == 2)
    return ReferenceCells::Line;
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return ReferenceCells::Triangle;
          case ReferenceCells::Pyramid:
            if (face_no == 0)
              return ReferenceCells::Quadrilateral;
            else
              return ReferenceCells::Triangle;
          case ReferenceCells::Wedge:
            if (face_no > 1)
              return ReferenceCells::Quadrilateral;
            else
              return ReferenceCells::Triangle;
          case ReferenceCells::Hexahedron:
            return ReferenceCells::Quadrilateral;
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return ReferenceCells::Invalid<dim - 1>;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::child_cell_on_face(
  const unsigned int                 face,
  const unsigned int                 subface,
  const types::geometric_orientation combined_orientation) const
{
  (void)combined_orientation;

  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face, n_faces());
  AssertIndexRange(subface, face_reference_cell(face).n_isotropic_children());

  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              static constexpr ndarray<unsigned int, 3, 2> subcells = {
                {{{0, 1}}, {{1, 2}}, {{2, 0}}}};

              Assert(combined_orientation ==
                         numbers::default_geometric_orientation ||
                       combined_orientation ==
                         numbers::reverse_line_orientation,
                     ExcInternalError());
              return subcells[face][combined_orientation ==
                                        numbers::default_geometric_orientation ?
                                      subface :
                                      1 - subface];
            }
          case ReferenceCells::Quadrilateral:
            {
              const auto [face_orientation, face_rotation, face_flip] =
                internal::split_face_orientation(combined_orientation);

              return GeometryInfo<2>::child_cell_on_face(
                RefinementCase<2>(
                  RefinementPossibilities<2>::isotropic_refinement),
                face,
                subface,
                face_orientation,
                face_flip,
                face_rotation);
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
          case ReferenceCells::Pyramid:
          case ReferenceCells::Wedge:
            {
              DEAL_II_NOT_IMPLEMENTED();
              break;
            }
          case ReferenceCells::Hexahedron:
            {
              const auto [face_orientation, face_rotation, face_flip] =
                internal::split_face_orientation(combined_orientation);

              return GeometryInfo<3>::child_cell_on_face(
                RefinementCase<3>(
                  RefinementPossibilities<3>::isotropic_refinement),
                face,
                subface,
                face_orientation,
                face_flip,
                face_rotation);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline std::array<unsigned int, 2>
ReferenceCell<dim>::standard_vertex_to_face_and_vertex_index(
  const unsigned int vertex) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(vertex, n_vertices());
  // Work around a GCC warning at higher optimization levels by making all of
  // these tables the same size
  constexpr unsigned int X = numbers::invalid_unsigned_int;

  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    {
      static constexpr ndarray<unsigned int, 2, 2> table = {
        {{{0, 0}}, {{1, 0}}}};

      return table[vertex];
    }
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              static constexpr ndarray<unsigned int, 6, 2> table = {
                {{{0, 0}}, {{0, 1}}, {{1, 1}}, {{X, X}}, {{X, X}}, {{X, X}}}};

              return table[vertex];
            }
          case ReferenceCells::Quadrilateral:
            {
              return GeometryInfo<2>::standard_quad_vertex_to_line_vertex_index(
                vertex);
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static constexpr ndarray<unsigned int, 6, 2> table = {
                {{{0, 0}}, {{0, 1}}, {{0, 2}}, {{1, 2}}, {{X, X}}, {{X, X}}}};

              return table[vertex];
            }
          case ReferenceCells::Pyramid:
            {
              static constexpr ndarray<unsigned int, 6, 2> table = {
                {{{0, 0}}, {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{X, X}}}};

              return table[vertex];
            }
          case ReferenceCells::Wedge:
            {
              static constexpr ndarray<unsigned int, 6, 2> table = {
                {{{0, 1}}, {{0, 0}}, {{0, 2}}, {{1, 0}}, {{1, 1}}, {{1, 2}}}};

              return table[vertex];
            }
          case ReferenceCells::Hexahedron:
            {
              return GeometryInfo<3>::standard_hex_vertex_to_quad_vertex_index(
                vertex);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return {};
}



template <int dim>
inline std::array<unsigned int, 2>
ReferenceCell<dim>::standard_line_to_face_and_line_index(
  const unsigned int line) const
{
  AssertIndexRange(line, n_lines());

  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 2)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static const std::array<unsigned int, 2> table[6] = {
                {{0, 0}}, {{0, 1}}, {{0, 2}}, {{1, 1}}, {{1, 2}}, {{2, 1}}};

              return table[line];
            }
          case ReferenceCells::Pyramid:
            {
              static const std::array<unsigned int, 2> table[8] = {{{0, 0}},
                                                                   {{0, 1}},
                                                                   {{0, 2}},
                                                                   {{0, 3}},
                                                                   {{1, 2}},
                                                                   {{2, 1}},
                                                                   {{1, 1}},
                                                                   {{2, 2}}};

              return table[line];
            }
          case ReferenceCells::Wedge:
            {
              static const std::array<unsigned int, 2> table[9] = {{{0, 0}},
                                                                   {{0, 2}},
                                                                   {{0, 1}},
                                                                   {{1, 0}},
                                                                   {{1, 1}},
                                                                   {{1, 2}},
                                                                   {{2, 0}},
                                                                   {{2, 1}},
                                                                   {{3, 1}}};

              return table[line];
            }
          case ReferenceCells::Hexahedron:
            {
              return GeometryInfo<3>::standard_hex_line_to_quad_line_index(
                line);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return {};
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::line_to_cell_vertices(const unsigned int line,
                                          const unsigned int vertex) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(vertex, 2);
  AssertIndexRange(line, n_lines());

  if constexpr (dim == 0)
    return vertex;
  else if constexpr (dim == 1)
    return vertex;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              static constexpr ndarray<unsigned int, 3, 2> table = {
                {{{0, 1}}, {{1, 2}}, {{2, 0}}}};
              return table[line][vertex];
            }
          case ReferenceCells::Quadrilateral:
            {
              static constexpr ndarray<unsigned int, 4, 2> table = {
                {{{0, 2}}, {{1, 3}}, {{0, 1}}, {{2, 3}}}};
              return table[line][vertex];
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static constexpr ndarray<unsigned int, 6, 2> table = {
                {{{0, 1}}, {{1, 2}}, {{2, 0}}, {{0, 3}}, {{1, 3}}, {{2, 3}}}};
              return table[line][vertex];
            }
          case ReferenceCells::Pyramid:
            {
              static constexpr ndarray<unsigned int, 8, 2> table = {{{{0, 2}},
                                                                     {{1, 3}},
                                                                     {{0, 1}},
                                                                     {{2, 3}},
                                                                     {{0, 4}},
                                                                     {{1, 4}},
                                                                     {{2, 4}},
                                                                     {{3, 4}}}};
              return table[line][vertex];
            }
          case ReferenceCells::Wedge:
            {
              static constexpr ndarray<unsigned int, 9, 2> table = {{{{0, 1}},
                                                                     {{1, 2}},
                                                                     {{2, 0}},
                                                                     {{3, 4}},
                                                                     {{4, 5}},
                                                                     {{5, 3}},
                                                                     {{0, 3}},
                                                                     {{1, 4}},
                                                                     {{2, 5}}}};
              return table[line][vertex];
            }
          case ReferenceCells::Hexahedron:
            {
              // first four lines comprise the bottom face, next four are the
              // top, and the last four are 'bottom to top'
              static constexpr ndarray<unsigned int, 12, 2> table = {
                {{{0, 2}},
                 {{1, 3}},
                 {{0, 1}},
                 {{2, 3}},
                 {{4, 6}},
                 {{5, 7}},
                 {{4, 5}},
                 {{6, 7}},
                 {{0, 4}},
                 {{1, 5}},
                 {{2, 6}},
                 {{3, 7}}}};
              return table[line][vertex];
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::face_to_cell_lines(
  const unsigned int                 face,
  const unsigned int                 line,
  const types::geometric_orientation combined_face_orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face, n_faces());
  AssertIndexRange(line, face_reference_cell(face).n_lines());
  (void)combined_face_orientation;

  static constexpr unsigned int X = numbers::invalid_unsigned_int;

  if constexpr (dim == 0)
    // We can't get here based on the assertions above: vertices
    // have no faces.
    DEAL_II_ASSERT_UNREACHABLE();
  else if constexpr (dim == 1)
    // We can't get here based on the assertions above: lines
    // have vertices as faces, which have no bounding lines.
    DEAL_II_ASSERT_UNREACHABLE();
  else if constexpr (dim == 2)
    // 2d cells have only one line per face, so the line we are
    // looking for is actually the face we were given:
    return face;
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static constexpr ndarray<unsigned int, 4, 3> table = {
                {{{0, 1, 2}}, {{0, 3, 4}}, {{2, 5, 3}}, {{1, 4, 5}}}};

              return table[face][standard_to_real_face_line(
                line, face, combined_face_orientation)];
            }
          case ReferenceCells::Pyramid:
            {
              static constexpr ndarray<unsigned int, 5, 4> table = {
                {{{0, 1, 2, 3}},
                 {{0, 6, 4, X}},
                 {{1, 5, 7, X}},
                 {{2, 4, 5, X}},
                 {{3, 7, 6, X}}}};

              return table[face][standard_to_real_face_line(
                line, face, combined_face_orientation)];
            }
          case ReferenceCells::Wedge:
            {
              static constexpr ndarray<unsigned int, 5, 4> table = {
                {{{0, 2, 1, X}},
                 {{3, 4, 5, X}},
                 {{6, 7, 0, 3}},
                 {{7, 8, 1, 4}},
                 {{8, 6, 2, 5}}}};

              return table[face][standard_to_real_face_line(
                line, face, combined_face_orientation)];
            }
          case ReferenceCells::Hexahedron:
            {
              const auto [face_orientation, face_rotation, face_flip] =
                internal::split_face_orientation(combined_face_orientation);

              return GeometryInfo<3>::face_to_cell_lines(
                face, line, face_orientation, face_flip, face_rotation);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::face_to_cell_vertices(
  const unsigned int                 face,
  const unsigned int                 vertex,
  const types::geometric_orientation combined_face_orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face, n_faces());
  AssertIndexRange(vertex, face_reference_cell(face).n_vertices());
  AssertIndexRange(combined_face_orientation, n_face_orientations(face));
  AssertDimension(dim, get_dimension());

  if constexpr (dim == 0)
    // We can't get here based on the assertions above: vertices
    // have no faces.
    DEAL_II_ASSERT_UNREACHABLE();
  else if constexpr (dim == 1)
    // A line has only one vertex per face, so the vertex we are
    // looking for is actually the face we were given:
    return face;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              static constexpr ndarray<unsigned int, 3, 2> table = {
                {{{0, 1}}, {{1, 2}}, {{2, 0}}}};

              return table[face][combined_face_orientation ==
                                     numbers::default_geometric_orientation ?
                                   vertex :
                                   (1 - vertex)];
            }
          case ReferenceCells::Quadrilateral:
            {
              const auto [face_orientation, face_rotation, face_flip] =
                internal::split_face_orientation(combined_face_orientation);

              return GeometryInfo<2>::face_to_cell_vertices(
                face, vertex, face_orientation, face_flip, face_rotation);
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static constexpr ndarray<unsigned int, 4, 3> table = {
                {{{0, 1, 2}}, {{1, 0, 3}}, {{0, 2, 3}}, {{2, 1, 3}}}};

              return table[face][standard_to_real_face_vertex(
                vertex, face, combined_face_orientation)];
            }
          case ReferenceCells::Pyramid:
            {
              constexpr auto X = numbers::invalid_unsigned_int;
              static constexpr ndarray<unsigned int, 5, 4> table = {
                {{{0, 1, 2, 3}},
                 {{0, 2, 4, X}},
                 {{3, 1, 4, X}},
                 {{1, 0, 4, X}},
                 {{2, 3, 4, X}}}};

              return table[face][standard_to_real_face_vertex(
                vertex, face, combined_face_orientation)];
            }
          case ReferenceCells::Wedge:
            {
              constexpr auto X = numbers::invalid_unsigned_int;
              static constexpr ndarray<unsigned int, 6, 4> table = {
                {{{1, 0, 2, X}},
                 {{3, 4, 5, X}},
                 {{0, 1, 3, 4}},
                 {{1, 2, 4, 5}},
                 {{2, 0, 5, 3}}}};

              return table[face][standard_to_real_face_vertex(
                vertex, face, combined_face_orientation)];
            }
          case ReferenceCells::Hexahedron:
            {
              const auto [face_orientation, face_rotation, face_flip] =
                internal::split_face_orientation(combined_face_orientation);

              return GeometryInfo<3>::face_to_cell_vertices(
                face, vertex, face_orientation, face_flip, face_rotation);
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::face_and_line_to_cell_vertices(
  const unsigned int                 face,
  const unsigned int                 line,
  const unsigned int                 vertex,
  const types::geometric_orientation combined_face_orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face, n_faces());
  AssertIndexRange(line, this->face_reference_cell(face).n_lines());
  AssertIndexRange(vertex, 2);
  AssertIndexRange(combined_face_orientation, n_face_orientations(face));

  if constexpr (dim == 0)
    // We can't get here based on the assertions above: vertices
    // have no faces.
    DEAL_II_ASSERT_UNREACHABLE();
  else if constexpr (dim == 1)
    // We can't get here based on the assertions above: Lines'
    // faces are vertices that have no lines as sub-objects.
    DEAL_II_ASSERT_UNREACHABLE();
  else if constexpr (dim == 2)
    // For 2d objects, each face has (and is identical to) exactly
    // one line, so we can ask the other function:
    return face_to_cell_vertices(face, vertex, combined_face_orientation);
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              Assert(combined_face_orientation ==
                       numbers::default_geometric_orientation,
                     ExcNotImplemented());

              const static dealii::ndarray<unsigned int, 4, 3, 2> table = {
                {{{{{0, 1}}, {{1, 2}}, {{2, 0}}}},
                 {{{{1, 0}}, {{0, 3}}, {{3, 1}}}},
                 {{{{0, 2}}, {{2, 3}}, {{3, 0}}}},
                 {{{{2, 1}}, {{1, 3}}, {{3, 2}}}}}};

              return table[face][line][vertex];
            }
          case ReferenceCells::Pyramid:
            {
              Assert(combined_face_orientation ==
                       numbers::default_geometric_orientation,
                     ExcNotImplemented());

              static const unsigned int X = static_cast<unsigned int>(-1);
              const static dealii::ndarray<unsigned int, 5, 4, 2> table = {
                {{{{{0, 2}}, {{1, 3}}, {{0, 1}}, {{2, 3}}}},
                 {{{{0, 2}}, {{2, 4}}, {{4, 0}}, {{X, X}}}},
                 {{{{3, 1}}, {{1, 4}}, {{4, 3}}, {{X, X}}}},
                 {{{{1, 0}}, {{0, 4}}, {{4, 1}}, {{X, X}}}},
                 {{{{2, 3}}, {{3, 4}}, {{4, 2}}, {{X, X}}}}}};

              return table[face][line][vertex];
            }
          case ReferenceCells::Wedge:
            {
              Assert(combined_face_orientation ==
                       numbers::default_geometric_orientation,
                     ExcNotImplemented());

              static const unsigned int X = static_cast<unsigned int>(-1);
              const static dealii::ndarray<unsigned int, 5, 4, 2> table = {
                {{{{{1, 0}}, {{0, 2}}, {{2, 1}}, {{X, X}}}},
                 {{{{3, 4}}, {{4, 5}}, {{5, 3}}, {{X, X}}}},
                 {{{{0, 3}}, {{1, 4}}, {{0, 1}}, {{3, 4}}}},
                 {{{{1, 4}}, {{2, 5}}, {{1, 2}}, {{4, 5}}}},
                 {{{{2, 5}}, {{0, 3}}, {{2, 0}}, {{5, 3}}}}}};

              return table[face][line][vertex];
            }
          case ReferenceCells::Hexahedron:
            {
              Assert(combined_face_orientation ==
                       numbers::default_geometric_orientation,
                     ExcNotImplemented());

              const static dealii::ndarray<unsigned int, 6, 4, 2> table = {
                {{{{{0, 4}}, {{2, 6}}, {{0, 2}}, {{4, 6}}}},
                 {{{{1, 5}}, {{3, 7}}, {{1, 3}}, {{5, 7}}}},
                 {{{{0, 1}}, {{4, 5}}, {{0, 4}}, {{1, 5}}}},
                 {{{{2, 3}}, {{6, 7}}, {{2, 6}}, {{3, 7}}}},
                 {{{{0, 2}}, {{1, 3}}, {{0, 1}}, {{2, 3}}}},
                 {{{{4, 6}}, {{5, 7}}, {{4, 5}}, {{6, 7}}}}}};

              return table[face][line][vertex];
            }
        }
    }


  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
Point<dim>
ReferenceCell<dim>::face_vertex_location(const unsigned int face,
                                         const unsigned int vertex) const
{
  return this->vertex(face_to_cell_vertices(
    face, vertex, numbers::default_geometric_orientation));
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::standard_to_real_face_vertex(
  const unsigned int                 vertex,
  const unsigned int                 face,
  const types::geometric_orientation face_orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face, n_faces());
  AssertIndexRange(vertex, face_reference_cell(face).n_vertices());
  AssertIndexRange(face_orientation, n_face_orientations(face));

  if constexpr (dim == 1)
    return vertex;
  else if constexpr (dim == 2)
    return line_vertex_permutations[face_orientation][vertex];
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return triangle_vertex_permutations[face_orientation][vertex];

          case ReferenceCells::Pyramid:
            if (face == 0)
              return quadrilateral_vertex_permutations[face_orientation]
                                                      [vertex];
            else
              return triangle_vertex_permutations[face_orientation][vertex];

          case ReferenceCells::Wedge:
            if (face < 2)
              return triangle_vertex_permutations[face_orientation][vertex];
            else
              return quadrilateral_vertex_permutations[face_orientation]
                                                      [vertex];

          case ReferenceCells::Hexahedron:
            return quadrilateral_vertex_permutations[face_orientation][vertex];
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::standard_to_real_face_line(
  const unsigned int                 line,
  const unsigned int                 face,
  const types::geometric_orientation face_orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face, n_faces());
  AssertIndexRange(line, face_reference_cell(face).n_lines());
  AssertIndexRange(face_orientation, n_face_orientations(face));

  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 2)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return triangle_line_permutations[face_orientation][line];

          case ReferenceCells::Pyramid:
            if (face == 0)
              return quadrilateral_line_permutations[face_orientation][line];
            else
              return triangle_line_permutations[face_orientation][line];

          case ReferenceCells::Wedge:
            if (face < 2)
              return triangle_line_permutations[face_orientation][line];
            else
              return quadrilateral_line_permutations[face_orientation][line];

          case ReferenceCells::Hexahedron:
            return quadrilateral_line_permutations[face_orientation][line];
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



namespace ReferenceCells
{
  template <int dim>
  constexpr const std::vector<ReferenceCell<dim>>
  get_reference_cells_in_dim()
  {
    if constexpr (dim == 0)
      return {{ReferenceCells::Vertex}};
    else if constexpr (dim == 1)
      return {{ReferenceCells::Line}};
    else if constexpr (dim == 2)
      return {{ReferenceCells::Triangle, ReferenceCells::Quadrilateral}};
    else if constexpr (dim == 3)
      return {{ReferenceCells::Tetrahedron,
               ReferenceCells::Pyramid,
               ReferenceCells::Wedge,
               ReferenceCells::Hexahedron}};
    else
      DEAL_II_NOT_IMPLEMENTED();

    return {};
  }



  template <int dim>
  inline constexpr const ReferenceCell<dim> &
  get_simplex()
  {
    if constexpr (dim == 0)
      return ReferenceCells::Vertex;
    else if constexpr (dim == 1)
      return ReferenceCells::Line;
    else if constexpr (dim == 2)
      return ReferenceCells::Triangle;
    else if constexpr (dim == 3)
      return ReferenceCells::Tetrahedron;
    else
      DEAL_II_NOT_IMPLEMENTED();

    return ReferenceCells::Invalid<dim>;
  }



  template <int dim>
  inline constexpr const ReferenceCell<dim> &
  get_hypercube()
  {
    if constexpr (dim == 0)
      return ReferenceCells::Vertex;
    else if constexpr (dim == 1)
      return ReferenceCells::Line;
    else if constexpr (dim == 2)
      return ReferenceCells::Quadrilateral;
    else if constexpr (dim == 3)
      return ReferenceCells::Hexahedron;
    else
      DEAL_II_NOT_IMPLEMENTED();

    return ReferenceCells::Invalid<dim>;
  }



  template <int dim>
  inline constexpr unsigned int
  n_reference_cells_in_dim()
  {
    if constexpr (dim == 0 || dim == 1)
      return 1; // Vertex or Line
    else if (dim == 2)
      return 2; // Quad and Tri
    else if (dim == 3)
      return 4; // Tet, Pyramid, Wedge and Hex
    else
      DEAL_II_NOT_IMPLEMENTED();

    return 0;
  }



  template <int dim>
  inline ReferenceCell<dim>
  n_vertices_to_reference_cell(const unsigned int n_vertices)
  {
    if constexpr (dim == 0)
      if (n_vertices == 1)
        return ReferenceCells::Vertex;

    if constexpr (dim == 1)
      if (n_vertices == 2)
        return ReferenceCells::Line;

    if constexpr (dim == 2)
      {
        if (n_vertices == 3)
          return ReferenceCells::Triangle;
        else if (n_vertices == 4)
          return ReferenceCells::Quadrilateral;
      }

    if constexpr (dim == 3)
      {
        if (n_vertices == 4)
          return ReferenceCells::Tetrahedron;
        else if (n_vertices == 5)
          return ReferenceCells::Pyramid;
        if (n_vertices == 6)
          return ReferenceCells::Wedge;
        else if (n_vertices == 8)
          return ReferenceCells::Hexahedron;
      }

    Assert(false,
           ExcMessage("The combination of dim = " + std::to_string(dim) +
                      " and n_vertices = " + std::to_string(n_vertices) +
                      " does not correspond to a known reference cell type."));
    return ReferenceCells::Invalid<dim>;
  }



  template <int dim>
  inline constexpr unsigned int
  max_n_vertices()
  {
    return GeometryInfo<dim>::vertices_per_cell;
  }



  template <int dim>
  inline constexpr unsigned int
  max_n_lines()
  {
    return GeometryInfo<dim>::lines_per_cell;
  }



  template <int dim>
  inline constexpr unsigned int
  max_n_faces()
  {
    return GeometryInfo<dim>::faces_per_cell;
  }



  template <int dim>
  inline constexpr unsigned int
  max_n_children()
  {
    // Pyramids (3D) have 10 children.
    return dim == 3 ? 10 : GeometryInfo<dim>::max_children_per_cell;
  }
} // namespace ReferenceCells



template <int dim>
inline ReferenceCell<dim>
ReferenceCell<dim>::n_vertices_to_type(const int          dim_,
                                       const unsigned int n_vertices)
{
  AssertDimension(dim, dim_);
  return ReferenceCells::n_vertices_to_reference_cell<dim>(n_vertices);
}



template <int dim>
inline double
ReferenceCell<dim>::d_linear_shape_function(const Point<dim>  &xi,
                                            const unsigned int i) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(i, n_vertices());

  if constexpr (dim == 0)
    {
      (void)xi;
      return 1.0;
    }
  else if constexpr (dim == 1)
    {
      return GeometryInfo<dim>::d_linear_shape_function(xi, i);
    }
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Quadrilateral:
            return GeometryInfo<dim>::d_linear_shape_function(xi, i);
          case ReferenceCells::Triangle:
            {
              // see also BarycentricPolynomials<2>::compute_value
              switch (i)
                {
                  case 0:
                    return 1.0 - xi[std::min(0, dim - 1)] -
                           xi[std::min(1, dim - 1)];
                  case 1:
                    return xi[std::min(0, dim - 1)];
                  case 2:
                    return xi[std::min(1, dim - 1)];
                  default:
                    DEAL_II_ASSERT_UNREACHABLE();
                }
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Hexahedron:
            return GeometryInfo<dim>::d_linear_shape_function(xi, i);

          case ReferenceCells::Tetrahedron:
            {
              // see also BarycentricPolynomials<3>::compute_value
              switch (i)
                {
                  case 0:
                    return 1.0 - xi[std::min(0, dim - 1)] -
                           xi[std::min(1, dim - 1)] - xi[std::min(2, dim - 1)];
                  case 1:
                    return xi[std::min(0, dim - 1)];
                  case 2:
                    return xi[std::min(1, dim - 1)];
                  case 3:
                    return xi[std::min(2, dim - 1)];
                  default:
                    DEAL_II_ASSERT_UNREACHABLE();
                }
            }

          case ReferenceCells::Pyramid:
            {
              // see also ScalarLagrangePolynomialPyramid::compute_value()
              const double Q14 = 0.25;

              const double r = xi[std::min(0, dim - 1)];
              const double s = xi[std::min(1, dim - 1)];
              const double t = xi[std::min(2, dim - 1)];

              const double ratio =
                (std::fabs(t - 1.0) > 1.0e-14 ? (r * s * t) / (1.0 - t) : 0.0);

              if (i == 0)
                return Q14 * ((1.0 - r) * (1.0 - s) - t + ratio);
              if (i == 1)
                return Q14 * ((1.0 + r) * (1.0 - s) - t - ratio);
              if (i == 2)
                return Q14 * ((1.0 - r) * (1.0 + s) - t - ratio);
              if (i == 3)
                return Q14 * ((1.0 + r) * (1.0 + s) - t + ratio);
              else
                return t;
            }

          case ReferenceCells::Wedge:
            // see also ScalarLagrangePolynomialWedge::compute_value()
            return ReferenceCells::Triangle.d_linear_shape_function(
                     Point<2>(xi[std::min(0, dim - 1)],
                              xi[std::min(1, dim - 1)]),
                     i % 3) *
                   ReferenceCells::Line.d_linear_shape_function(
                     Point<1>(xi[std::min(2, dim - 1)]), i / 3);
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return 0.0;
}



template <int dim>
inline Tensor<1, dim>
ReferenceCell<dim>::d_linear_shape_function_gradient(const Point<dim>  &xi,
                                                     const unsigned int i) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return GeometryInfo<dim>::d_linear_shape_function_gradient(xi, i);
  else if constexpr (dim == 1)
    return GeometryInfo<dim>::d_linear_shape_function_gradient(xi, i);
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Quadrilateral:
            return GeometryInfo<dim>::d_linear_shape_function_gradient(xi, i);

          case ReferenceCells::Triangle:
            // see also BarycentricPolynomials<2>::compute_grad()
            switch (i)
              {
                case 0:
                  return Point<dim>(-1.0, -1.0);
                case 1:
                  return Point<dim>(+1.0, +0.0);
                case 2:
                  return Point<dim>(+0.0, +1.0);
                default:
                  DEAL_II_ASSERT_UNREACHABLE();
              }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Hexahedron:
            return GeometryInfo<dim>::d_linear_shape_function_gradient(xi, i);
          default:
            DEAL_II_NOT_IMPLEMENTED();
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return Point<dim>(+0.0, +0.0, +0.0);
}



template <int dim>
inline double
ReferenceCell<dim>::volume() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return 1;
  else if constexpr (dim == 1)
    return 1;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            return 1. / 2.;
          case ReferenceCells::Quadrilateral:
            return 1;
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return 1. / 6.;
          case ReferenceCells::Pyramid:
            return 4. / 3.;
          case ReferenceCells::Wedge:
            return 1. / 2.;
          case ReferenceCells::Hexahedron:
            return 1;
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return 0.0;
}



template <int dim>
inline double
ReferenceCell<dim>::face_measure(const unsigned int face_no) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face_no, n_faces());
  constexpr double X = std::numeric_limits<double>::signaling_NaN();

  if constexpr (dim == 0)
    return 1.0;
  else if constexpr (dim == 1)
    return 1.0;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Quadrilateral:
            return 1.0;
          case ReferenceCells::Triangle:
            static const std::array<double, 5> tri_faces{
              {1.0, std::sqrt(2.0), 1.0, X, X}};
            return tri_faces[face_no];
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Hexahedron:
            return 1.0;
          case ReferenceCells::Tetrahedron:
            {
              static const std::array<double, 5> tet_faces{
                {0.5, 0.5, 0.5, std::sqrt(3.0) / 2.0, X}};
              return tet_faces[face_no];
            }
          case ReferenceCells::Pyramid:
            {
              static const std::array<double, 5> pyramid_faces{
                {4,
                 std::sqrt(2.0),
                 std::sqrt(2.0),
                 std::sqrt(2.0),
                 std::sqrt(2.0)}};
              return pyramid_faces[face_no];
            }
          case ReferenceCells::Wedge:
            {
              const std::array<double, 5> wedge_faces{
                {0.5, 0.5, 1.0, std::sqrt(2.0), 1.0}};
              return wedge_faces[face_no];
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return X;
}



template <int dim>
inline Point<dim>
ReferenceCell<dim>::barycenter() const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    return Point<dim>();
  else if constexpr (dim == 1)
    return Point<dim>(1. / 2.);
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            return Point<dim>(1. / 3., 1. / 3.);
          case ReferenceCells::Quadrilateral:
            return Point<dim>(1. / 2., 1. / 2.);
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            return Point<dim>(1. / 4., 1. / 4., 1. / 4.);
          case ReferenceCells::Pyramid:
            return Point<dim>(0, 0, 1. / 4.);
          case ReferenceCells::Wedge:
            return Point<dim>(1. / 3, 1. / 3, 1. / 2.);
          case ReferenceCells::Hexahedron:
            return Point<dim>(1. / 2., 1. / 2., 1. / 2.);
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return Point<dim>();
}



template <int dim>
inline bool
ReferenceCell<dim>::contains_point(const Point<dim> &p,
                                   const double      tolerance) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    {
      // Vertices are special cases in that they do not actually
      // have coordinates. Error out if this function is called
      // with a vertex:
      Assert(false,
             ExcMessage("Vertices are zero-dimensional objects and "
                        "as a consequence have no coordinates. You "
                        "cannot meaningfully ask whether a point is "
                        "inside a vertex (within a certain tolerance) "
                        "without coordinate values."));
      return false;
    }
  else if constexpr (dim == 1)
    {
      for (unsigned int d = 0; d < dim; ++d)
        if ((p[d] < -tolerance) || (p[d] > 1 + tolerance))
          return false;
      return true;
    }
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Quadrilateral:
            {
              for (unsigned int d = 0; d < dim; ++d)
                if ((p[d] < -tolerance) || (p[d] > 1 + tolerance))
                  return false;
              return true;
            }
          case ReferenceCells::Triangle:
            {
              // First make sure that we are in the first quadrant or octant
              for (unsigned int d = 0; d < dim; ++d)
                if (p[d] < -tolerance)
                  return false;

              // Now we also need to make sure that we are below the diagonal
              // line or plane that delineates the simplex. This diagonal is
              // given by sum(p[d])<=1, and a diagonal a distance eps away is
              // given by sum(p[d])<=1+eps*sqrt(d). (For example, the point at
              // (1,1) is a distance of 1/sqrt(2) away from the diagonal. That
              // is, its sum satisfies
              //   sum(p[d]) = 2 <= 1 + (1/sqrt(2)) * sqrt(2)
              // in other words, it satisfies the predicate with eps=1/sqrt(2).)
              double sum = 0;
              for (unsigned int d = 0; d < dim; ++d)
                sum += p[d];
              return (sum <= 1 + tolerance * std::sqrt(1. * dim));
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Hexahedron:
            {
              for (unsigned int d = 0; d < dim; ++d)
                if ((p[d] < -tolerance) || (p[d] > 1 + tolerance))
                  return false;
              return true;
            }

          case ReferenceCells::Tetrahedron:
            {
              // First make sure that we are in the first quadrant or octant
              for (unsigned int d = 0; d < dim; ++d)
                if (p[d] < -tolerance)
                  return false;

              // Now we also need to make sure that we are below the diagonal
              // line or plane that delineates the simplex. This diagonal is
              // given by sum(p[d])<=1, and a diagonal a distance eps away is
              // given by sum(p[d])<=1+eps*sqrt(d). (For example, the point at
              // (1,1) is a distance of 1/sqrt(2) away from the diagonal. That
              // is, its sum satisfies
              //   sum(p[d]) = 2 <= 1 + (1/sqrt(2)) * sqrt(2)
              // in other words, it satisfies the predicate with eps=1/sqrt(2).)
              double sum = 0;
              for (unsigned int d = 0; d < dim; ++d)
                sum += p[d];
              return (sum <= 1 + tolerance * std::sqrt(1. * dim));
            }

          case ReferenceCells::Pyramid:
            {
              // A pyramid only lives in the upper half-space:
              if (p[2] < -tolerance)
                return false;

              // It also only lives in the space below z=1:
              if (p[2] > 1 + tolerance)
                return false;

              // Within what's left of the space, a pyramid is a cone that
              // tapers towards the top. First compute the distance of the point
              // to the axis in the max norm (this is the right norm because the
              // vertices of the pyramid are at points +/-1, +/-1):
              const double distance_from_axis =
                std::max(std::fabs(p[0]), std::fabs(p[1]));

              // We are inside the pyramid if the distance from the axis is less
              // than (1-z)
              return (distance_from_axis <= 1 + tolerance - p[2]);
            }

          case ReferenceCells::Wedge:
            {
              // The wedge we use is a triangle extruded into the third
              // dimension by one unit. So we can use the same logic as for
              // triangles above (i.e., for the simplex above, using dim==2)
              // and then check the third dimension separately.

              if ((p[0] < -tolerance) || (p[1] < -tolerance))
                return false;

              const double sum = p[0] + p[1];
              if (sum > 1 + tolerance * std::sqrt(2.0))
                return false;

              if (p[2] < -tolerance)
                return false;
              if (p[2] > 1 + tolerance)
                return false;

              return true;
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return false;
}



template <int dim>
inline Tensor<1, dim>
ReferenceCell<dim>::face_tangent_vector(const unsigned int face_no,
                                        const unsigned int i) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face_no, n_faces());
  AssertIndexRange(i, dim - 1);

  if constexpr (dim == 0)
    // 0d cells (vertices) have no faces
    DEAL_II_ASSERT_UNREACHABLE();
  else if constexpr (dim == 1)
    // 1d cells (lines) have points as faces which have no
    // tangent space
    DEAL_II_ASSERT_UNREACHABLE();
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Quadrilateral:
            return GeometryInfo<dim>::unit_tangential_vectors[face_no][i];
          case ReferenceCells::Triangle:
            {
              constexpr std::array<Tensor<1, dim>, 3> table = {
                {Point<dim>(1, 0),
                 Point<dim>(-numbers::SQRT1_2, +numbers::SQRT1_2),
                 Point<dim>(0, -1)}};

              return table[face_no];
            }
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Hexahedron:
            return GeometryInfo<dim>::unit_tangential_vectors[face_no][i];
          case ReferenceCells::Tetrahedron:
            {
              // We need std::pow(1.0/3.0, 0.25) in a constexpr context, but
              // that function isn't constexpr yet so hard-code the value and
              // assert that it is close
              constexpr double third_r4 = 0.7598356856515925473311877;
              Assert(std::abs((third_r4 * third_r4) * (third_r4 * third_r4) -
                              1.0 / 3.0) < 1e-14,
                     ExcInternalError());
              constexpr ndarray<Tensor<1, dim>, 4, 2> table = {
                {{{Point<dim>(0, 1, 0), Point<dim>(1, 0, 0)}},
                 {{Point<dim>(1, 0, 0), Point<dim>(0, 0, 1)}},
                 {{Point<dim>(0, 0, 1), Point<dim>(0, 1, 0)}},
                 {{Point<dim>(-third_r4, +third_r4, 0),
                   Point<dim>(-third_r4, 0, +third_r4)}}}};

              return table[face_no][i];
            }
          case ReferenceCells::Pyramid:
            {
              constexpr ndarray<Tensor<1, dim>, 5, 2> table = {
                {{{Point<dim>(0, 1, 0), Point<dim>(1, 0, 0)}},
                 {{Point<dim>(+numbers::SQRT1_2, 0, +numbers::SQRT1_2),
                   Point<dim>(0, 1, 0)}},
                 {{Point<dim>(+numbers::SQRT1_2, 0, -numbers::SQRT1_2),
                   Point<dim>(0, 1, 0)}},
                 {{Point<dim>(1, 0, 0),
                   Point<dim>(0, +numbers::SQRT1_2, +numbers::SQRT1_2)}},
                 {{Point<dim>(1, 0, 0),
                   Point<dim>(0, +numbers::SQRT1_2, -numbers::SQRT1_2)}}}};

              return table[face_no][i];
            }
          case ReferenceCells::Wedge:
            {
              constexpr ndarray<Tensor<1, dim>, 5, 2> table = {
                {{{Point<dim>(0, 1, 0), Point<dim>(1, 0, 0)}},
                 {{Point<dim>(1, 0, 0), Point<dim>(0, 1, 0)}},
                 {{Point<dim>(1, 0, 0), Point<dim>(0, 0, 1)}},
                 {{Point<dim>(-numbers::SQRT1_2, +numbers::SQRT1_2, 0),
                   Point<dim>(0, 0, 1)}},
                 {{Point<dim>(0, 0, 1), Point<dim>(0, 1, 0)}}}};

              return table[face_no][i];
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return {};
}



template <int dim>
inline Tensor<1, dim>
ReferenceCell<dim>::face_normal_vector(const unsigned int face_no) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face_no, n_faces());

  if (is_hyper_cube())
    return GeometryInfo<dim>::unit_normal_vector[face_no];
  else if constexpr (dim == 2)
    {
      Assert(*this == ReferenceCells::Triangle, ExcInternalError());

      // Return the rotated vector
      return cross_product_2d(face_tangent_vector(face_no, 0));
    }
  else if constexpr (dim == 3)
    return cross_product_3d(face_tangent_vector(face_no, 0),
                            face_tangent_vector(face_no, 1));

  DEAL_II_NOT_IMPLEMENTED();
  return {};
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::n_face_orientations(const unsigned int face_no) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face_no, n_faces());

  switch (face_reference_cell(face_no))
    {
      case ReferenceCells::Vertex:
        return 1;
      case ReferenceCells::Line:
        return 2;
      case ReferenceCells::Triangle:
        return 6;
      case ReferenceCells::Quadrilateral:
        return 8;
      default:
        DEAL_II_NOT_IMPLEMENTED();
    }

  DEAL_II_ASSERT_UNREACHABLE();
  return numbers::invalid_unsigned_int;
}



template <int dim>
inline types::geometric_orientation
ReferenceCell<dim>::face_to_cell_line_orientation(
  const unsigned int                 face_line_no,
  const unsigned int                 face_no,
  const types::geometric_orientation combined_face_orientation,
  const types::geometric_orientation line_orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  (void)face_line_no;
  (void)face_no;
  (void)combined_face_orientation;
  (void)line_orientation;

  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 2)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 3)
    {
      constexpr auto         D = numbers::default_geometric_orientation;
      constexpr auto         R = numbers::reverse_line_orientation;
      constexpr unsigned int X = numbers::invalid_unsigned_int;

      auto quad_face = [=]() {
        static constexpr dealii::ndarray<types::geometric_orientation, 2, 8>
          orientation_quad{
            {{{D, D, D, R, R, R, R, D}}, {{D, D, R, D, R, R, D, R}}}};
        // We use face_line_no / 2 here since lines i and i + 1 are parallel
        // and, on a given face, have the same relative orientations.
        const bool match =
          (line_orientation ==
           orientation_quad[face_line_no / 2][combined_face_orientation]);

        return match ? numbers::default_geometric_orientation :
                       numbers::reverse_line_orientation;
      };

      constexpr dealii::ndarray<types::geometric_orientation, 2, 6>
        orientation_triangle{{{{D, R, D, R, D, R}}, {{R, D, R, D, R, D}}}};

      switch (this->kind)
        {
          case ReferenceCells::Tetrahedron:
            {
              static constexpr dealii::ndarray<unsigned int, 4, 3>
                         combined_lines{
                           {{{0, 0, 0}}, {{X, 0, 1}}, {{X, 0, X}}, {{X, X, X}}}};
              const auto combined_line = combined_lines[face_no][face_line_no];

              Assert(
                combined_line != X,
                ExcMessage(
                  "This function can only be called for following face-line "
                  "combinations: (0,0), (0,1), (0,2), (1,1), (1,2), (2,1)"));

              const bool match =
                (line_orientation ==
                 orientation_triangle[combined_line]
                                     [combined_face_orientation]);
              return match ? numbers::default_geometric_orientation :
                             numbers::reverse_line_orientation;
            }
          case ReferenceCells::Wedge:
            if (face_no < 2)
              {
                // lines 0,1,2 (face 0, face_line_no 0,1,2) are not
                // oriented the same way in the cell and on the face
                // lines 4,5,6 (face 1, face_line 0,1,2) are
                // oriented the same way in the cell and on the faces
                static constexpr dealii::ndarray<unsigned int, 2, 3>
                           combined_lines{{{{1, 1, 1}}, {{0, 0, 0}}}};
                const auto combined_line =
                  combined_lines[face_no][face_line_no];

                const bool match =
                  (line_orientation ==
                   orientation_triangle[combined_line]
                                       [combined_face_orientation]);
                return match ? numbers::default_geometric_orientation :
                               numbers::reverse_line_orientation;
              }
            else
              return quad_face();
          case ReferenceCells::Pyramid:
            if (face_no == 0)
              return quad_face();
            else
              {
                // face_line_no 0 already done above
                Assert(face_line_no == 1 || face_line_no == 2,
                       ExcMessage(
                         "Invalid face line number for the triangular faces"));

                // face 0 with lines 0-3 already done above
                // lines 6 (face 1, face_line_no 1) and 5 (face 2, face_line_no
                // 1) are oriented the same way in the cell and on the faces
                // lines 4 (face 1, face_line 2) and 7 (face 2, face_line 2) are
                // not oriented the same way in the cell and on the faces
                static constexpr dealii::ndarray<unsigned int, 3, 3>
                  combined_lines{{{{X, X, X}}, {{X, 0, 1}}, {{X, 0, 1}}}};

                const auto combined_line =
                  combined_lines[face_no][face_line_no];

                const bool match =
                  (line_orientation ==
                   orientation_triangle[combined_line]
                                       [combined_face_orientation]);
                return match ? numbers::default_geometric_orientation :
                               numbers::reverse_line_orientation;
              }
          case ReferenceCells::Hexahedron:
            return quad_face();
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_geometric_orientation;
}



template <int dim>
inline unsigned int
ReferenceCell<dim>::opposite_face_index(const unsigned int face_no) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertIndexRange(face_no, n_faces());

  if constexpr (dim == 0)
    DEAL_II_NOT_IMPLEMENTED();
  else if constexpr (dim == 1)
    return (face_no + 1) % (this->get_dimension() + 1);
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Quadrilateral:
            return GeometryInfo<2>::opposite_face[face_no];
          case ReferenceCells::Triangle:
            return (face_no + 1) % (this->get_dimension() + 1);
        }
    }
  else if constexpr (dim == 3)
    {
      switch (this->kind)
        {
          case ReferenceCells::Hexahedron:
            return GeometryInfo<3>::opposite_face[face_no];
          case ReferenceCells::Tetrahedron:
            return (face_no + 1) % (this->get_dimension() + 1);
          case ReferenceCells::Pyramid:
            {
              switch (face_no)
                {
                  case 0:
                    return 0;
                  case 1:
                    return 2;
                  case 2:
                    return 1;
                  case 3:
                    return 4;
                  case 4:
                    return 3;
                  default:
                    DEAL_II_ASSERT_UNREACHABLE();
                    return numbers::invalid_unsigned_int;
                }
            }
          case ReferenceCells::Wedge:
            {
              switch (face_no)
                {
                  case 0:
                    return 1;
                  case 1:
                    return 0;
                  case 2:
                    return 3;
                  case 3:
                    return 4;
                  case 4:
                    return 2;
                  default:
                    DEAL_II_ASSERT_UNREACHABLE();
                    return numbers::invalid_unsigned_int;
                }
            }
        }
    }

  DEAL_II_NOT_IMPLEMENTED();
  return numbers::invalid_unsigned_int;
}



namespace internal
{
  template <int dim, typename T>
  class NoPermutation : public dealii::ExceptionBase
  {
  public:
    /**
     * Constructor.
     */
    NoPermutation(const ReferenceCell<dim> &entity_type,
                  const ArrayView<const T> &vertices_0,
                  const ArrayView<const T> &vertices_1)
      : entity_type(entity_type)
      , vertices_0(vertices_0)
      , vertices_1(vertices_1)
    {
      Assert(vertices_0.size() >= entity_type.n_vertices(), ExcInternalError());
      Assert(vertices_1.size() >= entity_type.n_vertices(), ExcInternalError());
    }

    /**
     * Destructor.
     */
    virtual ~NoPermutation() noexcept override = default;

    /**
     * Print error message to @p out.
     */
    virtual void
    print_info(std::ostream &out) const override
    {
      out << '[';

      const unsigned int n_vertices = entity_type.n_vertices();

      for (unsigned int i = 0; i < n_vertices; ++i)
        {
          out << vertices_0[i];
          if (i + 1 != n_vertices)
            out << ',';
        }

      out << "] is not a valid permutation of [";

      for (unsigned int i = 0; i < n_vertices; ++i)
        {
          out << vertices_1[i];
          if (i + 1 != n_vertices)
            out << ',';
        }

      out << "]." << std::endl;
    }

    /**
     * Entity type.
     */
    const ReferenceCell<dim> entity_type;

    /**
     * First set of values.
     */
    const ArrayView<const T> vertices_0;

    /**
     * Second set of values.
     */
    const ArrayView<const T> vertices_1;
  };

} // namespace internal



template <int dim>
template <typename T, std::size_t N>
inline types::geometric_orientation
ReferenceCell<dim>::compute_orientation(
  const std::array<T, N> &vertices_0,
  const std::array<T, N> &vertices_1) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  Assert(N >= n_vertices(),
         ExcMessage("The number of array elements must be equal to or "
                    "greater than the number of vertices of the cell "
                    "referenced by this object."));

  // Call the non-deprecated function, taking care of calling it only with
  // those array elements that we actually care about (see the note
  // in the documentation about the arguments potentially being
  // larger arrays than necessary).
  return get_combined_orientation(
    make_array_view(vertices_0.begin(), vertices_0.begin() + n_vertices()),
    make_array_view(vertices_1.begin(), vertices_1.begin() + n_vertices()));
}



template <int dim>
template <typename T>
types::geometric_orientation
ReferenceCell<dim>::get_combined_orientation(
  const ArrayView<const T> &vertices_0,
  const ArrayView<const T> &vertices_1) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  Assert(vertices_0.size() == n_vertices(),
         ExcMessage("The number of array elements must be equal to "
                    "the number of vertices of the cell "
                    "referenced by this object."));
  Assert(vertices_1.size() == n_vertices(),
         ExcMessage("The number of array elements must be equal to "
                    "the number of vertices of the cell "
                    "referenced by this object."));

  auto compute_orientation = [&](const auto        &table,
                                 const unsigned int n_vertices) {
    for (types::geometric_orientation o = 0; o < table.size(); ++o)
      {
        bool match = true;
        for (unsigned int j = 0; j < n_vertices; ++j)
          {
            match &= (vertices_0[j] == vertices_1[table[o][j]]);
            if (match == false)
              break;
          }

        if (match == true)
          return o;
      }

    // Do not use `this` in Assert because nvcc when using C++20 assumes that
    // `this` is an integer and we get the following error: invalid type
    // argument of unary '*' (have 'int')
    [[maybe_unused]] const auto &ref_cell = *this;
    Assert(false,
           (internal::NoPermutation<dim, T>(ref_cell, vertices_0, vertices_1)));
    return std::numeric_limits<types::geometric_orientation>::max();
  };

  if constexpr (dim == 0)
    return compute_orientation(vertex_vertex_permutations, 1);
  else if constexpr (dim == 1)
    return compute_orientation(line_vertex_permutations, 2);
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            return compute_orientation(triangle_vertex_permutations, 3);
          case ReferenceCells::Quadrilateral:
            return compute_orientation(quadrilateral_vertex_permutations, 4);
        }
    }
  else if constexpr (dim == 3)
    DEAL_II_NOT_IMPLEMENTED();

  Assert(false,
         (internal::NoPermutation<dim, T>(*this, vertices_0, vertices_1)));
  return std::numeric_limits<types::geometric_orientation>::max();
}



template <int dim>
template <typename T>
boost::container::small_vector<T, 8>
ReferenceCell<dim>::permute_by_combined_orientation(
  const ArrayView<const T>          &vertices,
  const types::geometric_orientation orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());
  AssertDimension(vertices.size(), n_vertices());

  const auto permute =
    [this, &vertices](const auto                        &table,
                      const types::geometric_orientation orientation) {
      AssertIndexRange(orientation, table.size());

      boost::container::small_vector<T, 8> result(this->n_vertices());
      for (unsigned int j = 0; j < result.size(); ++j)
        result[j] = vertices[table[orientation][j]];
      return result;
    };

  if constexpr (dim == 0)
    return permute(vertex_vertex_permutations, orientation);
  else if constexpr (dim == 1)
    return permute(line_vertex_permutations, orientation);
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            return permute(triangle_vertex_permutations, orientation);
          case ReferenceCells::Quadrilateral:
            return permute(quadrilateral_vertex_permutations, orientation);
        }
    }
  else if constexpr (dim == 3)
    DEAL_II_NOT_IMPLEMENTED();

  DEAL_II_NOT_IMPLEMENTED();
  return {};
}



template <int dim>
inline types::geometric_orientation
ReferenceCell<dim>::get_inverse_combined_orientation(
  const types::geometric_orientation orientation) const
{
  Assert(*this != ReferenceCells::Invalid<dim>, ExcNotImplemented());

  if constexpr (dim == 0)
    // Things are always default-oriented in 1D
    return orientation;
  else if constexpr (dim == 1)
    // the 1d orientations are the identity and a flip: i.e., the
    // identity and an involutory mapping
    return orientation;
  else if constexpr (dim == 2)
    {
      switch (this->kind)
        {
          case ReferenceCells::Triangle:
            {
              AssertIndexRange(orientation, 6);
              constexpr std::array<types::geometric_orientation, 6> inverses{
                {0, 1, 4, 3, 2, 5}};
              return inverses[orientation];
            }
          case ReferenceCells::Quadrilateral:
            {
              AssertIndexRange(orientation, 8);
              constexpr std::array<types::geometric_orientation, 8> inverses{
                {0, 1, 6, 3, 4, 5, 2, 7}};
              return inverses[orientation];
            }
        }
    }
  else
    {
      (void)orientation;
      DEAL_II_NOT_IMPLEMENTED();
    }

  DEAL_II_NOT_IMPLEMENTED();
  return std::numeric_limits<types::geometric_orientation>::max();
}


DEAL_II_NAMESPACE_CLOSE

#endif
