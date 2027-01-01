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


// Check ArborX wrapper: intersection of rays with bounding boxes, unordered and
// ordered.

#include <deal.II/arborx/access_traits.h>
#include <deal.II/arborx/bvh.h>

#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>

#include "../tests.h"

#if ARBORX_VERSION_MAJOR >= 2

// Unit-size boxes [i,i+1]x[0,1]x[0,1], i=0..3, placed along the x axis.
std::vector<BoundingBox<3, float>>
make_boxes()
{
  std::vector<BoundingBox<3, float>> boxes;
  for (unsigned int i = 0; i < 4; ++i)
    boxes.emplace_back(std::make_pair(Point<3, float>(i, 0., 0.),
                                      Point<3, float>(i + 1., 1., 1.)));
  return boxes;
}

template <typename Number>
std::vector<ArborXWrappers::Ray<Number>>
make_rays()
{
  std::vector<ArborXWrappers::Ray<Number>> rays;
  // Hits all four boxes going in +x.
  rays.emplace_back(Point<3, Number>(-1., 0.5, 0.5),
                    Tensor<1, 3, Number>({1., 0., 0.}));
  // Same line going in -x: the boxes are behind the ray.
  rays.emplace_back(Point<3, Number>(-1., 0.5, 0.5),
                    Tensor<1, 3, Number>({-1., 0., 0.}));
  // Starts in the middle of the third box, going in -x (non-normalized dir.).
  rays.emplace_back(Point<3, Number>(2.5, 0.5, 0.5),
                    Tensor<1, 3, Number>({-3., 0., 0.}));
  // Misses everything.
  rays.emplace_back(Point<3, Number>(-1., 2.5, 0.5),
                    Tensor<1, 3, Number>({1., 0., 0.}));
  // Going in +y from the second box.
  rays.emplace_back(Point<3, Number>(1.5, -1., 0.5),
                    Tensor<1, 3, Number>({0., 1., 0.}));
  return rays;
}

std::vector<int>
sorted_results(const std::vector<int> &indices,
               const std::vector<int> &offset,
               const unsigned int      q)
{
  std::vector<int> r(indices.begin() + offset[q],
                     indices.begin() + offset[q + 1]);
  std::sort(r.begin(), r.end());
  return r;
}

template <typename Predicate, typename BVHType>
void
check(BVHType                             &bvh,
      const Predicate                     &predicate,
      const std::vector<std::vector<int>> &reference,
      const bool                           ordered)
{
  const auto [indices, offset] = bvh.query(predicate);
  AssertThrow(offset.size() == reference.size() + 1, ExcInternalError());
  for (unsigned int q = 0; q < reference.size(); ++q)
    {
      std::vector<int> result(indices.begin() + offset[q],
                              indices.begin() + offset[q + 1]);
      if (!ordered)
        std::sort(result.begin(), result.end());
      AssertThrow(result == reference[q], ExcInternalError());
    }
}

void
test_boxes()
{
  const auto                                 boxes = make_boxes();
  ArborXWrappers::BVH<BoundingBox<3, float>> bvh(boxes);
  const auto                                 rays = make_rays<float>();

  const std::vector<std::vector<int>> reference = {
    {0, 1, 2, 3}, {}, {0, 1, 2}, {}, {1}};
  check(bvh,
        ArborXWrappers::RayIntersectPredicate<float>(rays),
        reference,
        false);

  // The ordered query returns the boxes by increasing distance from the origin
  // of the ray.
  const std::vector<std::vector<int>> reference_ordered = {
    {0, 1, 2, 3}, {}, {2, 1, 0}, {}, {1}};
  check(bvh,
        ArborXWrappers::RayOrderedIntersectPredicate<float>(rays),
        reference_ordered,
        true);

  deallog << "OK" << std::endl;
}

// A 3x3x3 grid of unit boxes and rays along the main directions.
void
test_grid()
{
  std::vector<BoundingBox<3, float>> boxes;
  for (unsigned int k = 0; k < 3; ++k)
    for (unsigned int j = 0; j < 3; ++j)
      for (unsigned int i = 0; i < 3; ++i)
        boxes.emplace_back(
          std::make_pair(Point<3, float>(i, j, k),
                         Point<3, float>(i + 1., j + 1., k + 1.)));
  ArborXWrappers::BVH<BoundingBox<3, float>> bvh(boxes);

  std::vector<ArborXWrappers::Ray<float>> rays;
  // Along z through the column i=1, j=2.
  rays.emplace_back(Point<3, float>(1.5, 2.5, -1.),
                    Tensor<1, 3, float>({0., 0., 2.}));
  // Along x, from outside the grid.
  rays.emplace_back(Point<3, float>(3.5, 1.5, 1.5),
                    Tensor<1, 3, float>({-1., 0., 0.}));
  // Pointing away from the grid.
  rays.emplace_back(Point<3, float>(3.5, 1.5, 1.5),
                    Tensor<1, 3, float>({1., 0., 0.}));

  const std::vector<std::vector<int>> reference = {{7, 16, 25},
                                                   {14, 13, 12},
                                                   {}};
  check(bvh,
        ArborXWrappers::RayOrderedIntersectPredicate<float>(rays),
        reference,
        true);

  deallog << "OK" << std::endl;
}

#  if ARBORX_VERSION >= 20100
// Starting with ArborX 2.1, double precision boxes are supported.
void
test_double()
{
  std::vector<BoundingBox<3>> boxes;
  for (unsigned int i = 0; i < 4; ++i)
    boxes.emplace_back(
      std::make_pair(Point<3>(i, 0., 0.), Point<3>(i + 1., 1., 1.)));
  ArborXWrappers::BVH<BoundingBox<3>> bvh(boxes);

  const auto rays = make_rays<double>();
  check(bvh,
        ArborXWrappers::RayIntersectPredicate<double>(rays),
        {{0, 1, 2, 3}, {}, {0, 1, 2}, {}, {1}},
        false);
  check(bvh,
        ArborXWrappers::RayOrderedIntersectPredicate<double>(rays),
        {{0, 1, 2, 3}, {}, {2, 1, 0}, {}, {1}},
        true);

  deallog << "OK" << std::endl;
}
#  else
void
test_double()
{
  deallog << "OK" << std::endl;
}
#  endif

int
main(int argc, char **argv)
{
  initlog();
  Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv);

  test_boxes();
  test_grid();
  test_double();
}

#else

int
main(int, char **)
{
  initlog();
  deallog << "OK" << std::endl;
  deallog << "OK" << std::endl;
  deallog << "OK" << std::endl;
}

#endif
