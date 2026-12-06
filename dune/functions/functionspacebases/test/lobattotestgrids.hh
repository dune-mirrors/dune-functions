// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#ifndef DUNE_FUNCTIONS_FUNCTIONSPACEBASES_TEST_LOBATTOTESTGRIDS_HH
#define DUNE_FUNCTIONS_FUNCTIONSPACEBASES_TEST_LOBATTOTESTGRIDS_HH

#include <algorithm>
#include <array>
#include <bit>
#include <memory>
#include <numeric>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>
#include <dune/common/math.hh>

#include <dune/geometry/type.hh>

#include <dune/grid/common/gridfactory.hh>

namespace Dune::Functions::Test {

// The elements of a cell of the structured grid in createShuffledGrid
enum class CellKind { cube, simplex, prism, none };

// Create a structured grid of the unit cube with n^dim cells. Each cell is a cube element,
// split into simplices (Kuhn triangulation), split into two prisms along the diagonal of
// its (x_0,x_1)-faces (3d only), or left out, depending on `cellKind(cell)`, which returns
// a CellKind or a bool (true for simplices, false for cubes). The prisms use the same
// diagonal as the Kuhn triangulation on the faces x_2 = const, so they fit to simplex cells
// above and below them and to cube or prism cells beside them.
// To obtain non-trivial orientations of edges and faces, the vertices are inserted in random
// order and the vertex lists of the elements are transformed by random orientation-preserving
// symmetries of the reference element.
template<class Grid, class CellKindFunction>
std::unique_ptr<Grid> createShuffledGrid (int n, CellKindFunction&& cellKindFunction, unsigned int seed = 42)
{
  constexpr int dim = Grid::dimension;
  std::mt19937 rng(seed);

  auto cellKind = [&](const std::array<int,dim>& cell) {
    if constexpr(std::is_same_v<std::decay_t<decltype(cellKindFunction(cell))>, bool>)
      return cellKindFunction(cell) ? CellKind::simplex : CellKind::cube;
    else
      return cellKindFunction(cell);
  };

  // lattice vertices
  const int nv = Dune::power(n+1, dim);
  std::vector<FieldVector<double,dim>> positions(nv);
  for (int v = 0; v < nv; ++v)
    for (int d = 0, r = v; d < dim; ++d, r /= (n+1))
      positions[v][d] = double(r % (n+1)) / n;

  auto latticeIndex = [&](std::array<int,dim> c) {
    int v = 0;
    for (int d = dim-1; d >= 0; --d)
      v = v*(n+1) + c[d];
    return (unsigned int)(v);
  };

  // orientation of a simplex given by its lattice vertices
  auto simplexOrientation = [&](const std::vector<unsigned int>& vertices) {
    FieldMatrix<double,dim,dim> J;
    for (int j = 0; j < dim; ++j)
      for (int d = 0; d < dim; ++d)
        J[j][d] = positions[vertices[j+1]][d] - positions[vertices[0]][d];
    return J.determinant();
  };

  // all orientation-preserving symmetries of the reference cube as maps of corner indices
  std::vector<std::vector<int>> cubeSymmetries;
  {
    std::array<int,dim> perm;
    std::iota(perm.begin(), perm.end(), 0);
    do {
      int inversions = 0;
      for (int i = 0; i < dim; ++i)
        for (int j = i+1; j < dim; ++j)
          inversions += perm[i] > perm[j];
      for (int flips = 0; flips < (1 << dim); ++flips) {
        if ((inversions + std::popcount((unsigned int)flips)) % 2 != 0)
          continue;
        std::vector<int> map(1 << dim);
        for (int k = 0; k < (1 << dim); ++k) {
          int image = 0;
          for (int d = 0; d < dim; ++d)
            image |= ((((k >> perm[d]) & 1) ^ ((flips >> d) & 1)) << d);
          map[k] = image;
        }
        cubeSymmetries.push_back(map);
      }
    } while (std::next_permutation(perm.begin(), perm.end()));
  }

  // orientation-preserving symmetries of the reference prism: cyclic rotations of the
  // triangle, optionally combined with the exchange of the levels and a reflection of
  // the triangle
  const std::vector<std::array<int,6>> prismSymmetries = {
    {0,1,2,3,4,5}, {1,2,0,4,5,3}, {2,0,1,5,3,4},
    {3,5,4,0,2,1}, {4,3,5,1,0,2}, {5,4,3,2,1,0}
  };

  // elements as lattice vertices
  std::vector<std::pair<GeometryType,std::vector<unsigned int>>> elements;
  std::array<int,dim> cell{};
  for (int cellIndex = 0; cellIndex < Dune::power(n, dim); ++cellIndex) {
    for (int d = 0, r = cellIndex; d < dim; ++d, r /= n)
      cell[d] = r % n;

    auto corner = [&](int k) {
      std::array<int,dim> c = cell;
      for (int d = 0; d < dim; ++d)
        c[d] += (k >> d) & 1;
      return latticeIndex(c);
    };

    const CellKind kind = cellKind(cell);
    if (kind == CellKind::simplex) {
      // Kuhn triangulation of the cell
      std::array<int,dim> perm;
      std::iota(perm.begin(), perm.end(), 0);
      do {
        std::vector<unsigned int> vertices{corner(0)};
        int k = 0;
        for (int j = 0; j < dim; ++j) {
          k |= (1 << perm[j]);
          vertices.push_back(corner(k));
        }
        if (simplexOrientation(vertices) < 0)
          std::swap(vertices[0], vertices[1]);
        // random even permutation of the vertices
        std::shuffle(vertices.begin(), vertices.end(), rng);
        if (simplexOrientation(vertices) < 0)
          std::swap(vertices[0], vertices[1]);
        elements.emplace_back(GeometryTypes::simplex(dim), vertices);
      } while (std::next_permutation(perm.begin(), perm.end()));
    }
    else if (kind == CellKind::cube) {
      const auto& symmetry = cubeSymmetries[rng() % cubeSymmetries.size()];
      std::vector<unsigned int> vertices(1 << dim);
      for (int k = 0; k < (1 << dim); ++k)
        vertices[k] = corner(symmetry[k]);
      elements.emplace_back(GeometryTypes::cube(dim), vertices);
    }
    else if (kind == CellKind::prism) {
      if constexpr(dim == 3) {
        // the triangles (0,1,3) and (0,3,2) of the corners of the face x_2 = 0, both
        // counterclockwise, extruded in x_2
        for (const auto& triangle : {std::array<int,3>{0,1,3}, std::array<int,3>{0,3,2}}) {
          std::array<unsigned int,6> prism;
          for (int k = 0; k < 3; ++k) {
            prism[k] = corner(triangle[k]);
            prism[k+3] = corner(triangle[k] + 4);
          }
          const auto& symmetry = prismSymmetries[rng() % prismSymmetries.size()];
          std::vector<unsigned int> vertices(6);
          for (int k = 0; k < 6; ++k)
            vertices[k] = prism[symmetry[k]];
          elements.emplace_back(GeometryTypes::prism, vertices);
        }
      }
      else
        DUNE_THROW(Dune::NotImplemented, "Prism cells in dimension " << dim);
    }
  }

  // insert the used lattice vertices in random order
  std::vector<bool> used(nv, false);
  for (const auto& [type, vertices] : elements)
    for (auto v : vertices)
      used[v] = true;
  std::vector<unsigned int> insertionOrder;
  for (int v = 0; v < nv; ++v)
    if (used[v])
      insertionOrder.push_back(v);
  std::shuffle(insertionOrder.begin(), insertionOrder.end(), rng);

  GridFactory<Grid> factory;
  std::vector<unsigned int> vertexAt(nv);
  for (std::size_t k = 0; k < insertionOrder.size(); ++k) {
    vertexAt[insertionOrder[k]] = k;
    factory.insertVertex(positions[insertionOrder[k]]);
  }
  for (auto& [type, vertices] : elements) {
    for (auto& v : vertices)
      v = vertexAt[v];
    factory.insertElement(type, vertices);
  }

  return factory.createGrid();
}

} // end namespace Dune::Functions::Test

#endif // DUNE_FUNCTIONS_FUNCTIONSPACEBASES_TEST_LOBATTOTESTGRIDS_HH
