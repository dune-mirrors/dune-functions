// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#include <config.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <memory>
#include <numeric>
#include <random>
#include <vector>

#include <dune/common/fvector.hh>
#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/test/testsuite.hh>

#include <dune/geometry/quadraturerules.hh>

#include <dune/grid/common/gridfactory.hh>
#include <dune/grid/common/mcmgmapper.hh>
#include <dune/grid/uggrid.hh>

#include <dune/functions/functionspacebases/interpolate.hh>
#include <dune/functions/functionspacebases/lobattobasis.hh>
#include <dune/functions/functionspacebases/test/basistest.hh>
#include <dune/functions/gridfunctions/discreteglobalbasisfunction.hh>

using namespace Dune;
using namespace Dune::Functions;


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


// Check that the interpolation of a polynomial of order p is exact
template<class Basis, class F>
void checkPolynomialInterpolation (TestSuite& testSuite, const Basis& basis, F f, std::string name)
{
  TestSuite t(name);
  std::vector<double> coefficients;
  interpolate(basis, coefficients, f);

  auto fh = makeDiscreteGlobalBasisFunction<double>(basis, coefficients);
  auto localFh = localFunction(fh);
  double maxError = 0;
  for (const auto& e : elements(basis.gridView())) {
    localFh.bind(e);
    const auto geometry = e.geometry();
    for (const auto& qp : QuadratureRules<double,Basis::GridView::dimension>::rule(e.type(), 4))
      maxError = std::max(maxError, std::abs(localFh(qp.position()) - f(geometry.global(qp.position()))));
  }
  t.check(maxError < 1e-8) << "interpolation error " << maxError;
  testSuite.subTest(t);
}


template<class GridView>
void testUniformOrder (TestSuite& testSuite, const GridView& gridView, unsigned int maxOrder, std::string name)
{
  constexpr int dim = GridView::dimension;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    auto basis = makeBasis(gridView, BasisFactory::lobatto(p));
    testSuite.subTest(checkBasis(basis, EnableContinuityCheck()));

    // polynomial of total degree p
    auto f = [p](const FieldVector<double,dim>& x) {
      double s = 0.3;
      for (int d = 0; d < dim; ++d)
        s += (d+1) * x[d];
      return std::pow(s, p);
    };
    checkPolynomialInterpolation(testSuite, basis, f, name + " interpolation p=" + std::to_string(p));
  }
}


template<class GridView>
void testAdaptiveOrder (TestSuite& testSuite, const GridView& gridView, unsigned int maxOrder, std::string name)
{
  constexpr int dim = GridView::dimension;
  using Element = typename GridView::template Codim<0>::Entity;
  MultipleCodimMultipleGeomTypeMapper<GridView> elementMapper(gridView, mcmgElementLayout());

  // pseudo-random element orders that can be changed after the basis is created
  std::vector<unsigned int> elementOrders(elementMapper.size());
  for (std::size_t i = 0; i < elementOrders.size(); ++i)
    elementOrders[i] = 1 + (i*7 + 3) % maxOrder;
  auto elementOrder = [&](const Element& e) { return elementOrders[elementMapper.index(e)]; };

  // constant order: same dimension as the uniform basis
  {
    TestSuite t(name + " adaptive with constant order");
    for (unsigned int p = 1; p <= maxOrder; ++p) {
      auto uniform = makeBasis(gridView, BasisFactory::lobatto(p));
      auto adaptive = makeBasis(gridView, BasisFactory::lobatto([p](const auto&) { return p; }));
      t.check(uniform.dimension() == adaptive.dimension())
        << "dimension of adaptive basis " << adaptive.dimension() << " != " << uniform.dimension();
      testSuite.subTest(checkBasis(adaptive, EnableContinuityCheck()));
    }
    testSuite.subTest(t);
  }

  // variable order with minimum rule
  {
    auto basis = makeBasis(gridView, BasisFactory::lobatto(elementOrder));
    testSuite.subTest(checkBasis(basis, EnableContinuityCheck()));

    // the minimum rule is satisfied
    TestSuite t(name + " minimum rule");
    for (const auto& e : elements(gridView)) {
      const auto& re = referenceElement(e);
      for (int c = 1; c < dim; ++c)
        for (int i = 0; i < re.size(c); ++i)
          t.check(basis.preBasis().subEntityOrder(e, i, c) <= elementOrder(e), "minimum rule violated");
    }
    testSuite.subTest(t);

    // linear functions are reproduced
    auto f = [](const FieldVector<double,dim>& x) { return 0.5 + x[0] - 2*x[dim-1]; };
    checkPolynomialInterpolation(testSuite, basis, f, name + " adaptive interpolation");

    // p-refinement: increase the order on some elements and update the basis
    const auto oldDimension = basis.dimension();
    for (std::size_t i = 0; i < elementOrders.size(); i += 3)
      elementOrders[i] = std::min(elementOrders[i] + 1, maxOrder + 1);
    basis.update(gridView);
    TestSuite tr(name + " p-refinement");
    tr.check(basis.dimension() >= oldDimension, "dimension decreased after p-refinement");
    testSuite.subTest(tr);
    testSuite.subTest(checkBasis(basis, EnableContinuityCheck()));
  }

  // override of the sub-entity orders
  {
    auto subEntityOrder = [&](const Element& e, int i, int c) {
      return std::max(1u, elementOrder(e) - (unsigned int)(i % 2));
    };
    auto basis = makeBasis(gridView, BasisFactory::lobatto(elementOrder, subEntityOrder));
    testSuite.subTest(checkBasis(basis, EnableContinuityCheck()));
  }

  // anisotropic orders: per direction on cubes, a different vertical order on prisms,
  // and a single order on simplices
  {
    auto anisotropicOrder = [&](const Element& e) {
      std::array<unsigned int,dim> p;
      for (int k = 0; k < dim; ++k)
        p[k] = 1 + (elementMapper.index(e) + k) % maxOrder;
      if (e.type().isSimplex())
        p.fill(p[0]);
      else if (e.type().isPrism())
        std::fill(p.begin(), p.end()-1, p[0]);
      return p;
    };
    auto basis = makeBasis(gridView, BasisFactory::lobatto(anisotropicOrder));
    testSuite.subTest(checkBasis(basis, EnableContinuityCheck()));

    // linear functions are reproduced
    auto f = [](const FieldVector<double,dim>& x) { return 0.5 + x[0] - 2*x[dim-1]; };
    checkPolynomialInterpolation(testSuite, basis, f, name + " anisotropic interpolation");
  }
}


// Anisotropic orders `P[d]` per global coordinate direction `d`: the element orders are
// given per reference direction, which the shuffled grid maps to different global
// directions. Then the functions `x_0^{a_0} ... x_{dim-1}^{a_{dim-1}}` with `a_d <= P[d]` are
// reproduced on cubes, which needs the face orders per direction. Prisms (vertical in x_2)
// use `P[0] = P[1]` in the plane and `P[2]` vertically, simplices the order `simplexOrder`.
template<class GridView>
void testAnisotropicReproduction (TestSuite& testSuite, const GridView& gridView,
                                  const std::array<unsigned int,GridView::dimension>& P,
                                  unsigned int simplexOrder, std::string name)
{
  constexpr int dim = GridView::dimension;
  using Element = typename GridView::template Codim<0>::Entity;

  auto elementOrder = [&](const Element& e) {
    std::array<unsigned int,dim> p;
    if (e.type().isSimplex())
      p.fill(simplexOrder);
    else {
      // the global direction of each reference direction
      const auto& re = referenceElement(e);
      const auto J = e.geometry().jacobian(re.position(0,0));
      for (int k = 0; k < dim; ++k) {
        int d = 0;
        for (int dd = 1; dd < dim; ++dd)
          if (std::abs(J[dd][k]) > std::abs(J[d][k]))
            d = dd;
        p[k] = P[d];
      }
      if (e.type().isPrism()) {
        p.fill(P[0]);
        p[dim-1] = P[dim-1];
      }
    }
    return p;
  };
  auto basis = makeBasis(gridView, BasisFactory::lobatto(elementOrder));
  testSuite.subTest(checkBasis(basis, EnableContinuityCheck()));

  std::string orders;
  for (int d = 0; d < dim; ++d)
    orders += (d == 0 ? "(" : ",") + std::to_string(P[d]);
  orders += ")";

  // a product of polynomials of the maximal orders in each direction, and a product of
  // the maximal powers in the coordinate directions in the plane on prisms
  auto f = [&](const FieldVector<double,dim>& x) {
    double y = 1;
    for (int d = 0; d < dim; ++d)
      y *= std::pow(x[d] + 0.3*(d+1), P[d]);
    return y;
  };
  if (P[0] == P[1] && dim == 3) {
    auto g = [&](const FieldVector<double,dim>& x) {
      return std::pow(0.4 + x[0] - 0.7*x[1], P[0]) * std::pow(x[dim-1] + 0.2, P[dim-1]);
    };
    checkPolynomialInterpolation(testSuite, basis, g, name + " anisotropic reproduction " + orders + " in the plane");
  }
  else
    checkPolynomialInterpolation(testSuite, basis, f, name + " anisotropic reproduction " + orders);
}


int main (int argc, char* argv[])
{
  Dune::MPIHelper::instance(argc, argv);
  TestSuite testSuite;

  {
    auto grid = createShuffledGrid<UGGrid<2>>(3, [](auto) { return true; });
    testUniformOrder(testSuite, grid->leafGridView(), 5, "triangles");
    testAdaptiveOrder(testSuite, grid->leafGridView(), 4, "triangles");
  }
  {
    auto grid = createShuffledGrid<UGGrid<2>>(3, [](auto) { return false; });
    testUniformOrder(testSuite, grid->leafGridView(), 5, "quadrilaterals");
    testAdaptiveOrder(testSuite, grid->leafGridView(), 4, "quadrilaterals");
    testAnisotropicReproduction(testSuite, grid->leafGridView(), {2,4}, 1, "quadrilaterals");
  }
  {
    auto grid = createShuffledGrid<UGGrid<2>>(4, [](auto c) { return c[0] < 2; });
    testUniformOrder(testSuite, grid->leafGridView(), 4, "mixed 2d");
    testAdaptiveOrder(testSuite, grid->leafGridView(), 4, "mixed 2d");
  }
  {
    auto grid = createShuffledGrid<UGGrid<3>>(2, [](auto) { return true; });
    testUniformOrder(testSuite, grid->leafGridView(), 4, "tetrahedra");
    testAdaptiveOrder(testSuite, grid->leafGridView(), 4, "tetrahedra");
  }
  {
    auto grid = createShuffledGrid<UGGrid<3>>(2, [](auto) { return false; });
    testUniformOrder(testSuite, grid->leafGridView(), 4, "hexahedra");
    testAdaptiveOrder(testSuite, grid->leafGridView(), 3, "hexahedra");
    testAnisotropicReproduction(testSuite, grid->leafGridView(), {2,3,4}, 1, "hexahedra");
    testAnisotropicReproduction(testSuite, grid->leafGridView(), {4,1,2}, 1, "hexahedra");
  }
  {
    auto grid = createShuffledGrid<UGGrid<3>>(2, [](auto) { return CellKind::prism; });
    testUniformOrder(testSuite, grid->leafGridView(), 4, "prisms");
    testAdaptiveOrder(testSuite, grid->leafGridView(), 3, "prisms");
    testAnisotropicReproduction(testSuite, grid->leafGridView(), {2,2,4}, 1, "prisms");
    testAnisotropicReproduction(testSuite, grid->leafGridView(), {4,4,2}, 1, "prisms");
  }
  {
    // two layers of hexahedra (first column) and prisms, and a layer of tetrahedra above
    // the prisms: hexahedra and prisms share quadrilaterals, prisms and tetrahedra triangles
    auto grid = createShuffledGrid<UGGrid<3>>(3, [](auto c) {
      if (c[2] == 2)
        return c[0] == 0 ? CellKind::none : CellKind::simplex;
      return c[0] == 0 ? CellKind::cube : CellKind::prism;
    });
    const auto gridView = grid->leafGridView();
    TestSuite t("mixed 3d grid");
    t.check(gridView.size(GeometryTypes::hexahedron) == 6 && gridView.size(GeometryTypes::prism) == 24
            && gridView.size(GeometryTypes::tetrahedron) == 36)
      << "unexpected element numbers " << gridView.size(GeometryTypes::hexahedron) << " "
      << gridView.size(GeometryTypes::prism) << " " << gridView.size(GeometryTypes::tetrahedron);
    testSuite.subTest(t);
    testUniformOrder(testSuite, gridView, 4, "mixed 3d");
    testAdaptiveOrder(testSuite, gridView, 3, "mixed 3d");
    // tetrahedra need the total degree P_0 + P_2
    testAnisotropicReproduction(testSuite, gridView, {2,2,3}, 5, "mixed 3d");
    testAnisotropicReproduction(testSuite, gridView, {3,3,1}, 4, "mixed 3d");
  }

  return testSuite.exit();
}
