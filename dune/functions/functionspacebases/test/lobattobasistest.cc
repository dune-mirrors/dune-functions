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
#include <dune/functions/functionspacebases/test/lobattotestgrids.hh>
#include <dune/functions/gridfunctions/discreteglobalbasisfunction.hh>

using namespace Dune;
using namespace Dune::Functions;
using namespace Dune::Functions::Test;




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
