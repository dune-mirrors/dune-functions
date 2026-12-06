// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#include <config.h>

#include <algorithm>
#include <limits>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <thread>
#include <vector>

#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/test/testsuite.hh>

#include <dune/geometry/quadraturerules.hh>

#include <dune/grid/common/mcmgmapper.hh>
#include <dune/grid/uggrid.hh>

#include <dune/functions/functionspacebases/lobattobasis.hh>
#include <dune/functions/functionspacebases/test/lobattoquadraturecache.hh>
#include <dune/functions/functionspacebases/test/lobattotestgrids.hh>

using namespace Dune;
using namespace Dune::Functions;
using namespace Dune::Functions::Test;
using namespace Dune::Functions::Experimental;

// Maximal difference between the cached tables and the direct evaluation of the
// shape functions of `fe` at the points of `rule`
template<class Cache, class FE, class Rule>
double cacheError (Cache& cache, const FE& fe, const Rule& rule)
{
  constexpr int dim = Rule::d;
  const auto& values = cache.values(fe, rule);
  const auto& jacobians = cache.jacobians(fe, rule);
  if (values.points() != rule.size() || values.functions() != fe.size()
      || jacobians.points() != rule.size() || jacobians.functions() != fe.size())
    return std::numeric_limits<double>::infinity();

  double error = 0;
  std::vector<FieldVector<double,1>> directValues;
  std::vector<FieldMatrix<double,1,dim>> directJacobians;
  for (std::size_t q = 0; q < rule.size(); ++q) {
    fe.localBasis().evaluateFunction(rule[q].position(), directValues);
    fe.localBasis().evaluateJacobian(rule[q].position(), directJacobians);
    for (std::size_t i = 0; i < fe.size(); ++i) {
      error = std::max(error, std::abs(values[q][i][0] - directValues[i][0]));
      for (int k = 0; k < dim; ++k)
        error = std::max(error, std::abs(jacobians[q][i][0][k] - directJacobians[i][0][k]));
    }
  }
  return error;
}

// The rule used for an element: exact for products of two shape functions
template<class FE, class Element>
const auto& ruleFor (const FE& fe, const Element& e)
{
  constexpr int dim = Element::mydimension;
  return QuadratureRules<double,dim>::rule(e.type(), 2*fe.localBasis().order());
}

// Compare the cached tables with the direct evaluation on all elements, twice: the second
// pass must find all element tables in the cache
template<class Basis>
void testCache (TestSuite& testSuite, const Basis& basis, std::string name)
{
  constexpr int dim = Basis::GridView::dimension;
  TestSuite t(name);
  LobattoQuadratureCache<double,double,dim> cache;
  auto localView = basis.localView();

  double error = 0;
  std::size_t elements = 0, entityTables = 0;
  for (const auto& e : Dune::elements(basis.gridView())) {
    localView.bind(e);
    const auto& fe = localView.tree().finiteElement();
    error = std::max(error, cacheError(cache, fe, ruleFor(fe, e)));
    ++elements;
  }
  t.check(error <= 1e-12) << "cached tables differ from direct evaluation by " << error;

  const auto misses = cache.misses();
  for (const auto& e : Dune::elements(basis.gridView())) {
    localView.bind(e);
    const auto& fe = localView.tree().finiteElement();
    cache.values(fe, ruleFor(fe, e));
    cache.jacobians(fe, ruleFor(fe, e));
  }
  t.check(cache.misses() == misses) << "second pass assembled " << cache.misses() - misses << " element tables";
  t.check(cache.size() == misses) << "stored " << cache.size() << " of " << misses << " element tables";

  std::cout << name << ": " << elements << " elements, " << misses/2 << " element variants, "
            << cache.blockStore()->size()/2 << " sub-entity tables" << std::endl;
  testSuite.subTest(t);
}

// Threads with their own caches and a shared block store compute the same tables
template<class Basis>
void testConcurrentCaches (TestSuite& testSuite, const Basis& basis, std::string name)
{
  constexpr int dim = Basis::GridView::dimension;
  using Cache = LobattoQuadratureCache<double,double,dim>;
  TestSuite t(name + " concurrent");
  auto store = std::make_shared<typename Cache::BlockStore>();

  constexpr int nThreads = 4;
  std::vector<double> errors(nThreads, 0.0);
  std::vector<std::thread> threads;
  for (int k = 0; k < nThreads; ++k)
    threads.emplace_back([&, k] {
      Cache cache(store);
      auto localView = basis.localView();
      for (const auto& e : Dune::elements(basis.gridView())) {
        localView.bind(e);
        const auto& fe = localView.tree().finiteElement();
        errors[k] = std::max(errors[k], cacheError(cache, fe, ruleFor(fe, e)));
      }
    });
  for (auto& thread : threads)
    thread.join();

  for (int k = 0; k < nThreads; ++k)
    t.check(errors[k] <= 1e-12) << "thread " << k << ": error " << errors[k];
  testSuite.subTest(t);
}

// Element tables beyond the maximal number are assembled into a scratch table
template<class Basis>
void testScratchTables (TestSuite& testSuite, const Basis& basis, std::string name)
{
  constexpr int dim = Basis::GridView::dimension;
  TestSuite t(name + " scratch");
  LobattoQuadratureCache<double,double,dim> cache(
    std::make_shared<typename LobattoQuadratureCache<double,double,dim>::BlockStore>(), 1);
  auto localView = basis.localView();
  double error = 0;
  for (const auto& e : Dune::elements(basis.gridView())) {
    localView.bind(e);
    const auto& fe = localView.tree().finiteElement();
    error = std::max(error, cacheError(cache, fe, ruleFor(fe, e)));
  }
  t.check(error <= 1e-12) << "error " << error;
  t.check(cache.size() <= 2) << "stored " << cache.size() << " element tables";
  testSuite.subTest(t);
}

template<class GridView>
void testGrid (TestSuite& testSuite, const GridView& gridView, unsigned int maxOrder, std::string name)
{
  using Element = typename GridView::template Codim<0>::Entity;
  for (unsigned int p = 1; p <= maxOrder; ++p)
    testCache(testSuite, makeBasis(gridView, BasisFactory::lobatto(p)), name + " p=" + std::to_string(p));

  MultipleCodimMultipleGeomTypeMapper<GridView> elementMapper(gridView, mcmgElementLayout());
  auto elementOrder = [&](const Element& e) { return 1 + (elementMapper.index(e)*7 + 3) % maxOrder; };
  auto adaptive = makeBasis(gridView, BasisFactory::lobatto(elementOrder));
  testCache(testSuite, adaptive, name + " adaptive");
  testConcurrentCaches(testSuite, adaptive, name + " adaptive");
  testScratchTables(testSuite, adaptive, name + " adaptive");
}

int main (int argc, char** argv)
{
  MPIHelper::instance(argc, argv);
  TestSuite testSuite;

  {
    auto grid = createShuffledGrid<UGGrid<2>>(3, [](auto) { return true; });
    testGrid(testSuite, grid->leafGridView(), 5, "triangles");
  }
  {
    auto grid = createShuffledGrid<UGGrid<2>>(3, [](auto) { return false; });
    testGrid(testSuite, grid->leafGridView(), 5, "quadrilaterals");
  }
  {
    auto grid = createShuffledGrid<UGGrid<3>>(2, [](auto) { return true; });
    testGrid(testSuite, grid->leafGridView(), 4, "tetrahedra");
  }
  {
    auto grid = createShuffledGrid<UGGrid<3>>(2, [](auto) { return false; });
    testGrid(testSuite, grid->leafGridView(), 4, "hexahedra");
  }
  {
    auto grid = createShuffledGrid<UGGrid<3>>(2, [](auto) { return CellKind::prism; });
    testGrid(testSuite, grid->leafGridView(), 4, "prisms");
  }
  {
    auto grid = createShuffledGrid<UGGrid<3>>(3, [](auto c) {
      if (c[2] == 2)
        return c[0] == 0 ? CellKind::none : CellKind::simplex;
      return c[0] == 0 ? CellKind::cube : CellKind::prism;
    });
    testGrid(testSuite, grid->leafGridView(), 3, "mixed 3d");
  }

  return testSuite.exit();
}
