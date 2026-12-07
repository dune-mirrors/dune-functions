// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#include <config.h>

#include <cstddef>
#include <iostream>
#include <utility>

#include <dune/common/hybridutilities.hh>
#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/rangeutilities.hh>
#include <dune/common/stringutility.hh>
#include <dune/common/test/testsuite.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/grid/common/gridfactory.hh>
#include <dune/grid/common/mcmgmapper.hh>
#include <dune/grid/yaspgrid.hh>
#include <dune/grid/uggrid.hh>
#include <dune/grid/utility/structuredgridfactory.hh>
#include <dune/grid/utility/structuredgridfactory.hh>

#include <dune/functions/functionspacebases/leafprebasismappermixin.hh>


// Create a mixed 2d grid
auto createMixedGrid2d()
{
  using Grid = Dune::UGGrid<2>;
  auto factory = Dune::GridFactory<Grid>();
  for(unsigned int k : Dune::range(9))
    factory.insertVertex({0.5*(k%3), 0.5*(k/3)});
  factory.insertElement(Dune::GeometryTypes::cube(2), {0, 1, 3, 4});
  factory.insertElement(Dune::GeometryTypes::cube(2), {1, 2, 4, 5});
  factory.insertElement(Dune::GeometryTypes::simplex(2), {3, 4, 6});
  factory.insertElement(Dune::GeometryTypes::simplex(2), {4, 7, 6});
  factory.insertElement(Dune::GeometryTypes::simplex(2), {4, 5, 7});
  factory.insertElement(Dune::GeometryTypes::simplex(2), {5, 8, 7});
  return factory.createGrid();
}



template<class GridView>
Dune::TestSuite checkMapper(const GridView& gridView, Dune::MCMGLayout layout)
{
  auto test = Dune::TestSuite();

  auto mapper = Dune::Functions::Mapper<GridView>(gridView, layout);
  auto mcmgMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>(gridView, layout);

  test.check(mapper.size() == mcmgMapper.size())
    << "Mapper::size() inconsistent with MultipleCodimMultipleGeomTypeMapper";

  static constexpr std::size_t dim = GridView::dimension;

  std::string postfix = "";
  for(auto i : Dune::range(2))
  {
    for(const auto& element : elements(gridView))
    {
      if (layout(element.type(), dim))
        test.check(mapper.index(element) == mcmgMapper.index(element))
          << "Mapper::size() inconsistent with MultipleCodimMultipleGeomTypeMapper::size()" << postfix;

      auto localMapper = mapper.localMapper(element);

      const auto& re = Dune::referenceElement<double,dim>(element.type());
      for(auto codim : Dune::range(dim+1))
      {
        for(auto subEntity : Dune::range(std::size_t(re.size(codim))))
        {
          if (layout(re.type(subEntity, codim), dim))
          {
            test.check(mapper.subIndex(element, subEntity, codim) == mcmgMapper.subIndex(element, subEntity, codim))
              << "Mapper::subIndex() inconsistent with MultipleCodimMultipleGeomTypeMapper::subIndex()" << postfix;
            test.check(localMapper.subIndex(subEntity, codim) == mcmgMapper.subIndex(element, subEntity, codim))
              << "LocalMapper::subIndex() inconsistent with MultipleCodimMultipleGeomTypeMapper::subIndex()" << postfix;
          }
        }
      }
    }
    mapper.update(gridView);
    mcmgMapper.update(gridView);
    postfix = " after updating";
  }
  return test;
}


Dune::MCMGLayout lagrangeLayout(unsigned int order)
{
  return [order](Dune::GeometryType type, int dim) -> std::size_t {
    if (order==0)
      return type.dim() == dim;
    if (type.isSimplex())
      return Dune::binomial(order-1, type.dim());
    if (type.isCube())
      return Dune::power(order-1, type.dim());
    if (type.isPyramid())
      return 0;
    if (type.isPrism() and (order>1))
      return (order-1)*(order-1)*(order-2)/2;
    return 0;
  };
}





int main (int argc, char* argv[])
{
  Dune::MPIHelper::instance(argc, argv);

  auto test = Dune::TestSuite();

  auto testOnGridView = [&](const auto& gridView, std::string gridDescriptor)
  {
    constexpr std::size_t dim = std::decay_t<decltype(gridView)>::dimension;
    Dune::Hybrid::forEach(std::make_index_sequence<dim+1>{}, [&](auto k) {
      test.subTest(checkMapper(gridView, Dune::mcmgLayout(Dune::Codim<k>())));
      test.subTest(checkMapper(gridView, Dune::mcmgLayout(Dune::Dim<k>())));
    });
    for(auto order : Dune::range(5))
      test.subTest(checkMapper(gridView, lagrangeLayout(order)));
  };

  // 2d grids
  {
    {
      using Grid = Dune::UGGrid<2>;
      auto grid = createMixedGrid2d();
      grid->globalRefine(2);
      testOnGridView(grid->leafGridView(), "UGGrid<2> mixed");
    }

    {
      using Grid = Dune::UGGrid<2>;
      auto grid = Dune::StructuredGridFactory<Grid>::createSimplexGrid({0., 0.}, {1., 1.}, {1, 1});
      grid->globalRefine(2);
      testOnGridView(grid->leafGridView(), "UGGrid<2> simplices");
    }

    {
      using Grid = Dune::YaspGrid<2>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0.}, {1., 1.}, {1, 1});
      grid->globalRefine(2);
      testOnGridView(grid->leafGridView(), "YaspGrid<2>");
    }

    {
      using Grid = Dune::UGGrid<2>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0.}, {1., 1.}, {1, 1});
      grid->globalRefine(2);
      testOnGridView(grid->leafGridView(), "UGGrid<2> cubes");
    }

  }



  // 3d grids
  {

    {
      using Grid = Dune::UGGrid<3>;
      auto grid = Dune::StructuredGridFactory<Grid>::createSimplexGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
      grid->globalRefine(2);
      testOnGridView(grid->leafGridView(), "UGGrid<3> simplices");
    }

    {
      using Grid = Dune::YaspGrid<3>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
      grid->globalRefine(2);
      testOnGridView(grid->leafGridView(), "YaspGrid<3>");
    }

    {
      using Grid = Dune::UGGrid<3>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
      grid->globalRefine(2);
      testOnGridView(grid->leafGridView(), "UGGrid<3> cubes");
    }

  }

  return test.exit();
}
