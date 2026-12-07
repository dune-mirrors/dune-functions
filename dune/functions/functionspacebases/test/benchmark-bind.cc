// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#include <config.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <ratio>
#include <vector>
#include <string>
#include <utility>

#include <dune/common/hybridutilities.hh>
#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/stringutility.hh>

#include <dune/grid/yaspgrid.hh>
#include <dune/grid/uggrid.hh>
#include <dune/grid/utility/structuredgridfactory.hh>

// #include <dune/alugrid/grid.hh>

#include <dune/functions/functionspacebases/brezzidouglasmarinibasis.hh>
#include <dune/functions/functionspacebases/lagrangebasis.hh>
#include <dune/functions/functionspacebases/nedelecbasis.hh>
#include <dune/functions/functionspacebases/raviartthomasbasis.hh>



class Benchmark
{
  using Clock = std::chrono::steady_clock;
  using TimePoint = std::chrono::time_point<Clock>;

public:

  using Duration = std::chrono::duration<double, std::nano>;

  Benchmark(std::size_t windowSize=1000)
    : windowSize_(windowSize)
    , values_(windowSize)
  {}

  void start()
  {
    begin_ = std::chrono::steady_clock::now();
  }

  void stop(std::size_t count=1)
  {
    auto end = std::chrono::steady_clock::now();
    auto elapsed = Duration(end - begin_)/count;
    auto oldPos = pos_;
    pos_ = (pos_ + 1) % windowSize_;
    if (n_>0)
      values_[pos_] = Duration(std::min(values_[oldPos].count(), elapsed.count()));
    else
      values_[pos_] = elapsed;
    ++n_;
  }

  Duration value() const
  {
    return values_[pos_];
  }

  bool saturated() const
  {
    if (n_<2*windowSize_)
      return false;
    return values_[pos_].count() == values_[(pos_ + 1) % windowSize_].count();
  }

  bool saturated(double tol) const
  {
    if (n_<2*windowSize_)
      return false;
    return std::fabs(values_[pos_].count() - values_[(pos_ + 1) % windowSize_].count())/values_[pos_].count() < tol;
  }

private:

  std::size_t windowSize_;
  std::vector<Duration> values_;
  std::size_t pos_ = 0;
  TimePoint begin_;
  std::size_t n_ = 0;
};



template<class Basis>
double benchmarkBind(const Basis& basis)
{
  auto benchmark = Benchmark(100000);
  auto localView = basis.localView();
  while(true)
  {
    for(const auto& element : elements(basis.gridView()))
    {
      benchmark.start();
      localView.bind(element);
      benchmark.stop();
      if (benchmark.saturated())
        return benchmark.value().count();
    }
  }
  return benchmark.value().count();
}



template<class Duration=std::chrono::duration<double>>
auto makeLogger(std::ostream& stream, std::string format)
{
  auto startTimeStamp = std::chrono::high_resolution_clock::now();
  auto lastTimeStamp = std::chrono::high_resolution_clock::now();
  return [&, format, startTimeStamp, lastTimeStamp] (auto&& s) mutable {
    using namespace std::chrono;
    auto newTimeStamp = high_resolution_clock::now();
    stream
      << Dune::formatString( format,
        duration_cast<Duration>(newTimeStamp - startTimeStamp),
        duration_cast<Duration>(newTimeStamp - lastTimeStamp))
      << s << std::endl;
    lastTimeStamp = newTimeStamp;
  };
}

int main (int argc, char* argv[])
{
  Dune::MPIHelper::instance(argc, argv);

  auto log = makeLogger(std::cout, "[% 8.3f] [% 8.3f] ");

  auto logBenchmark = [&](const auto& gridView, std::string gridDesc, auto basisFactory, std::string basisDesc) {
    using namespace Dune::Functions::BasisFactory;
    auto basis = makeBasis(gridView, basisFactory);
    auto result = benchmarkBind(basis);
    log(Dune::formatString("%-35s : %d", (gridDesc+" "+basisDesc).c_str(), int(result)));
  };

  // 2d grids
  {
    auto benchmarkOnGridView = [&](const auto& gridView, std::string gridDescriptor)
    {
      using namespace Dune::Functions::BasisFactory;
      Dune::Hybrid::forEach(std::index_sequence<1,2,3,4,5>{}, [&](auto order) {
        logBenchmark(gridView, gridDescriptor, lagrange<order>(), Dune::formatString("lagrange<%d>", int(order)));
        logBenchmark(gridView, gridDescriptor, lagrange(order), Dune::formatString("lagrange(%d)", int(order)));
      });
      logBenchmark(gridView, gridDescriptor, raviartThomas<0>(),  "rt<0>");
      logBenchmark(gridView, gridDescriptor, raviartThomas<1>(),  "rt<1>");
      logBenchmark(gridView, gridDescriptor, nedelec<1,1>(),      "nedelec<1,1>");
      logBenchmark(gridView, gridDescriptor, brezziDouglasMarini<1>(), "bdm<1>");
      logBenchmark(gridView, gridDescriptor, brezziDouglasMarini<2>(), "bdm<2>");
    };

    {
      using Grid = Dune::UGGrid<2>;
      auto grid = Dune::StructuredGridFactory<Grid>::createSimplexGrid({0., 0.}, {1., 1.}, {1, 1});
      grid->globalRefine(9);
      benchmarkOnGridView(grid->leafGridView(), "UGGrid<2> simplices");
    }

//     {
//       using Grid = Dune::ALUGrid<2, 2, Dune::simplex, Dune::nonconforming>;
//       auto grid = Dune::StructuredGridFactory<Grid>::createSimplexGrid({0., 0.}, {1., 1.}, {1, 1});
//       grid->globalRefine(9);
//       benchmarkOnGridView(grid->leafGridView(), "ALUGrid<2,2> simplices");
//     }

    {
      using Grid = Dune::YaspGrid<2>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0.}, {1., 1.}, {1, 1});
      grid->globalRefine(9);
      benchmarkOnGridView(grid->leafGridView(), "YaspGrid<2>");
    }

    {
      using Grid = Dune::UGGrid<2>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0.}, {1., 1.}, {1, 1});
      grid->globalRefine(9);
      benchmarkOnGridView(grid->leafGridView(), "UGGrid<2> cubes");
    }

//     {
//       using Grid = Dune::ALUGrid<2, 2, Dune::cube, Dune::nonconforming>;
//       auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0.}, {1., 1.}, {1, 1});
//       grid->globalRefine(9);
//       benchmarkOnGridView(grid->leafGridView(), "ALUGrid<2,2> cubes");
//     }

  }



  // 3d grids
  {

    auto benchmarkOnGridView = [&](const auto& gridView, std::string gridDescriptor)
    {
      using namespace Dune::Functions::BasisFactory;
      Dune::Hybrid::forEach(std::index_sequence<1,2,3,4,5>{}, [&](auto order) {
        logBenchmark(gridView, gridDescriptor, lagrange<order>(), Dune::formatString("lagrange<%d>", int(order)));
        logBenchmark(gridView, gridDescriptor, lagrange(order), Dune::formatString("lagrange(%d)", int(order)));
      });
      logBenchmark(gridView, gridDescriptor, raviartThomas<0>(),  "rt<0>");
      logBenchmark(gridView, gridDescriptor, nedelec<1,1>(),      "nedelec<1,1>");
    };

    {
      using Grid = Dune::UGGrid<3>;
      auto grid = Dune::StructuredGridFactory<Grid>::createSimplexGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
      grid->globalRefine(6);
      benchmarkOnGridView(grid->leafGridView(), "UGGrid<3> simplices");
    }

//     {
//       using Grid = Dune::ALUGrid<3, 3, Dune::simplex, Dune::nonconforming>;
//       auto grid = Dune::StructuredGridFactory<Grid>::createSimplexGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
//       grid->globalRefine(6);
//       benchmarkOnGridView(grid->leafGridView(), "ALUGrid<3,3> simplices");
//     }

    {
      using Grid = Dune::YaspGrid<3>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
      grid->globalRefine(6);
      benchmarkOnGridView(grid->leafGridView(), "YaspGrid<3>");
    }

    {
      using Grid = Dune::UGGrid<3>;
      auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
      grid->globalRefine(6);
      benchmarkOnGridView(grid->leafGridView(), "UGGrid<3> cubes");
    }

//     {
//       using Grid = Dune::ALUGrid<3, 3, Dune::cube, Dune::nonconforming>;
//       auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid({0., 0., 0.}, {1., 1., 1.}, {1, 1, 1});
//       grid->globalRefine(6);
//       benchmarkOnGridView(grid->leafGridView(), "ALUGrid<3,3> cubes");
//     }

  }

  return 0;
}
