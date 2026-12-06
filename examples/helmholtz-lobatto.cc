// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

// Solve the positive Helmholtz equation  -Δu + κu = f  with hierarchical Lobatto
// elements of order p on a mixed grid of triangles and quadrilaterals.
//
// The element matrices need the values and the gradients of the shape functions at the
// quadrature points. The Lobatto shape functions depend on the orientation of the edges,
// so they differ from element to element. The example assembles the system twice:
//
//  - with a direct evaluation of the shape functions at every quadrature point, and
//  - with the experimental quadrature cache (LobattoQuadratureCache), which keeps the
//    tables of the shape functions per orientation variant and per edge.
//
// Usage: helmholtz-lobatto [order p (default 4)] [refinement levels (default 5)]

#include <config.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

#include <dune/common/rangeutilities.hh>
#include <dune/common/timer.hh>

#include <dune/geometry/quadraturerules.hh>

#include <dune/grid/uggrid.hh>
#include <dune/grid/io/file/vtk/subsamplingvtkwriter.hh>

#include <dune/istl/matrix.hh>
#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/matrixindexset.hh>
#include <dune/istl/preconditioners.hh>
#include <dune/istl/solvers.hh>

#include <dune/functions/functionspacebases/interpolate.hh>
#include <dune/functions/functionspacebases/lobattobasis.hh>
#include <dune/functions/functionspacebases/boundarydofs.hh>
#include <dune/functions/gridfunctions/discreteglobalbasisfunction.hh>
#include <dune/functions/gridfunctions/gridviewfunction.hh>

// Experimental, not installed: see the proposal "Transformed Local Finite Elements", step F4
#include <dune/functions/functionspacebases/test/lobattoquadraturecache.hh>

using namespace Dune;
using Functions::Experimental::LobattoQuadratureCache;
using Functions::Experimental::LobattoQuadratureTable;

//! [directEvaluation]
// Evaluation of the shape functions at the quadrature points without caching. It returns
// the same tables as LobattoQuadratureCache, so that the assembler can use both.
template <class D, class R, int dim>
class DirectEvaluation
{
public:
  using Range = FieldVector<R,1>;
  using Jacobian = FieldMatrix<R,1,dim>;

  template <class FE>
  const LobattoQuadratureTable<Range>& values (const FE& fe, const QuadratureRule<D,dim>& quad)
  {
    values_ = LobattoQuadratureTable<Range>(quad.size(), fe.size());
    for (size_t pt=0; pt < quad.size(); pt++) {
      fe.localBasis().evaluateFunction(quad[pt].position(), valueBuffer_);
      std::copy(valueBuffer_.begin(), valueBuffer_.end(), values_.row(pt).begin());
    }
    return values_;
  }

  template <class FE>
  const LobattoQuadratureTable<Jacobian>& jacobians (const FE& fe, const QuadratureRule<D,dim>& quad)
  {
    jacobians_ = LobattoQuadratureTable<Jacobian>(quad.size(), fe.size());
    for (size_t pt=0; pt < quad.size(); pt++) {
      fe.localBasis().evaluateJacobian(quad[pt].position(), jacobianBuffer_);
      std::copy(jacobianBuffer_.begin(), jacobianBuffer_.end(), jacobians_.row(pt).begin());
    }
    return jacobians_;
  }

private:
  std::vector<Range> valueBuffer_;
  std::vector<Jacobian> jacobianBuffer_;
  LobattoQuadratureTable<Range> values_;
  LobattoQuadratureTable<Jacobian> jacobians_;
};
//! [directEvaluation]

//! [getLocalMatrix]
// Compute the element matrix of -Δu + κu and the element load vector of f
template <class LocalView, class ShapeFunctions, class LocalVolumeTerm>
void getLocalSystem(const LocalView& localView,
                    ShapeFunctions& shapeFunctions,
                    double kappa,
                    LocalVolumeTerm&& localVolumeTerm,
                    Matrix<double>& elementMatrix,
                    BlockVector<double>& localRhs)
{
  // Get the grid element from the local FE basis view
  const auto& element = localView.element();
  const int dim = std::decay_t<decltype(element)>::dimension;
  auto geometry = element.geometry();

  // Get set of shape functions for this element
  const auto& localFiniteElement = localView.tree().finiteElement();
  const size_t n = localFiniteElement.size();

  // Set all matrix and vector entries to zero
  elementMatrix.setSize(n,n);
  elementMatrix = 0;
  localRhs.resize(n);
  localRhs = 0;

  // One quadrature rule for the stiffness and the mass term and the load vector,
  // so that the shape functions are evaluated once per point
  int order = 2*localFiniteElement.localBasis().order();
  const QuadratureRule<double, dim>& quad = QuadratureRules<double, dim>::rule(element.type(), order);

  // The values and the gradients of the shape functions on the reference element,
  // at all quadrature points
  const auto& values = shapeFunctions.values(localFiniteElement, quad);
  const auto& referenceJacobians = shapeFunctions.jacobians(localFiniteElement, quad);

  // Loop over all quadrature points
  std::vector<FieldMatrix<double,1,dim> > jacobians(n);
  for (size_t pt=0; pt < quad.size(); pt++) {

    // Position of the current quadrature point in the reference element
    const FieldVector<double,dim>& quadPos = quad[pt].position();

    // The inverse Jacobian of the map from the reference element to the element
    const auto& jacobianInverse = geometry.jacobianInverse(quadPos);

    // The weight times the multiplicative factor in the integral transformation formula
    const double factor = quad[pt].weight() * geometry.integrationElement(quadPos);

    // Compute the shape function gradients on the real element
    for (size_t i=0; i<n; i++)
      jacobians[i] = referenceJacobians[pt][i] * jacobianInverse;

    // Compute the actual matrix entries
    for (size_t i=0; i<n; i++)
      for (size_t j=0; j<n; j++ )
        elementMatrix[i][j] += ((jacobians[i] * transpose(jacobians[j]))[0][0]
                                + kappa * values[pt][i][0] * values[pt][j][0]) * factor;

    // ... and the load vector
    const double functionValue = localVolumeTerm(quadPos);
    for (size_t i=0; i<n; i++)
      localRhs[i] += values[pt][i][0] * functionValue * factor;
  }
}
//! [getLocalMatrix]

//! [getOccupationPattern]
// Get the occupation pattern of the stiffness matrix
template <class FEBasis>
void getOccupationPattern(const FEBasis& feBasis, MatrixIndexSet& nb)
{
  nb.resize(feBasis.size(), feBasis.size());

  // A view on the FE basis on a single element
  auto localView = feBasis.localView();

  // Loop over all leaf elements
  for(const auto& e : elements(feBasis.gridView()))
  {
    // Bind the local FE basis view to the current element
    localView.bind(e);

    // There is a matrix entry a_ij if the i-th and j-th shape functions share an element
    for (size_t i=0; i<localView.tree().size(); i++)
      for (size_t j=0; j<localView.tree().size(); j++)
        nb.add(localView.index(i), localView.index(j));
  }
}
//! [getOccupationPattern]

//! [assembleHelmholtzMatrix]
/** \brief Assemble the matrix of -Δu + κu and the load vector on the given grid view */
template <class FEBasis, class ShapeFunctions, class VolumeTerm>
void assembleHelmholtzMatrix(const FEBasis& feBasis,
                             ShapeFunctions& shapeFunctions,
                             double kappa,
                             BCRSMatrix<double>& matrix,
                             BlockVector<double>& rhs,
                             VolumeTerm&& volumeTerm)
{
  auto gridView = feBasis.gridView();
  auto localVolumeTerm = localFunction(Functions::makeGridViewFunction(volumeTerm, gridView));

  MatrixIndexSet occupationPattern;
  getOccupationPattern(feBasis, occupationPattern);
  occupationPattern.exportIdx(matrix);
  rhs.resize(feBasis.size());

  // Set all entries to zero
  matrix = 0;
  rhs = 0;

  // A view on the FE basis on a single element
  auto localView = feBasis.localView();

  Matrix<double> elementMatrix;
  BlockVector<double> localRhs;

  // A loop over all elements of the grid
  for(const auto& e : elements(gridView))
  {
    // Bind the local FE basis view and the volume term to the current element
    localView.bind(e);
    localVolumeTerm.bind(e);

    getLocalSystem(localView, shapeFunctions, kappa, localVolumeTerm, elementMatrix, localRhs);

    // Add the element matrix and the load vector to the global ones
    for (size_t i=0; i<elementMatrix.N(); i++) {
      auto row = localView.index(i);
      for (size_t j=0; j<elementMatrix.M(); j++ )
        matrix[row][localView.index(j)] += elementMatrix[i][j];
      rhs[row] += localRhs[i];
    }
  }
}
//! [assembleHelmholtzMatrix]

//! [createMixedGrid]
auto createMixedGrid()
{
  using Grid = Dune::UGGrid<2>;
  Dune::GridFactory<Grid> factory;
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
//! [createMixedGrid]

int main (int argc, char *argv[]) try
{
  // Set up MPI, if available
  MPIHelper::instance(argc, argv);

  const unsigned int order = argc > 1 ? std::atoi(argv[1]) : 4;
  const int refinements = argc > 2 ? std::atoi(argv[2]) : 5;

  ///////////////////////////////////
  //   Generate the grid
  ///////////////////////////////////

  auto grid = createMixedGrid();
  grid->globalRefine(refinements);

  auto gridView = grid->leafGridView();
  using GridView = decltype(gridView);
  constexpr int dim = GridView::dimension;

  /////////////////////////////////////////////////////////
  //   Choose a finite element space
  /////////////////////////////////////////////////////////

  //! [makeBasis]
  using namespace Functions::BasisFactory;
  auto feBasis = makeBasis(gridView, lobatto(order));
  //! [makeBasis]

  std::cout << "Lobatto order " << order << ", " << gridView.size(0) << " elements, "
            << feBasis.dimension() << " DOFs" << std::endl;

  /////////////////////////////////////////////////////////
  //  Assemble the system, without and with the cache
  /////////////////////////////////////////////////////////

  using VectorType = BlockVector<double>;
  using MatrixType = BCRSMatrix<double>;

  const double kappa = 1.0;
  auto rightHandSide = [] (const auto& x) { return 10;};

  //! [assemble]
  VectorType rhs;
  MatrixType helmholtzMatrix;
  {
    DirectEvaluation<double,double,dim> direct;
    Dune::Timer timer;
    assembleHelmholtzMatrix(feBasis, direct, kappa, helmholtzMatrix, rhs, rightHandSide);
    std::cout << "Assembly with direct evaluation took    " << timer.elapsed() << "s" << std::endl;
  }

  VectorType cachedRhs;
  MatrixType cachedMatrix;
  {
    LobattoQuadratureCache<double,double,dim> cache;
    for (const char* pass : {"cold", "warm"}) {
      Dune::Timer timer;
      assembleHelmholtzMatrix(feBasis, cache, kappa, cachedMatrix, cachedRhs, rightHandSide);
      std::cout << "Assembly with the cache (" << pass << ") took " << timer.elapsed() << "s" << std::endl;
    }
    std::cout << "  " << cache.size()/2 << " element variants for " << gridView.size(0)
              << " elements, " << cache.blockStore()->size()/2 << " sub-entity tables" << std::endl;
  }
  //! [assemble]

  // The cached tables agree with the direct evaluation up to rounding
  cachedMatrix -= helmholtzMatrix;
  cachedRhs -= rhs;
  std::cout << "  difference of the matrices " << cachedMatrix.infinity_norm()
            << ", of the load vectors " << cachedRhs.infinity_norm() << std::endl;

  /////////////////////////////////////////////////
  //   Dirichlet boundary conditions
  /////////////////////////////////////////////////

  VectorType x(feBasis.size());
  x = 0;

  // Determine Dirichlet dofs
  std::vector<char> dirichletNodes(feBasis.size(), false);
  Functions::forEachBoundaryDOF(feBasis, [&] (auto&& index) {
    dirichletNodes[index] = true;
  });

  // Interpolate dirichlet values at the boundary nodes
  auto pi = std::acos(-1.0);
  auto dirichletValueFunction = [pi](const auto& x){ return std::sin(2*pi*x[0]); };
  interpolate(feBasis, x, dirichletValueFunction, dirichletNodes);

  // Incorporate the Dirichlet values in a symmetric way
  helmholtzMatrix.mmv(x, rhs);
  for (size_t i=0; i<helmholtzMatrix.N(); i++) {
    if (dirichletNodes[i]) {
      rhs[i] = x[i];
      for (auto&& [entry, idx] : sparseRange(helmholtzMatrix[i]))
        entry = (i==idx) ? 1.0 : 0.0;
    }
    else {
      for (auto&& [entry, idx] : sparseRange(helmholtzMatrix[i]))
        if (dirichletNodes[idx])
          entry = 0.0;
    }
  }

  ////////////////////////////
  //   Compute solution
  ////////////////////////////

  MatrixAdapter<MatrixType,VectorType,VectorType> op(helmholtzMatrix);
  SeqILDL<MatrixType,VectorType,VectorType> ildl(helmholtzMatrix,1.0);
  CGSolver<VectorType> cg(op, ildl, 1e-8, 500, 1);
  InverseOperatorResult statistics;
  cg.apply(x, rhs, statistics);

  ////////////////////////////////////////////////////////////////////////////
  //  Write result to VTK file
  ////////////////////////////////////////////////////////////////////////////

  auto xFunction = Functions::makeDiscreteGlobalBasisFunction<double>(feBasis, x);
  SubsamplingVTKWriter<GridView> vtkWriter(gridView, Dune::refinementLevels(std::max<int>(order,1)-1));
  vtkWriter.addVertexData(xFunction, VTK::FieldInfo("x", VTK::FieldInfo::Type::scalar, 1));
  vtkWriter.write("helmholtz-lobatto");
}
// Error handling
catch (Exception& e) {
  std::cout << e.what() << std::endl;
  return 1;
}
