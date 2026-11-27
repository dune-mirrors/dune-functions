// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#include <config.h>

#include <algorithm>
#include <array>
#include <bitset>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/indices.hh>
#include <dune/common/rangeutilities.hh>
#include <dune/common/test/testsuite.hh>

#include <dune/geometry/type.hh>
#include <dune/geometry/referenceelements.hh>

#include <dune/functions/functionspacebases/lagrangebasis.hh>



template<int dim, class VertexIds>
std::size_t faceOrientationIndex(Dune::GeometryType geometryType, const VertexIds& ids, std::size_t subEntity, std::size_t codim)
{
  const auto& re = Dune::referenceElement<double,dim>(geometryType);

  auto n = re.size(subEntity, codim, dim);

  // Copy subentity vertex indices, because re.subEntities(subEntity, codim, dim)
  // does not provide operator[].
  auto subEntityVertices = std::array<std::size_t, 4>{};
  for(auto k : Dune::range(n))
    subEntityVertices[k] = re.subEntity(subEntity, codim, k, dim);

  // Edge: The "orientation" is the flag indicating if we need to flip.
  if ((dim >= 2) and (codim == dim-1))
    return ids[subEntityVertices[0]] > ids[subEntityVertices[1]];

  // Face: The "orientation index" is a binary encoding of
  // - Number of counter clockwise rotations (bit 0 and 1)
  // - Number of reflections (bit 2)
  // - Face type (bit 3)
  if ((dim == 3) and (codim == dim-2))
  {
    bool isQuadrilateral = re.type(subEntity, dim-2).isQuadrilateral();

    // For a quadrilateral we need to renumber, since the vertices
    // are not enumerated counter-clockwise.
    auto ccToDune = std::array<std::size_t, 4>{0, 1, 2, 3};
    if (isQuadrilateral)
      ccToDune = std::array<std::size_t, 4>{0, 1, 3, 2};

    // Find vertex with smallest id
    std::size_t i_min = n-1;
    for(auto i: Dune::range(n-1))
      if (ids[subEntityVertices[ccToDune[i]]] < ids[subEntityVertices[ccToDune[i_min]]])
        i_min = i;

    // Counter clockwise rotations to map i_min to 0
    std::size_t rotations = (n - i_min) % n;

    // Possibly reflect to map the neighbor of i_min with smallest id to 1.
    bool reflection = ids[subEntityVertices[ccToDune[(i_min + n - 1) % n]]] < ids[subEntityVertices[ccToDune[(i_min + 1) % n]]];

    return (isQuadrilateral << 3) | (reflection << 2) | rotations;
  }

  return 0;
}



template<int dim>
Dune::TestSuite testFaceOrientations(Dune::GeometryType geometryType)
{
  auto test = Dune::TestSuite(std::string("Check with ") + (std::stringstream() << geometryType).str());

  using namespace Dune::Indices;

  // Generate an initial consecutive vertex enumeration
  const auto& re = Dune::referenceElement<double,dim>(geometryType);
  auto n = re.size(dim);
  auto ids = std::vector<std::size_t>(n);
  for(auto k : Dune::range(n))
    ids[k] = k;

  // Utility to output permutation on error
  auto printPermutation = [&]() {
    auto stream = std::stringstream();
    stream << "[";
    for(auto k : Dune::range(ids.size()))
      stream << ids[k] << ( (k+1<ids.size()) ? "," : "]");
    return stream.str();
  };

  // Loop over all permutations of the vertex enumeration
  do
  {
    // Compute the FaceOrientations object that should be checked
    auto orientations = Dune::Functions::Experimental::FaceOrientations<dim>(geometryType, ids, _1, _2);

    // Loop over all codimensions 0<codim<dim
    for(auto codim : Dune::range(1, dim))
    {
      // Loop over subentities of codimension
      for(auto subEntity : Dune::range(re.size(codim)))
      {
        // Compare face orientation provided by FaceOrientations class with manually computed one.
        auto o_FaceOrientations = orientations.faceOrientationIndex(subEntity, codim);
        auto o_manual = faceOrientationIndex<dim>(geometryType, ids, subEntity, codim);
        test.check(o_FaceOrientations == o_manual)
          << "Mismatch of subentity orientation"
          << std::endl << "  Geometry    : " << geometryType
          << std::endl << "  Permutation : " << printPermutation()
          << std::endl << "  Codim       : " << codim
          << std::endl << "  Subentity   : " << subEntity
          << std::endl << "  Orientation : " << std::bitset<64>(o_manual)
          << std::endl << "  Computed    : " << std::bitset<64>(o_FaceOrientations);
      }
    }
  }
  while (std::next_permutation(ids.begin(), ids.end()));

  return test;
}



int main (int argc, char* argv[])
{
  Dune::MPIHelper::instance(argc, argv);

  Dune::TestSuite test;

  test.subTest(testFaceOrientations<1>(Dune::GeometryTypes::line));

  test.subTest(testFaceOrientations<2>(Dune::GeometryTypes::triangle));
  test.subTest(testFaceOrientations<2>(Dune::GeometryTypes::quadrilateral));

  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::tetrahedron));
  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::hexahedron));
  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::prism));
  test.subTest(testFaceOrientations<3>(Dune::GeometryTypes::pyramid));

  return test.exit();
}
