// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#ifndef DUNE_FUNCTIONS_FUNCTIONSPACEBASES_LOBATTOBASIS_HH
#define DUNE_FUNCTIONS_FUNCTIONSPACEBASES_LOBATTOBASIS_HH

#include <algorithm>
#include <array>
#include <cassert>
#include <concepts>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/indices.hh>
#include <dune/common/math.hh>
#include <dune/common/rangeutilities.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/grid/common/capabilities.hh>
#include <dune/grid/common/mcmgmapper.hh>

#include <dune/localfunctions/common/faceorientations.hh>
#include <dune/localfunctions/common/localfiniteelementvariant.hh>
#include <dune/localfunctions/lobatto.hh>

#include <dune/functions/functionspacebases/defaultglobalbasis.hh>
#include <dune/functions/functionspacebases/leafprebasismappermixin.hh>
#include <dune/functions/functionspacebases/leafprebasismixin.hh>
#include <dune/functions/functionspacebases/nodes.hh>

namespace Dune::Functions {

namespace Impl {

  // Maximal polynomial order supported by the Lobatto local finite elements
  inline constexpr unsigned int lobattoMaxOrder = 19;

  // Whether the Lobatto basis supports elements of the given type
  inline bool lobattoSupports (GeometryType type)
  {
    return type.isCube() || type.isSimplex() || (type.isPrism() && type.dim() == 3);
  }

  // Number of Lobatto basis functions associated to an entity of the given type with the
  // polynomial orders `p[k]` per coordinate direction `k` of its reference element. Cubes
  // use all directions, simplices direction 0, and prisms direction 0 in the plane of the
  // triangle and direction 2 in the vertical direction.
  template<class Orders>
    requires (!std::is_arithmetic_v<Orders>)
  std::size_t lobattoEntitySize (GeometryType type, const Orders& p)
  {
    const unsigned int m = type.dim();
    if (type.isVertex())
      return 1;
    else if (type.isCube()) {
      std::size_t s = 1;
      for (unsigned int k = 0; k < m; ++k)
        s *= p[k] - 1;
      return s;
    }
    else if (type.isSimplex())
      return (p[0] > m) ? Dune::binomial(std::size_t(p[0]-1), std::size_t(m)) : 0;
    else if (type.isPrism())
      return (p[0] > 2) ? Dune::binomial(std::size_t(p[0]-1), std::size_t(2)) * (p[2] - 1) : 0;
    else
      DUNE_THROW(Dune::NotImplemented, "Lobatto basis functions on " << type);
  }

  // Number of Lobatto basis functions associated to an entity with isotropic order p
  inline std::size_t lobattoEntitySize (GeometryType type, unsigned int p)
  {
    return lobattoEntitySize(type, std::array<unsigned int,3>{p, p, p});
  }

  // Check that all elements of the grid view are supported by the Lobatto basis
  template<class GridView>
  void checkLobattoElementTypes (const GridView& gridView)
  {
    for (auto type : gridView.indexSet().types(0))
      if (!lobattoSupports(type))
        DUNE_THROW(Dune::NotImplemented, "The Lobatto basis is implemented for cube, simplex, and prism elements only, not for " << type);
  }

  // Global orientation of the edges and faces of an element induced by the global vertex ids
  template<class IdSet, class Element>
  auto lobattoFaceOrientations (const IdSet& idSet, const Element& element)
  {
    constexpr int dim = Element::mydimension;
    std::array<typename IdSet::IdType, (1 << dim)> ids;
    for (unsigned int k = 0; k < element.subEntities(dim); ++k)
      ids[k] = idSet.subId(element, k, dim);
    return Dune::Experimental::FaceOrientations<dim>(element.type(), ids, Dune::Indices::_1);
  }

  // Element-local indices of the vertices (A,B,C) of the quadrilateral face `i` of `element` in
  // global order: the vertex A with the smallest global id, its neighbor B in the face with
  // the smaller id, and its other neighbor C (see Experimental::FaceOrientations). The
  // directions A -> B and A -> C of the face are the directions 0 and 1 of the face orders.
  template<class IdSet, class Element>
  std::array<int,3> lobattoOrientedQuadrilateral (const IdSet& idSet, const Element& element, int i)
  {
    constexpr int dim = Element::mydimension;
    const auto& re = referenceElement<double,dim>(element.type());
    assert(re.type(i,1).isQuadrilateral());
    std::array<typename IdSet::IdType,4> ids;
    for (int k = 0; k < 4; ++k)
      ids[k] = idSet.subId(element, re.subEntity(i,1,k,dim), dim);
    const int a = int(std::min_element(ids.begin(), ids.end()) - ids.begin());
    // the neighbors of the face vertex k in the quadrilateral are k^1 and k^2
    const bool swap = ids[a^2] < ids[a^1];
    const int b = swap ? a^2 : a^1, c = swap ? a^1 : a^2;
    return {re.subEntity(i,1,a,dim), re.subEntity(i,1,b,dim), re.subEntity(i,1,c,dim)};
  }

} // end namespace Impl



// *****************************************************************************
// LobattoNode
// *****************************************************************************

/**
 * \brief Leaf basis node of the Lobatto bases
 *
 * The node creates the local finite element for each element from the polynomial
 * orders provided by the pre-basis and the global orientation of the edges and faces
 * induced by the global vertex ids. The orientation-independent part of the local finite
 * elements is cached for each set of orders.
 *
 * \tparam PB  The pre-basis, either \ref LobattoPreBasis or \ref LobattoAdaptivePreBasis
 */
template<class PB>
class LobattoNode
  : public LeafBasisNode
{
  using GridView = typename PB::GridView;
  static constexpr int dim = GridView::dimension;
  using Orders = typename PB::Orders;
  using R = typename PB::RangeFieldType;

  using CubeFE = LobattoCubeLocalFiniteElement<typename GridView::ctype, R, dim>;
  using SimplexFE = LobattoSimplexLocalFiniteElement<typename GridView::ctype, R, dim>;
  // Prism elements exist in 3d only. In other dimensions this type is not used.
  using PrismFE = std::conditional_t<dim == 3, LobattoPrismLocalFiniteElement<typename GridView::ctype, R>, CubeFE>;

  using SGT = Capabilities::hasSingleGeometryType<typename GridView::Grid>;
  static constexpr bool hasSingleCubeType = SGT::v && GeometryType(SGT::topologyId, dim).isCube();
  static constexpr bool hasSingleSimplexType = SGT::v && GeometryType(SGT::topologyId, dim).isSimplex();
  static constexpr bool hasSinglePrismType = dim == 3 && SGT::v && GeometryType(SGT::topologyId, dim).isPrism();

  using MixedFE = std::conditional_t<dim == 3,
    LocalFiniteElementVariant<CubeFE, SimplexFE, PrismFE>,
    LocalFiniteElementVariant<CubeFE, SimplexFE>>;

public:
  using size_type = std::size_t;
  using Element = typename GridView::template Codim<0>::Entity;

  //! The local finite element type
  using FiniteElement = std::conditional_t<hasSingleCubeType, CubeFE,
                        std::conditional_t<hasSingleSimplexType, SimplexFE,
                        std::conditional_t<hasSinglePrismType, PrismFE, MixedFE>>>;

  explicit LobattoNode (const PB& preBasis)
    : preBasis_(&preBasis)
  {}

  //! Return current element, throw if unbound
  const Element& element () const
  {
    return *element_;
  }

  //! Return the local finite element for the element we are bound to
  const FiniteElement& finiteElement () const
  {
    return *finiteElement_;
  }

  //! Bind to element
  void bind (const Element& e)
  {
    element_ = &e;
    const auto orientations = Impl::lobattoFaceOrientations(preBasis_->gridView().grid().globalIdSet(), e);
    const Orders orders = preBasis_->localOrders(e);
    if (e.type().isCube())
      setFiniteElement(cubeCache_, orders, orientations);
    else if (e.type().isSimplex())
      setFiniteElement(simplexCache_, orders, orientations);
    else if (dim == 3 && e.type().isPrism())
      setFiniteElement(prismCache_, orders, orientations);
    else
      DUNE_THROW(Dune::NotImplemented, "The Lobatto basis is implemented for cube, simplex, and prism elements only, not for " << e.type());
    this->setSize(finiteElement_->size());
  }

private:
  template<class FE, class Orientations>
  void setFiniteElement (std::map<Orders,FE>& cache, const Orders& orders, const Orientations& orientations)
  {
    auto it = cache.find(orders);
    if (it == cache.end())
      it = cache.emplace(orders, FE(orders)).first;

    if constexpr(std::is_same_v<FE, FiniteElement>)
      finiteElement_.emplace(it->second, orientations);
    else if constexpr(std::is_constructible_v<FiniteElement, FE>)
      finiteElement_.emplace(FE(it->second, orientations));
    else
      DUNE_THROW(Dune::Exception, "Element type does not match the grid capabilities");
  }

  const PB* preBasis_;
  const Element* element_ = nullptr;
  std::optional<FiniteElement> finiteElement_;

  // Finite elements with default orientation for all orders used so far
  std::map<Orders, CubeFE> cubeCache_;
  std::map<Orders, SimplexFE> simplexCache_;
  std::map<Orders, PrismFE> prismCache_;
};



// *****************************************************************************
// LobattoPreBasis
// *****************************************************************************

/**
 * \brief A pre-basis for a Lobatto basis with uniform polynomial order
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * A continuous basis of hierarchic Lobatto shape functions of order `p` on grids
 * with simplex, cube, and prism elements, following
 *
 *   P. Šolín, K. Segeth, I. Doležel: "Higher-Order Finite Element Methods",
 *   Chapman & Hall/CRC, 2004.
 *
 * In contrast to Lagrange bases, the basis functions are not nodal. Instead, there are
 * vertex functions (the linear Lagrange functions) and edge, face, and interior functions
 * of increasing polynomial degree. The orientation of edge and face functions is determined
 * by the global vertex ids of the grid.
 *
 * See \ref LobattoAdaptivePreBasis for a basis with variable polynomial order per element.
 *
 * \tparam GV  The grid view that the FE basis is defined on
 * \tparam R   Range field type used for shape function values
 */
template<class GV, class R = double>
class LobattoPreBasis
  : public LeafPreBasisMapperMixin<GV>
{
  using Base = LeafPreBasisMapperMixin<GV>;
  static constexpr int dim = GV::dimension;

  static Dune::MCMGLayout dofLayout (unsigned int p)
  {
    return [p](Dune::GeometryType type, int) -> std::size_t {
      return Impl::lobattoSupports(type) ? Impl::lobattoEntitySize(type, p) : 0;
    };
  }

public:
  //! The grid view that the FE basis is defined on
  using GridView = GV;

  //! Type used for indices and size information
  using size_type = std::size_t;

  //! Range field type of the shape functions
  using RangeFieldType = R;

  //! Type representing the polynomial orders on an element
  using Orders = LobattoHomogeneousOrders<dim>;

  //! Template mapping root tree path to type of created tree node
  using Node = LobattoNode<LobattoPreBasis>;

  //! Constructor for a given grid view object and polynomial order `p`
  LobattoPreBasis (const GridView& gv, unsigned int p)
    : Base(gv, dofLayout(p))
    , order_(p)
  {
    if (p < 1 || p > Impl::lobattoMaxOrder)
      DUNE_THROW(Dune::RangeError, "Lobatto order " << p << " not in the supported range 1,...," << Impl::lobattoMaxOrder);
    Impl::checkLobattoElementTypes(gv);
  }

  //! Update the stored grid view, to be called if the grid has changed
  void update (const GridView& gv)
  {
    Impl::checkLobattoElementTypes(gv);
    Base::update(gv);
  }

  //! Create tree node
  Node makeNode () const
  {
    return Node{*this};
  }

  //! Polynomial order on all elements
  unsigned int order () const
  {
    return order_;
  }

  //! Polynomial orders of the local finite element on the given element
  template<class Element>
  Orders localOrders (const Element&) const
  {
    return Orders(order_);
  }

private:
  unsigned int order_;
};



// *****************************************************************************
// LobattoAdaptivePreBasis
// *****************************************************************************

/**
 * \brief A pre-basis for a Lobatto basis with variable polynomial order per element
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * The polynomial order of each element is given by a user-provided function
 * `elementOrder(element)` that returns either a single order or an array of orders
 * for the coordinate directions of the reference element. Cube elements may have a
 * different order in each direction. Prism elements may have a different order in the
 * vertical direction (the last one); the orders in the plane of the triangle must be
 * equal. Simplex elements have a single order. This function is evaluated whenever the
 * indices are initialized, i.e., on construction of the global basis and on `update()`.
 *
 * The orders of the edges and faces are determined by the minimum rule
 * (Šolín et al., Section 3.5.5): the order of a sub-entity is the minimum of the
 * orders of all adjacent elements. For elements with anisotropic orders, each element
 * contributes the order of the coordinate direction along which the sub-entity extends.
 * Quadrilateral faces in 3d have one order for each of their two directions, so the
 * anisotropic polynomial spaces (e.g. `Q_{p_0,p_1,p_2}` on hexahedra) are spanned on each
 * element. The two directions of a face are given by its global vertex ids, as for the
 * orientation of the face functions, so that all adjacent elements agree on them.
 * Optionally, a function `subEntityOrder(element, i, c)` can be given that
 * overrides the order of the `i`th sub-entity of codimension `c` (with
 * `0 < c < dim`) as seen from the element, in all directions of the sub-entity.
 * The minimum over all adjacent elements of these values is used.
 *
 * \note The minimum rule is evaluated on the local process only. Thus, the basis
 *       is not yet suitable for p-adaptivity on distributed grids.
 *
 * \tparam GV  The grid view that the FE basis is defined on
 * \tparam R   Range field type used for shape function values
 */
template<class GV, class R = double>
class LobattoAdaptivePreBasis
  : public LeafPreBasisMixin<LobattoAdaptivePreBasis<GV,R>>
{
  static constexpr int dim = GV::dimension;

public:
  //! The grid view that the FE basis is defined on
  using GridView = GV;

  //! Type used for indices and size information
  using size_type = std::size_t;

  //! Range field type of the shape functions
  using RangeFieldType = R;

  //! Type representing the polynomial orders on an element
  using Orders = LobattoOrders<dim>;

  //! Template mapping root tree path to type of created tree node
  using Node = LobattoNode<LobattoAdaptivePreBasis>;

  //! The grid element type
  using Element = typename GV::template Codim<0>::Entity;

  //! Function returning the (directional) orders of an element
  using ElementOrderFunction = std::function<std::array<unsigned int,dim>(const Element&)>;

  //! Function returning the order of the `i`th sub-entity of codim `c` of an element
  using SubEntityOrderFunction = std::function<unsigned int(const Element&, int, int)>;

  /**
   * \brief Constructor for a given grid view and element orders
   *
   * \param gv              The grid view
   * \param elementOrder    Function `element -> p` or `element -> std::array<unsigned int,dim>`
   * \param subEntityOrder  Optional function `(element, i, c) -> p` overriding the minimum rule
   **/
  template<class EO, class SO = SubEntityOrderFunction>
  LobattoAdaptivePreBasis (const GridView& gv, EO&& elementOrder, SO&& subEntityOrder = {})
    : gridView_(gv)
    , mapper_(gv, [](Dune::GeometryType, int) -> std::size_t { return 1; })
    , elementOrder_(makeElementOrderFunction(std::forward<EO>(elementOrder)))
    , subEntityOrder_(std::forward<SO>(subEntityOrder))
  {
    Impl::checkLobattoElementTypes(gv);
  }

  //! Evaluate the element orders, apply the minimum rule, and compute the global indices
  void initializeIndices ()
  {
    constexpr std::uint8_t unset = std::numeric_limits<std::uint8_t>::max();
    orders_.assign(mapper_.size(), {unset, unset});
    elementOrders_.assign(mapper_.size(), {});

    // element orders
    for (const auto& e : elements(gridView_)) {
      const auto p = elementOrder_(e);
      for (int k = 0; k < dim; ++k) {
        if (p[k] < 1 || p[k] > Impl::lobattoMaxOrder)
          DUNE_THROW(Dune::RangeError, "Lobatto order " << p[k] << " not in the supported range 1,...," << Impl::lobattoMaxOrder);
        if (e.type().isSimplex() && p[k] != p[0])
          DUNE_THROW(Dune::NotImplemented, "Anisotropic orders on simplex elements");
        if (e.type().isPrism() && k < dim-1 && p[k] != p[0])
          DUNE_THROW(Dune::NotImplemented, "Different orders in the plane of the triangle of a prism element");
      }
      auto& pe = elementOrders_[mapper_.index(e)];
      for (int k = 0; k < dim; ++k)
        pe[k] = std::uint8_t(p[k]);
    }

    // minimum rule for the sub-entities, per oriented direction of quadrilateral faces
    const auto& idSet = gridView_.grid().globalIdSet();
    for (const auto& e : elements(gridView_)) {
      const auto& re = referenceElement<double,dim>(e.type());
      const auto& pe = elementOrders_[mapper_.index(e)];
      for (int c = 1; c < dim; ++c) {
        for (int i = 0; i < re.size(c); ++i) {
          std::array<unsigned int,2> q;
          if (subEntityOrder_)
            q.fill(subEntityOrder_(e, i, c));
          else if (isQuadrilateralFace(re, i, c)) {
            const auto abc = Impl::lobattoOrientedQuadrilateral(idSet, e, i);
            q = {tangentialOrder(re, pe, std::array{abc[0], abc[1]}), tangentialOrder(re, pe, std::array{abc[0], abc[2]})};
          }
          else
            q.fill(tangentialOrder(e.type(), pe, i, c));
          auto& ps = orders_[mapper_.subIndex(e, i, c)];
          for (int k = 0; k < 2; ++k) {
            if (q[k] < 1 || q[k] > Impl::lobattoMaxOrder)
              DUNE_THROW(Dune::RangeError, "Lobatto order " << q[k] << " not in the supported range 1,...," << Impl::lobattoMaxOrder);
            ps[k] = std::min(ps[k], std::uint8_t(q[k]));
          }
        }
      }
    }

    // number of basis functions per entity
    std::vector<size_type> sizes(mapper_.size(), 0);
    maxNodeSize_ = 0;
    for (const auto& e : elements(gridView_)) {
      const auto& re = referenceElement<double,dim>(e.type());
      size_type nodeSize = 0;
      for (int c = 0; c <= dim; ++c) {
        for (int i = 0; i < re.size(c); ++i) {
          const auto idx = mapper_.subIndex(e, i, c);
          sizes[idx] = entitySize(e.type(), re.type(i,c), idx, c);
          nodeSize += sizes[idx];
        }
      }
      maxNodeSize_ = std::max(maxNodeSize_, nodeSize);
    }

    // offsets as exclusive prefix sum of the sizes
    offsets_.resize(mapper_.size() + 1);
    offsets_[0] = 0;
    for (size_type idx = 0; idx < mapper_.size(); ++idx)
      offsets_[idx+1] = offsets_[idx] + sizes[idx];
  }

  //! Obtain the grid view that the basis is defined on
  const GridView& gridView () const
  {
    return gridView_;
  }

  //! Update the stored grid view, to be called if the grid or the orders have changed
  void update (const GridView& gv)
  {
    Impl::checkLobattoElementTypes(gv);
    gridView_ = gv;
    mapper_.update(gridView_);
  }

  //! Create tree node
  Node makeNode () const
  {
    return Node{*this};
  }

  //! Get the total dimension of the space spanned by this basis
  size_type dimension () const
  {
    return offsets_.empty() ? 0 : offsets_.back();
  }

  //! Get the maximal number of DOFs associated to node for any element
  size_type maxNodeSize () const
  {
    return maxNodeSize_;
  }

  //! Polynomial orders of the local finite element on the given element
  Orders localOrders (const Element& e) const
  {
    const auto& re = referenceElement<double,dim>(e.type());
    Orders orders;
    const auto& pe = elementOrders_[mapper_.index(e)];
    for (int k = 0; k < dim; ++k)
      orders.setInterior(k, pe[k]);
    for (int c = 1; c < dim; ++c) {
      for (int i = 0; i < re.size(c); ++i) {
        const auto& ps = orders_[mapper_.subIndex(e, i, c)];
        if (isQuadrilateralFace(re, i, c)) {
          orders.set(i, c, 0, ps[0]);
          orders.set(i, c, 1, ps[1]);
        }
        else
          orders.set(i, c, ps[0]);
      }
    }
    return orders;
  }

  /**
   * \brief Polynomial order of the `i`th sub-entity of codimension `0 < c < dim` of the element
   *        in direction `k` (after the minimum rule)
   *
   * Quadrilateral faces in 3d have the directions `k = 0,1` from the face vertex with the
   * smallest global id to its neighbors, ordered by their global ids. All other sub-entities
   * have a single order.
   */
  unsigned int subEntityOrder (const Element& e, int i, int c, unsigned int k = 0) const
  {
    const auto& re = referenceElement<double,dim>(e.type());
    assert(k == 0 || (k == 1 && isQuadrilateralFace(re, i, c)));
    return orders_[mapper_.subIndex(e, i, c)][isQuadrilateralFace(re, i, c) ? k : 0];
  }

  //! Maximal polynomial order over all elements
  unsigned int maxOrder () const
  {
    unsigned int p = 1;
    for (const auto& pe : elementOrders_)
      for (auto pk : pe)
        p = std::max(p, (unsigned int)(pk));
    return p;
  }

  //! Collect the global indices of the basis functions on a node
  template<class Node, class It>
  It indices (const Node& node, It it) const
  {
    // The DOFs of a sub-entity are consecutive: compute the offset once per sub-entity
    const auto& localCoefficients = node.finiteElement().localCoefficients();
    unsigned int subEntity = 0, codim = dim + 1;
    size_type offset = 0;
    for (size_type i = 0; i < localCoefficients.size(); ++i, ++it) {
      const auto& localKey = localCoefficients.localKey(i);
      if (localKey.subEntity() != subEntity || localKey.codim() != codim) {
        subEntity = localKey.subEntity();
        codim = localKey.codim();
        offset = offsets_[mapper_.subIndex(node.element(), subEntity, codim)];
      }
      *it = {{ offset + localKey.index() }};
    }
    return it;
  }

private:
  template<class EO>
  static ElementOrderFunction makeElementOrderFunction (EO&& elementOrder)
  {
    return [f=std::forward<EO>(elementOrder)](const Element& e) {
      if constexpr(std::is_convertible_v<std::invoke_result_t<const EO&, const Element&>, unsigned int>) {
        std::array<unsigned int,dim> p;
        p.fill(f(e));
        return p;
      }
      else
        return std::array<unsigned int,dim>(f(e));
    };
  }

  // Order of the `i`th sub-entity of codim `c` induced by the element orders `pe`:
  // the minimum of the orders in the coordinate directions along which the sub-entity
  // extends. (Simplex elements have equal orders in all directions, prism elements equal
  // orders in the plane of the triangle.)
  static unsigned int tangentialOrder (GeometryType type, const std::array<std::uint8_t,dim>& pe, int i, int c)
  {
    const auto& re = referenceElement<double,dim>(type);
    std::vector<int> vertices(re.size(i,c,dim));
    for (std::size_t k = 0; k < vertices.size(); ++k)
      vertices[k] = re.subEntity(i,c,k,dim);
    return tangentialOrder(re, pe, vertices);
  }

  // The minimum of the orders `pe` in the coordinate directions in which the given element
  // vertices differ
  template<class RefElement, class Vertices>
  static unsigned int tangentialOrder (const RefElement& re, const std::array<std::uint8_t,dim>& pe, const Vertices& vertices)
  {
    const auto x0 = re.position(*vertices.begin(), dim);
    unsigned int q = std::numeric_limits<unsigned int>::max();
    for (int v : vertices) {
      const auto xv = re.position(v, dim);
      for (int d = 0; d < dim; ++d)
        if (xv[d] != x0[d])
          q = std::min(q, (unsigned int)(pe[d]));
    }
    return q;
  }

  // Whether the `i`th sub-entity of codim `c` is a quadrilateral face with two directional orders
  template<class RefElement>
  static bool isQuadrilateralFace (const RefElement& re, int i, int c)
  {
    return dim == 3 && c == 1 && re.type(i,c).isQuadrilateral();
  }

  // Number of basis functions associated to the entity with mapper index `idx`
  size_type entitySize (GeometryType elementType, GeometryType type, size_type idx, int c) const
  {
    if (c == dim)
      return 1;
    else if (c == 0)
      return Impl::lobattoEntitySize(elementType, elementOrders_[idx]);
    else
      return Impl::lobattoEntitySize(type, std::array<unsigned int,3>{orders_[idx][0], orders_[idx][1], orders_[idx][0]});
  }

  GridView gridView_;
  Dune::MultipleCodimMultipleGeomTypeMapper<GridView> mapper_;
  ElementOrderFunction elementOrder_;
  SubEntityOrderFunction subEntityOrder_;

  std::vector<std::array<std::uint8_t,dim>> elementOrders_;  // indexed by the mapper
  std::vector<std::array<std::uint8_t,2>> orders_;            // orders of sub-entities with 0 < codim < dim, per direction
  std::vector<size_type> offsets_;
  size_type maxNodeSize_ = 0;
};



namespace BasisFactory {

/**
 * \brief Create a pre-basis factory that can create a Lobatto pre-basis of uniform order
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * \tparam R  The range field type of the local basis
 * \param  p  The polynomial order
 */
template<class R = double>
auto lobatto (unsigned int p)
{
  return [p](const auto& gridView) {
    return LobattoPreBasis<std::decay_t<decltype(gridView)>, R>(gridView, p);
  };
}

/**
 * \brief Create a pre-basis factory that can create a Lobatto pre-basis with variable order
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * \tparam R               The range field type of the local basis
 * \param  elementOrder    Function `element -> p` or `element -> std::array<unsigned int,dim>`
 * \param  subEntityOrder  Optional function `(element, i, c) -> p` overriding the minimum rule
 *
 * See \ref LobattoAdaptivePreBasis for details.
 */
template<class R = double, class EO, class... SO>
  requires (!std::is_arithmetic_v<std::decay_t<EO>>) && (sizeof...(SO) <= 1)
auto lobatto (EO&& elementOrder, SO&&... subEntityOrder)
{
  return [=](const auto& gridView) {
    return LobattoAdaptivePreBasis<std::decay_t<decltype(gridView)>, R>(gridView, elementOrder, subEntityOrder...);
  };
}

} // end namespace BasisFactory



/**
 * \brief Basis of a scalar Lobatto finite element space with uniform order
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * \tparam GV  The GridView that the space is defined on
 * \tparam R   The range field type of the local basis
 */
template<class GV, class R = double>
using LobattoBasis = DefaultGlobalBasis<LobattoPreBasis<GV, R>>;

/**
 * \brief Basis of a scalar Lobatto finite element space with variable order per element
 *
 * \ingroup FunctionSpaceBasesImplementations
 *
 * \tparam GV  The GridView that the space is defined on
 * \tparam R   The range field type of the local basis
 */
template<class GV, class R = double>
using LobattoAdaptiveBasis = DefaultGlobalBasis<LobattoAdaptivePreBasis<GV, R>>;

} // end namespace Dune::Functions

#endif // DUNE_FUNCTIONS_FUNCTIONSPACEBASES_LOBATTOBASIS_HH
