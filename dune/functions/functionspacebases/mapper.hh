// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#ifndef DUNE_FUNCTIONS_FUNCTIONSPACEBASES_MAPPER_HH
#define DUNE_FUNCTIONS_FUNCTIONSPACEBASES_MAPPER_HH

#include <array>
#include <cstddef>
#include <vector>

#include <dune/common/rangeutilities.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/typeindex.hh>

#include <dune/grid/common/mcmgmapper.hh>



namespace Dune::Functions {

/**
 * \brief A localizable replacement of Dune::MultipleCodimMultipleGeomTypeMapper
 *
 * \tparam GV Type of the GridView this mapper lives on
 *
 * This class can be used as a replacement for Dune::MultipleCodimMultipleGeomTypeMapper.
 * In contrast to the latter it implements a `mapper.localMapper(element)` method which
 * provides a localized mapper for an `element`.
 * Entities with GeometryType `GeometryTypes::none` are currently not supported.
 */
template<class GV>
class Mapper
{
private:
  using IndexSet = typename GV::IndexSet;

  static constexpr std::size_t dim = GV::dimension;
  static constexpr std::size_t invalidOffset = std::numeric_limits<std::size_t>::max();

  using SubEntities = std::array<std::array<std::vector<std::array<std::size_t, 3>>, dim+1>, Dune::LocalGeometryTypeIndex::size(dim)>;

public:

  using GridView = GV;
  using Index = typename GridView::IndexSet::IndexType;
  using Element = typename GridView::template Codim<0>::Entity;

  /**
   * \brief Localized version of the mapper
   *
   * This represents the localization of the mapper to a particular
   * grid element. It provides access the indices for all subentities
   * of the element that are contained in the mapper. The respective
   * indices are pre-computed when the LocalMapper is created.
   */
  class LocalMapper
  {

    static constexpr std::size_t maxSubEntitiesHelper()
    {
      return std::array<std::size_t, 4>{1, 2, 4, 12}[dim];
    }

    static constexpr std::size_t maxSubEntities = maxSubEntitiesHelper();

    friend class Mapper;

  protected:

    LocalMapper(const Element& element, const IndexSet& indexSet, const SubEntities& subEntities)
    {
      const auto& elementType = element.type();
      const auto elementTypeIndex = Dune::LocalGeometryTypeIndex::index(elementType);
      for(auto codim : Dune::range(dim+1))
        for(auto [subEntity, offset, blockSize] : subEntities[elementTypeIndex][codim])
          subEntityIndices_[codim][subEntity] = indexSet.subIndex(element, subEntity, codim)*blockSize + offset;
    }

  public:

    /**
     * \brief Obtain index of a subentity
     *
     * \param subEntity Local index of the subentity
     * \param codim Codimension of the subentity
     *
     * This returns the index associated to the subentity of the element
     * the LocalMapper refers to. The index has been pre-computed when
     * creating the `LocalMapper` and this method performs a cheap lookup.
     * Calling this method for a subentity that exists but is not handled by the mapper
     * yields an unspecified value.
     * Calling this method for a subentity that does not exist results
     * in undefined behaviour.
     */
    Index subIndex(unsigned int subEntity, unsigned int codim) const
    {
      return subEntityIndices_[codim][subEntity];
    }

  private:
    std::array<std::array<Index, maxSubEntities>, dim+1> subEntityIndices_;
  };

  /**
   * \brief Create mapper
   *
   * \param gridView The gridView this mapper lives on
   * \param layout A layout function describing which entities are contained in the mapper.
   */
  Mapper(const GridView& gridView, Dune::MCMGLayout layout)
    : gridView_(gridView)
    , indexSet_(&gridView_.indexSet())
    , layout_(layout)
    , size_(0)
    , offsets_()
    , blockSizes_()
    , types_()
    , subEntities_()
  {
    initialize();
  }

  /**
   * \brief Access to the layout function used by the mapper
   */
  const auto& layout() const
  {
    return layout_;
  }

  /**
   * \brief Access to the grid view the mapper lives on
   */
  const GridView& gridView() const
  {
    return gridView_;
  }

  /**
   * \brief Update the grid view of the mapper
   */
  void update(const GridView& gridView)
  {
    gridView_ = gridView;
    indexSet_ = &gridView_.indexSet();
    initialize();
  }

  /**
   * \brief Size of the set of indices provided by the mapper
   */
  std::size_t size() const
  {
    return size_;
  }

  /**
   * \brief Create a LocalMapper
   *
   * \param element An element of the grid view the mapper lives on.
   *
   * The obtained `localMapper` objects provides a `localMapper.subIndex(subEntity, codim)`
   * method which yields the same results as `mapper.subIndex(element, subEntity, codim)`.
   * However, the `LocalMapper` pre-computes all indices of subentities handled by
   * the mapper on construction. Accessing these indices later on is a cheap table-lookup.
   * Calling this method for an element of the grid view that is not handled by the mapper
   * yields an unspecified value.
   * Calling this method for an element not contained in the grid view
   * results in undefined behaviour.
   * The `LocalMapper` created by this method becomes invalid and should no longer be used
   * once the \ref update method of the Mapper is called.
   * Entities with \ref GeometryType `GeometryTypes::none` are currently not supported.
   */
  LocalMapper localMapper(const Element& element) const
  {
    return LocalMapper(element, *indexSet_, subEntities_);
  }

  /**
   * \brief Obtain index of an element
   *
   * \param element An element of the grid view the mapper lives on.
   *
   * This returns the index associated to the give element.
   * Calling this method for an element of the grid view that is not handled
   * by the mapper yields an unspecified value.
   * Calling this method for an element not contained in the grid view
   * results in undefined behaviour.
   */
  Index index (const Element& element) const
  {
    const auto& typeIndex = Dune::GlobalGeometryTypeIndex::index(element.type());
    return indexSet_->index(element)*blockSizes_[typeIndex] + offsets_[typeIndex];
  }

  /**
   * \brief Obtain index of a subentity
   *
   * \param element An element of the grid view the mapper lives on.
   * \param subEntity Local index of the subentity
   * \param codim Codimension of the subentity
   *
   * This returns the index associated to the subentity of the give element.
   * Calling this method for an element of the grid view and an entity
   * that exists but is not handled by the mapper yields an unspecified value.
   * Calling this method for an element not contained in the grid view
   * or a subentity that does not exist results in undefined behaviour.
   */
  Index subIndex (const Element& element, unsigned int subEntity, unsigned int codim) const
  {
    const auto& elementType = element.type();
    const auto& re = Dune::referenceElement<double,dim>(elementType);
    const auto& subEntityTypeIndex = Dune::GlobalGeometryTypeIndex::index(re.type(subEntity, codim));
    return indexSet_->subIndex(element, subEntity, codim)*blockSizes_[subEntityTypeIndex] + offsets_[subEntityTypeIndex];
  }

private:

  void initialize()
  {
    size_ = 0;
    for(auto& offset : offsets_)
      offset = 0;
    for(auto& block : blockSizes_)
      block = 0;
    for(auto& typesOfCodim : types_)
      typesOfCodim.clear();
    for(auto& subEntitiesOfType : subEntities_)
      for(auto& codimSubEntitiesOfType : subEntitiesOfType)
        codimSubEntitiesOfType.clear();
    for(auto codim : Dune::range(dim+1))
    {
      for(const Dune::GeometryType& gt : indexSet_->types(codim))
      {
        auto index = Dune::GlobalGeometryTypeIndex::index(gt);
        blockSizes_[index] = layout_(gt, dim);
        if (blockSizes_[index])
        {
          offsets_[index] = size_;
          size_ += indexSet_->size(gt) * blockSizes_[index];
          types_[codim].push_back(gt);
        }
        else
          offsets_[index] = invalidOffset;
      }
    }
    for(const Dune::GeometryType& elementType : indexSet_->types(0))
    {
      const auto elementTypeIndex = Dune::LocalGeometryTypeIndex::index(elementType);
      const auto& re = Dune::referenceElement<double,dim>(elementType);
      for(auto codim : Dune::range(dim+1))
      {
        for(auto subEntity : Dune::range(std::size_t(re.size(codim))))
        {
          const auto& subEntityType = re.type(subEntity, codim);
          auto subEntityTypeIndex = Dune::GlobalGeometryTypeIndex::index(subEntityType);
          if (layout_(subEntityType, dim))
            subEntities_[elementTypeIndex][codim].push_back({subEntity, offsets_[subEntityTypeIndex], blockSizes_[subEntityTypeIndex]});
        }
      }
    }
  }

  GridView gridView_;
  const IndexSet* indexSet_ = nullptr;
  Dune::MCMGLayout layout_;
  std::size_t size_;
  std::array<std::size_t, Dune::GlobalGeometryTypeIndex::size(dim)> offsets_;
  std::array<std::size_t, Dune::GlobalGeometryTypeIndex::size(dim)> blockSizes_;
  std::array<std::vector<Dune::GeometryType>, dim+1> types_;
  SubEntities subEntities_;
};

} // namespace Dune::Functions

#endif // DUNE_FUNCTIONS_FUNCTIONSPACEBASES_LEAFPREBASISMAPPERMIXIN_HH
