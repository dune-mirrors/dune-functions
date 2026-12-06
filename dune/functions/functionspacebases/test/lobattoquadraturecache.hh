// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:

// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

#ifndef DUNE_FUNCTIONS_FUNCTIONSPACEBASES_TEST_LOBATTOQUADRATURECACHE_HH
#define DUNE_FUNCTIONS_FUNCTIONSPACEBASES_TEST_LOBATTOQUADRATURECACHE_HH

#include <algorithm>
#include <compare>
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <span>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <dune/geometry/quadraturerules.hh>

#include <dune/localfunctions/lobatto/cachekeys.hh>

// Experimental quadrature-point cache for the Lobatto basis (step F4 of the proposal
// "Transformed Local Finite Elements", R2). It is not installed and is used by the tests
// only. The cache uses what the Lobatto elements provide: the value keys
// `variantKey()` and `localBasis().entityKey(e)`, and the evaluation of the shape functions
// of a single sub-entity. The Lobatto elements are affine-equivalent in H^1, so the cache
// stores reference values and reference Jacobians; the transformation of the Jacobians by
// J^{-T} is left to the caller.

namespace Dune::Functions::Experimental {

  /**
   * \brief Contiguous table of an evaluation at the points of a quadrature rule
   *
   * `table[q]` is a view of the values of all functions at the point `q`.
   */
  template<class T>
  class LobattoQuadratureTable
  {
  public:
    LobattoQuadratureTable () = default;

    LobattoQuadratureTable (std::size_t points, std::size_t functions)
      : points_(points)
      , functions_(functions)
      , data_(points * functions)
    {}

    //! Number of quadrature points
    std::size_t points () const { return points_; }

    //! Memory of the stored values in bytes
    std::size_t memory () const { return data_.size() * sizeof(T); }

    //! Number of functions per point
    std::size_t functions () const { return functions_; }

    //! The values of all functions at the quadrature point `q`
    std::span<const T> operator[] (std::size_t q) const
    {
      return {data_.data() + q*functions_, functions_};
    }

    //! Change the shape, keeping the allocated memory; the values are unspecified afterwards
    void reshape (std::size_t points, std::size_t functions)
    {
      points_ = points;
      functions_ = functions;
      data_.resize(points * functions);
    }

    //! Mutable access to the values at the quadrature point `q`
    std::span<T> row (std::size_t q)
    {
      return {data_.data() + q*functions_, functions_};
    }

  private:
    std::size_t points_ = 0;
    std::size_t functions_ = 0;
    std::vector<T> data_;
  };


  namespace Impl {

    // Call `f` with the Lobatto element stored in `fe`, which is either a Lobatto element
    // or a LocalFiniteElementVariant of Lobatto elements
    template<class Result, class FE, class F>
    Result visitLobattoFiniteElement (const FE& fe, F&& f)
    {
      if constexpr (requires { fe.variantKey(); })
        return f(fe);
      else
        return std::visit([&](const auto& impl) -> Result {
          if constexpr (std::is_same_v<std::decay_t<decltype(impl)>, std::monostate>)
            DUNE_THROW(Dune::InvalidStateException, "Empty finite element");
          else
            return f(impl);
        }, fe.variant());
    }

  } // end namespace Impl


  /**
   * \brief Immutable tables of the shape functions of single sub-entities, shared by threads
   *
   * A table is computed on first use of its key (entity key, quadrature rule, derivative) and
   * never changed or removed afterwards, so references to it stay valid for the lifetime of
   * the store. Concurrent first uses of a key compute it once. The rules are identified by
   * their address, so they must outlive the store (rules from QuadratureRules::rule() live
   * until the end of the program).
   */
  template<class D, class R, int dim>
  class LobattoQuadratureBlockStore
  {
  public:
    using Rule = QuadratureRule<D,dim>;
    using Range = FieldVector<R,1>;
    using Jacobian = FieldMatrix<R,1,dim>;

  private:
    struct Key
    {
      Dune::Impl::LobattoEntityKey entity;
      const void* rule;
      int derivative;

      friend auto operator<=> (const Key&, const Key&) = default;
    };

    struct Entry
    {
      std::once_flag initialized;
      LobattoQuadratureTable<Range> values;
      LobattoQuadratureTable<Jacobian> jacobians;
    };

    template<class T>
    static constexpr int derivative = std::is_same_v<T,Range> ? 0 : 1;

  public:
    /**
     * \brief The table of the shape functions of the sub-entity `e` of `basis` at the points of `rule`
     *
     * `T` is the range type (values) or the Jacobian type (reference Jacobians).
     */
    template<class T, class Basis>
    const LobattoQuadratureTable<T>& get (const Basis& basis, std::size_t e, const Rule& rule)
    {
      static_assert(std::is_same_v<T,Range> || std::is_same_v<T,Jacobian>);
      Entry& entry = findOrInsert(Key{basis.entityKey(e), &rule, derivative<T>});
      std::call_once(entry.initialized, [&] {
        const auto size = basis.data().entities[e].size;
        LobattoQuadratureTable<T> table(rule.size(), size);
        std::vector<T> buffer;
        for (std::size_t q = 0; q < rule.size(); ++q) {
          if constexpr (std::is_same_v<T,Range>)
            basis.evaluateEntityFunction(e, rule[q].position(), buffer);
          else
            basis.evaluateEntityJacobian(e, rule[q].position(), buffer);
          std::copy(buffer.begin(), buffer.end(), table.row(q).begin());
        }
        if constexpr (std::is_same_v<T,Range>)
          entry.values = std::move(table);
        else
          entry.jacobians = std::move(table);
      });
      if constexpr (std::is_same_v<T,Range>)
        return entry.values;
      else
        return entry.jacobians;
    }

    //! Number of stored tables
    std::size_t size () const
    {
      std::lock_guard lock(mutex_);
      return entries_.size();
    }

    //! Memory of the stored tables in bytes
    std::size_t memory () const
    {
      std::lock_guard lock(mutex_);
      std::size_t bytes = 0;
      for (const auto& [key, entry] : entries_)
        bytes += entry.values.memory() + entry.jacobians.memory();
      return bytes;
    }

  private:
    Entry& findOrInsert (const Key& key)
    {
      std::lock_guard lock(mutex_);
      return entries_.try_emplace(key).first->second;
    }

    mutable std::mutex mutex_;
    std::map<Key, Entry> entries_;
  };


  /**
   * \brief Cache of the Lobatto shape functions at the points of quadrature rules
   *
   * The tables of whole elements are kept per (variant key, rule) and assembled from the
   * shared tables of the sub-entities (see LobattoQuadratureBlockStore). An element table
   * equals the direct evaluation up to rounding: sub-entities whose shape functions do not
   * depend on the orientation share their tables with other orientations.
   *
   * A cache object is not thread-safe. Use one cache per thread, all sharing one block store.
   * At most `maxElementTables` element tables per derivative are kept. Beyond that, the table
   * is assembled into a scratch buffer that is valid until the next call.
   *
   * \b Example
   * \code{.cpp}
     auto store = std::make_shared<LobattoQuadratureBlockStore<double,double,dim>>();
     LobattoQuadratureCache<double,double,dim> cache(store);
     for (const auto& e : elements(gridView)) {
       localView.bind(e);
       const auto& fe = localView.tree().finiteElement();
       const auto& rule = QuadratureRules<double,dim>::rule(e.type(), 2*fe.localBasis().order());
       const auto& jacobians = cache.jacobians(fe, rule);
       for (std::size_t q = 0; q < rule.size(); ++q)
         for (const auto& jacobian : jacobians[q])
           ...
     }
   * \endcode
   */
  template<class D, class R, int dim>
  class LobattoQuadratureCache
  {
  public:
    using BlockStore = LobattoQuadratureBlockStore<D,R,dim>;
    using Rule = typename BlockStore::Rule;
    using Range = typename BlockStore::Range;
    using Jacobian = typename BlockStore::Jacobian;

    explicit LobattoQuadratureCache (std::shared_ptr<BlockStore> store = std::make_shared<BlockStore>(),
                                     std::size_t maxElementTables = 1024)
      : store_(std::move(store))
      , maxElementTables_(maxElementTables)
    {}

    //! Values of the shape functions of `fe` at the points of `rule`
    template<class FE>
    const LobattoQuadratureTable<Range>& values (const FE& fe, const Rule& rule)
    {
      return table(fe, rule, values_);
    }

    //! Reference Jacobians of the shape functions of `fe` at the points of `rule`
    template<class FE>
    const LobattoQuadratureTable<Jacobian>& jacobians (const FE& fe, const Rule& rule)
    {
      return table(fe, rule, jacobians_);
    }

    //! The shared store of the sub-entity tables
    const std::shared_ptr<BlockStore>& blockStore () const
    {
      return store_;
    }

    //! Number of element tables found in the cache
    std::size_t hits () const { return hits_; }

    //! Number of element tables assembled from the sub-entity tables
    std::size_t misses () const { return misses_; }

    //! Number of stored element tables (values and Jacobians)
    std::size_t size () const { return values_.tables.size() + jacobians_.tables.size(); }

    //! Memory of the stored element tables in bytes (without the block store)
    std::size_t memory () const
    {
      std::size_t bytes = 0;
      for (const auto& [key, table] : values_.tables)
        bytes += table.memory();
      for (const auto& [key, table] : jacobians_.tables)
        bytes += table.memory();
      return bytes;
    }

  private:
    struct Key
    {
      Dune::Impl::LobattoVariantKey variant;
      const void* rule;

      bool operator== (const Key&) const = default;
    };

    struct KeyHash
    {
      std::size_t operator() (const Key& key) const noexcept
      {
        std::size_t seed = std::hash<Dune::Impl::LobattoVariantKey>{}(key.variant);
        Dune::Impl::lobattoHashCombine(seed, std::hash<const void*>{}(key.rule));
        return seed;
      }
    };

    // Key of a sub-entity table in the per-thread map of block pointers
    struct BlockKey
    {
      Dune::Impl::LobattoEntityKey entity;
      const void* rule;

      bool operator== (const BlockKey&) const = default;
    };

    struct BlockKeyHash
    {
      std::size_t operator() (const BlockKey& key) const noexcept
      {
        std::size_t seed = std::hash<Dune::Impl::LobattoEntityKey>{}(key.entity);
        Dune::Impl::lobattoHashCombine(seed, std::hash<const void*>{}(key.rule));
        return seed;
      }
    };

    template<class T>
    struct Tables
    {
      std::unordered_map<Key, LobattoQuadratureTable<T>, KeyHash> tables;
      // the shared sub-entity tables used so far, without locking the block store
      std::unordered_map<BlockKey, const LobattoQuadratureTable<T>*, BlockKeyHash> blocks;
      LobattoQuadratureTable<T> scratch;
    };

    template<class FE, class T>
    const LobattoQuadratureTable<T>& table (const FE& fe, const Rule& rule, Tables<T>& tables)
    {
      return Impl::visitLobattoFiniteElement<const LobattoQuadratureTable<T>&>(fe, [&](const auto& lfe) -> const LobattoQuadratureTable<T>& {
        const Key key{lfe.variantKey(), &rule};
        if (auto it = tables.tables.find(key); it != tables.tables.end()) {
          ++hits_;
          return it->second;
        }
        ++misses_;
        const auto& basis = lfe.localBasis();
        const bool store = tables.tables.size() < maxElementTables_;
        LobattoQuadratureTable<T> stored;
        LobattoQuadratureTable<T>& result = store ? stored : tables.scratch;
        result.reshape(rule.size(), basis.size());

        // every shape function belongs to exactly one sub-entity, so the blocks fill the table
        const auto& entities = basis.data().entities;
        for (std::size_t e = 0; e < entities.size(); ++e) {
          auto [it, inserted] = tables.blocks.try_emplace(BlockKey{basis.entityKey(e), &rule}, nullptr);
          if (inserted)
            it->second = &store_->template get<T>(basis, e, rule);
          const auto& block = *it->second;
          for (std::size_t q = 0; q < rule.size(); ++q)
            std::copy(block[q].begin(), block[q].end(), result.row(q).begin() + entities[e].offset);
        }
        if (store)
          return tables.tables.emplace(key, std::move(stored)).first->second;
        return tables.scratch;
      });
    }

    std::shared_ptr<BlockStore> store_;
    std::size_t maxElementTables_;
    Tables<Range> values_;
    Tables<Jacobian> jacobians_;
    std::size_t hits_ = 0;
    std::size_t misses_ = 0;
  };

} // end namespace Dune::Functions::Experimental

#endif // DUNE_FUNCTIONS_FUNCTIONSPACEBASES_TEST_LOBATTOQUADRATURECACHE_HH
