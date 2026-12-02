// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
#ifndef DUNE_GRID_TEST_CHECKITERATORS_HH
#define DUNE_GRID_TEST_CHECKITERATORS_HH

#include <cassert>
#include <iostream>
#include <map>
#include <type_traits>
#include <utility>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/hybridutilities.hh>
#include <dune/common/test/iteratortest.hh>

#include <dune/grid/common/capabilities.hh>
#include <dune/grid/test/periodicmap.hh>

template<class T>
class NoopFunctor {
public:
  NoopFunctor() {}
  void operator()(const T& ){}
};

// CheckCodimIterators
// -------------------

template< class GridView, int codim,
    bool hasEntity = Dune::Capabilities::hasEntityIterator< typename GridView::Grid, codim >::v >
struct CheckCodimIterators;

template< class GridView, int codim >
struct CheckCodimIterators< GridView, codim, false >
{
  /** \brief print a warning that the codim iterators are not checked, as the grid has no such iterators
   *
   *  \param gridView  the grid view (unused)
   *  \param info      its periodic information (unused), see dune/grid/test/periodicmap.hh
   */
  template< class Info = Dune::GridCheck::IdentityPeriodicInfo >
  static void apply ( const GridView &, const Info & = {} )
  {
    std::cerr << "Warning: Not checking iterators for codimension " << codim
              << ", because the corresponding entities are not implemented." << std::endl;
  }
};

template< class GridView, int codim >
struct CheckCodimIterators< GridView, codim, true >
{
  /** \brief check the codim iterator of a grid view
   *
   *  Each entity is visited once (identified by geometry type and index),
   *  each local id once for each of its periodic copies on this process, and
   *  the iterator is a forward iterator.
   *
   *  \tparam Info  GridCheck::PeriodicInfo<GridView> or GridCheck::IdentityPeriodicInfo
   *
   *  \param gridView  the grid view to check
   *  \param info      the periodic information of gridView (the classes of periodic
   *                   copies of codim are taken from it), see
   *                   dune/grid/test/periodicmap.hh
   */
  template< class Info = Dune::GridCheck::IdentityPeriodicInfo >
  static void apply ( const GridView &gridView, const Info &info = {} );
};


// CheckIterators
// --------------

template< class GridView >
class CheckIterators
{
  template< int codim >
  struct CheckCodim;

public:
  /** \brief check the iterators of all codimensions 1, ..., dimension of a grid view
   *
   *  \tparam Info  GridCheck::PeriodicInfo<GridView> or GridCheck::IdentityPeriodicInfo
   *
   *  \param gridView  the grid view to check
   *  \param info      the periodic information of gridView, see
   *                   dune/grid/test/periodicmap.hh; the identifications of the
   *                   codimensions 1, ..., dimension are taken from it
   */
  template< class Info = Dune::GridCheck::IdentityPeriodicInfo >
  static void apply ( const GridView &gridView, const Info &info = {} )
  {
    std::cout << "Checking iterators for higher codimension..." << std::endl;
    Dune::Hybrid::forEach( std::make_index_sequence< GridView::dimension >{}, [ & ]( auto i ){ CheckCodim< i+1 >::apply( gridView, info ); } );
  }
};


// CheckIterators::CheckCodim
// --------------------------

template< class GridView >
template< int codim >
struct CheckIterators< GridView >::CheckCodim
{
  /** \brief check the codim iterator of a grid view, see CheckCodimIterators
   *
   *  \param gridView  the grid view to check
   *  \param info      the periodic information of gridView, see dune/grid/test/periodicmap.hh
   */
  template< class Info >
  static void apply ( const GridView &gridView, const Info &info )
  {
    return CheckCodimIterators< GridView, codim >::apply( gridView, info );
  }
};


// Implementation of CheckCodimIterators
// -------------------------------------

template< class GridView, int codim >
template< class Info >
inline void CheckCodimIterators< GridView, codim, true >
::apply ( const GridView &gridView, const Info &info )
{
  typedef typename GridView::Grid::Traits::LocalIdSet::IdType IdType;
  constexpr bool identity = std::is_same_v< Info, Dune::GridCheck::IdentityPeriodicInfo >;

  const auto &idSet = gridView.grid().localIdSet();
  [[maybe_unused]] const auto &indexSet = gridView.indexSet();

  // periodic copies of the same entity are different entities of the grid view
  // (with different indices), but they share the same id
  [[maybe_unused]] const auto &periodic = info.identification( codim );
  using Key = Dune::GridCheck::EntityKey< GridView >;

  std::map< IdType, int > count;
  // the entities visited, by key; without periodic copies (identity) visiting
  // each id once already implies visiting each entity once, then it stays empty
  [[maybe_unused]] std::map< Key, int > keyCount;

  const auto codimEnd = gridView.template end< codim >();
  for( auto it = gridView.template begin< codim >(); it != codimEnd; ++it )
  {
    ++count[ idSet.id( *it ) ];
    if constexpr( !identity )
      ++keyCount[ Dune::GridCheck::entityKey( indexSet, *it ) ];
  }

  const auto elementEnd = gridView.template end< 0 >();
  for( auto it = gridView.template begin< 0 >(); it != elementEnd; ++it )
  {
    const auto &entity = *it;
    for( std::size_t i = 0; i < entity.subEntities(codim); ++i )
    {
      // each entity is visited exactly once ...
      int copies = 1;
      if constexpr( !identity )
      {
        const Key key = Dune::GridCheck::subEntityKey( indexSet, entity, i, codim );
        if( keyCount[ key ] != 1 )
        {
          std::cerr << "Error: Codim " << codim << " iterator"
                    << " visited entity with index " << key.second
                    << " " << keyCount[ key ] << " times." << std::endl;
          assert( keyCount[ key ] == 1 );
        }
        copies = periodic.members( periodic.classOf( key ) ).size();
      }

      // ... and so is each id, once for each periodic copy on this process
      IdType id = idSet.subId( entity, i, codim );
      if( count[ id ] != copies )
      {
        std::cerr << "Error: Codim " << codim << " iterator"
                  << " visited entity " << id
                  << " " << count[ id ] << " times"
                  << " (expected " << copies << " periodic copies)." << std::endl;
        assert( count[ id ] == copies );
      }
    }
  }

  // check forward iterator semantics
  typedef typename GridView::template Codim<codim>::Entity Entity;
  NoopFunctor<Entity> op;
  if(0 != testForwardIterator(gridView.template begin<codim>(),
                               gridView.template end<codim>(), op))
    DUNE_THROW(Dune::Exception, "Iterator does not fulfill the forward iterator concept");

}



/** \brief check the codim iterators of a grid view
 *
 * For each codimension 1, ..., dimension with entity iterators
 * (Capabilities::hasEntityIterator; otherwise a warning is printed):
 * - each entity (identified by geometry type and index) is visited once,
 * - each local id is visited once for each periodic copy of the entity on
 *   this process (see GridCheck::PeriodicIdentification),
 * - the iterator fulfills the forward iterator concept.
 *
 * Failures of the first two checks are printed on std::cerr and asserted
 * (no effect with NDEBUG); a failure of the forward iterator concept throws
 * a Dune::Exception (DUNE_THROW). This function is not called by gridcheck().
 *
 * With the default info (GridCheck::IdentityPeriodicInfo, a non-periodic
 * grid) the bookkeeping of periodic copies is removed at compile time: each
 * id must be visited once, as without periodic information.
 *
 * \tparam GridView  the grid view type
 * \tparam Info      GridCheck::PeriodicInfo<GridView> or GridCheck::IdentityPeriodicInfo
 *
 * \param gridView  the grid view to check
 * \param info      the periodic information of gridView, see
 *                  dune/grid/test/periodicmap.hh; the classes of periodic
 *                  copies of the codimensions 1, ..., dimension are taken
 *                  from it, so that other checks of the same grid view can
 *                  share them
 *
 * \pre A PeriodicInfo must have been built for gridView (asserted, see
 *      GridCheck::PeriodicInfo::belongsTo()) and must describe its current
 *      state (no adaptation or load balancing since it was built).
 */
template< class GridView, class Info = Dune::GridCheck::IdentityPeriodicInfo >
inline void checkIterators ( const GridView &gridView, const Info &info = {} )
{
  static_assert( Dune::GridCheck::isPeriodicInfoFor< Info, GridView >,
                 "checkIterators: pass a GridCheck::PeriodicInfo<GridView> or a GridCheck::IdentityPeriodicInfo"
                 " (not a PeriodicMap; construct a PeriodicInfo(gridView, periodicMap))" );
  assert( info.belongsTo( gridView ) );
  CheckIterators< GridView >::apply( gridView, info );
}

#endif // DUNE_GRID_TEST_CHECKITERATORS_HH
