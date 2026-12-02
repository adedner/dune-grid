// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
#ifndef DUNE_GRID_TEST_PERIODICMAP_HH
#define DUNE_GRID_TEST_PERIODICMAP_HH

#include <algorithm>
#include <array>
#include <bitset>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/float_cmp.hh>
#include <dune/common/ftraits.hh>
#include <dune/common/hash.hh>
#include <dune/common/hybridutilities.hh>
#include <dune/common/reservedvector.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>
#include <dune/geometry/typeindex.hh>

#include <dune/grid/common/capabilities.hh>
#include <dune/grid/common/exceptions.hh>
#include <dune/grid/common/gridenums.hh>
#include <dune/grid/common/rangegenerators.hh>
#include <dune/grid/test/coordinatetolerance.hh>

/** \file
 *  \brief Description of periodic grids for the grid checks
 *
 *  Some grids store several copies of the same entity, e.g. a periodic
 *  YaspGrid holds copies of the entities at the opposite side of the domain
 *  in its overlap. This also happens on a single process: the "neighbor"
 *  across the periodic boundary is the process itself. Such copies
 *  - have different geometries (they are translated by a period),
 *  - have different indices (each copy is a separate entity of the grid view),
 *  - but have the same (local and global) id, as they represent the same entity.
 *
 *  Many grid checks compare ids with entity positions and therefore need to
 *  know which positions are identified. The test describes this by a
 *  `PeriodicMap`: a function that maps each global coordinate to the unique
 *  representative of its point in the periodic domain. The requirements on
 *  such a map are listed in the documentation of `PeriodicMap`. The checks
 *  derive everything else from it: `PeriodicIdentification` groups the
 *  entities of one codimension of a grid view into classes of copies of the
 *  same entity. `PeriodicInfo` holds a grid view with its map and its
 *  identifications, so that several checks of the same grid view can share
 *  them.
 *
 *  The checks take the periodic information in one of two forms:
 *  - The checks of one grid view (checkIterators(), checkIndexSet(),
 *    checkPartitionType(), check_communication_correctness()) take an optional
 *    periodic info: a `PeriodicInfo` of that grid view, or the default
 *    `IdentityPeriodicInfo`, which describes a non-periodic grid. The
 *    identity is a stateless type that the compiler optimizes away; with it,
 *    the checks cost the same as without periodic information.
 *  - The checks of a whole grid, which need one info per grid view
 *    (gridcheck(), checkIdSet(), checkCommunication()), take an optional
 *    periodic map: a callable such as a `PeriodicMap`, or the default
 *    `IdentityMap`. They construct the info of each grid view with
 *    makePeriodicInfo(), i.e. an `IdentityPeriodicInfo` for the `IdentityMap`.
 *
 *  Two standard periodic maps are provided:
 *  - `periodicBoxMap()`: an axis-aligned box that is periodic in selected
 *    directions, e.g. the domain of a periodic YaspGrid.
 *  - `noPeriodicMap()`: the identity as a `PeriodicMap`. It still works, but
 *    it is a std::function that the checks cannot see through: they build the
 *    classes of copies as for a periodic grid. Prefer the defaults
 *    (`IdentityMap`, `IdentityPeriodicInfo`) for non-periodic grids.
 *
 *  Usage, e.g. for a YaspGrid on [lower,upper] that is periodic in direction 0:
 *  \code
 *  std::bitset<dim> periodic;
 *  periodic[0] = true;
 *  const Dune::GridCheck::PeriodicMap<Grid> periodicMap
 *    = Dune::GridCheck::periodicBoxMap(lower, upper, periodic);
 *  gridcheck(grid, periodicMap);
 *
 *  // the classes of copies of the leaf view, shared by several checks
 *  const Dune::GridCheck::PeriodicInfo leafInfo(grid.leafGridView(), periodicMap);
 *  checkIterators(grid.leafGridView(), leafInfo);
 *  checkPartitionType(grid.leafGridView(), leafInfo);
 *
 *  // a non-periodic grid: no periodic argument
 *  gridcheck(grid);
 *  checkIterators(grid.leafGridView());
 *  \endcode
 *
 *  The map is purely geometric and the same on all processes, but what a
 *  process can conclude from it differs:
 *  - Copies stored on the same process ("local coincidences") occur on a
 *    single process, or in parallel if a process is its own neighbor across a
 *    periodic boundary. They are visible to the local checks (ids, iterators,
 *    index sets, partition types).
 *  - In parallel, the original of a copy in the overlap usually is stored on
 *    another process. The map moves the copy, but there is no local
 *    coincidence. Such identifications can only be verified by communication
 *    (see check_communication_correctness).
 *  Hence, the local checks only compare entities stored on this process:
 *  - checkIterators(), checkIndexSet() and checkPartitionType() use the
 *    classes of `PeriodicIdentification` (same geometry type, mapped center,
 *    and mapped corners).
 *  - checkInjectivity() (called by checkIdSet()) matches the entities of one
 *    level by codimension, geometry type, and mapped center, and requires
 *    equal ids only if one of the matched entities is moved by the map (see
 *    isPeriodicCopy()).
 *  An entity being moved by the map does not imply that its original is
 *  stored on this process; the identity of copies on different processes is
 *  only checked by communication.
 */

namespace Dune {
  namespace GridCheck {

    /** \brief Map a global coordinate to its unique representative in the periodic unit cell
     *
     *  A periodic map describes which global coordinates denote the same point
     *  of a periodic domain: two coordinates x and y denote the same point if
     *  and only if map(x) and map(y) coincide. The grid checks rely on the
     *  following requirements:
     *  - Unique representatives: the map is constant on the coordinates of one
     *    point and maps different points to different representatives.
     *    Coincidence is understood up to the tolerance of coordinateTolerance().
     *  - Idempotence: map(map(x)) == map(x), i.e. a representative is mapped to
     *    itself.
     *  - Defined for every coordinate the grid stores, in particular for the
     *    overlap outside of the periodic unit cell.
     *  - Pointwise and purely geometric: the map is applied to the centers and
     *    to each corner of the entities separately (see EntityPosition). Hence,
     *    the copies of an entity must be mapped point by point onto the same
     *    points. The map must not depend on entities, indices, or the process;
     *    it is the same function on all processes.
     *  - Robust to round-off: coordinates of the same point that differ by
     *    round-off must be mapped to representatives that coincide up to the
     *    tolerance. In particular, points on the "seam" of the unit cell must
     *    be mapped consistently, e.g. a point on the upper boundary onto the
     *    lower boundary (periodicBoxMap() snaps such points).
     *
     *  The map does not need to be a translation or continuous; any
     *  identification of points that satisfies these requirements can be
     *  described. The identity describes a non-periodic grid.
     *
     *  Use in the grid checks:
     *  - checkIdSet() (via gridcheck()): entities with the same id have the same
     *    mapped center; periodic copies on one level have the same id. Only the
     *    copies stored on this process are compared.
     *  - checkIndexSet() (via gridcheck()): the entities with the same local id
     *    are exactly the periodic copies of one entity stored on this process.
     *  - checkIterators() (not called by gridcheck()): each id is visited once
     *    for each periodic copy stored on this process.
     *  - checkPartitionType() (not called by gridcheck()): among the copies on
     *    one process, at most one is an interior entity, and an interior entity
     *    has no border copy.
     *  - checkCommunication(), check_communication_correctness() (not called by
     *    gridcheck()): a copy receives the data of its original; communicating
     *    entities have the same global id.
     *  The classes of copies are built by PeriodicIdentification.
     *
     *  The map must not be empty (a default-constructed std::function). For a
     *  non-periodic grid, omit the periodic argument of the checks (the
     *  defaults IdentityMap and IdentityPeriodicInfo are optimized away);
     *  noPeriodicMap() also works, but is not optimized.
     *
     *  The checks taking a periodic map accept any callable with this
     *  signature (see isPeriodicMapFor); PeriodicMap is the type-erased form,
     *  e.g. to choose the map at run time.
     *
     *  \tparam GridOrGridView a grid or a grid view; only the global coordinate type is used
     *
     *  \see IdentityMap, noPeriodicMap(), periodicBoxMap(), PeriodicIdentification
     */
    template<class GridOrGridView>
    using PeriodicMap = std::function<
      typename GridOrGridView::template Codim<0>::Geometry::GlobalCoordinate(
        typename GridOrGridView::template Codim<0>::Geometry::GlobalCoordinate)>;

    /** \brief The identity map, i.e. the description of a non-periodic grid
     *
     *  The default periodic map of the checks of a whole grid (gridcheck(),
     *  checkIdSet(), checkCommunication()). It is a stateless function object,
     *  not a std::function: the checks recognize its type (makePeriodicInfo()
     *  turns it into an IdentityPeriodicInfo) and the compiler inlines the
     *  calls, so that it costs nothing.
     *
     *  It returns its argument by value (unlike std::identity, which returns
     *  a reference to it), so that the result never refers to a temporary.
     */
    struct IdentityMap
    {
      /** \brief Return x unchanged
       *
       *  \tparam X  the coordinate type
       *  \param x   the coordinate
       *  \return a copy of x
       */
      template<class X>
      constexpr X operator() (const X& x) const { return x; }
    };

    /** \brief The identity as a PeriodicMap, i.e. the description of a non-periodic grid as a std::function
     *
     *  The checks behave with it as without periodic information, but they
     *  cannot see through the std::function: a PeriodicInfo with this map
     *  builds the classes of copies as for a periodic map (then two entities
     *  of the grid view with the same geometry would form one class, whereas
     *  IdentityPeriodicInfo makes each entity a class of its own). Prefer the
     *  defaults of the checks (IdentityMap, IdentityPeriodicInfo), which are
     *  optimized away.
     *
     *  \tparam GridOrGridView  a grid or a grid view; only the global coordinate type is used
     *  \return a PeriodicMap that returns its argument unchanged
     *
     *  \see PeriodicMap, IdentityMap
     */
    template<class GridOrGridView>
    PeriodicMap<GridOrGridView> noPeriodicMap ()
    {
      return IdentityMap{};
    }

    /** \brief The key of an entity of a grid view: global geometry type index and index
     *
     *  The index is unique only within a geometry type, hence the key also
     *  contains the type, as its GlobalGeometryTypeIndex (not the
     *  GeometryType itself: GeometryTypes that compare equal can still differ
     *  in their topology id, and std::pair compares them via the id).
     *
     *  Keys are used instead of ids to tell periodic copies apart: copies are
     *  different entities of the grid view with different indices, but the
     *  same id.
     *
     *  \tparam GridView  the grid view type
     */
    template<class GridView>
    using EntityKey = std::pair<std::size_t, typename GridView::IndexSet::IndexType>;

    /** \brief The key (geometry type and index) of an entity, see EntityKey
     *
     *  \param indexSet  the index set of the grid view
     *  \param entity    an entity contained in indexSet
     *  \return the key, an EntityKey of the grid view of indexSet
     */
    template<class IndexSet, class Entity>
    std::pair<std::size_t, typename IndexSet::IndexType> entityKey (const IndexSet& indexSet, const Entity& entity)
    {
      return { GlobalGeometryTypeIndex::index(entity.type()), indexSet.index(entity) };
    }

    /** \brief The key (geometry type and index) of a subentity of an element, see EntityKey
     *
     *  The geometry type is taken from the reference element, so the
     *  subentity is not constructed.
     *
     *  \param indexSet  the index set of the grid view
     *  \param element   an element contained in indexSet
     *  \param i         number of the subentity within the element
     *  \param codim     codimension of the subentity
     *  \return the key, an EntityKey of the grid view of indexSet
     */
    template<class IndexSet, class Element>
    std::pair<std::size_t, typename IndexSet::IndexType> subEntityKey (const IndexSet& indexSet, const Element& element,
                                                                     int i, int codim)
    {
      using ctype = typename Element::Geometry::ctype;
      const auto type = referenceElement<ctype, Element::mydimension>(element.type()).type(i, codim);
      return { GlobalGeometryTypeIndex::index(type), indexSet.subIndex(element, i, codim) };
    }

    /** \brief Container of points with associated values, searched up to an absolute tolerance
     *
     *  Periodic maps subtract periods, so representatives of the same point
     *  differ by round-off. Hence, points must be compared up to an absolute
     *  tolerance, see coordinateTolerance(). Approximate equality is not
     *  transitive, and no ordering derived from it (e.g. a lexicographic order
     *  that treats approximately equal components as equal) is a strict weak
     *  ordering, not even for well-separated points. Therefore, it cannot be
     *  used as comparator of std::map or std::sort.
     *
     *  Instead, the points are sorted into buckets: a point x belongs to the
     *  cell q of a regular grid of width w = widthFactor*tolerance, with
     *  q_i = floor(x_i / w). Cells are integer tuples, which can be compared
     *  and hashed exactly; the buckets are kept in a hash map indexed by the
     *  cell (no ordering of the cells is needed). A query compares the
     *  candidates with coordinatesEqual() and an additional predicate only.
     *
     *  Which cells are searched: let y be a stored point that equals the query
     *  point x up to the tolerance t, i.e. |y_i - x_i| <= t for each component
     *  i. Since w >= 2t, the cell of y differs from the cell q of x by at most
     *  one in each component, and by -1 only if x_i is within t of the lower
     *  boundary q_i*w of its cell, by +1 only if x_i is within t of the upper
     *  boundary (q_i+1)*w. Hence, in each component the offset 0 is searched,
     *  the offset -1 only if x_i - q_i*w <= 2t, and the offset +1 only if
     *  (q_i+1)*w - x_i <= 2t; the searched cells are the product of these
     *  offsets. The margin 2t instead of t covers the round-off in computing
     *  x_i/w, q_i*w, and the distances; it is safe as long as these errors
     *  (about machine epsilon times |x_i|) are below t, which holds for the
     *  tolerance of coordinateTolerance() (sqrt(epsilon) times the diameter of
     *  the domain). A larger margin only searches more cells. For t = 0 (exact
     *  comparison), equal points have equal cells, and the neighbors are only
     *  searched for points on a cell boundary, which is harmless.
     *
     *  Choice of the width: the probability that a query point is within 2t of
     *  a cell boundary is about 4/widthFactor per component; with
     *  widthFactor = 1024, a query usually searches a single cell, i.e. it
     *  costs one hash lookup plus the comparisons with the points of that
     *  cell. The width should stay far below the distance of distinct points,
     *  otherwise the cells get crowded (the results stay correct, only the
     *  queries become slower); for coordinateTolerance(), w is about
     *  1.5e-5 times the diameter of the domain. An insertion costs one hash
     *  lookup (amortized).
     *
     *  \tparam Coordinate  coordinate type (a FieldVector)
     *  \tparam Value       value stored with each point
     */
    template<class Coordinate, class Value>
    class ApproximatePointMap
    {
      static constexpr int n = Coordinate::dimension;
      using Cell = std::array<long long, n>;

      // hash of a cell, combining the hashes of its components
      struct CellHash
      {
        std::size_t operator() (const Cell& cell) const
        {
          return hash_range(cell.begin(), cell.end());
        }
      };

    public:
      //! the field type of Coordinate, the type of the tolerance
      using Field = typename FieldTraits<Coordinate>::field_type;

      //! the width of the cells in multiples of the tolerance; must be at least 2
      static constexpr int widthFactor = 1024;
      static_assert(widthFactor >= 2, "the cells must be at least twice as wide as the tolerance");

      /** \brief Construct an empty container
       *
       *  \param tolerance  absolute tolerance, see coordinateTolerance()
       *
       *  \pre tolerance >= 0. A tolerance of 0 means an exact comparison of the
       *       points; then the cells have width 1.
       */
      explicit ApproximatePointMap (Field tolerance)
        : tolerance_(tolerance), width_(widthFactor*tolerance)
      {
        // any width >= 2*tolerance finds all points within the tolerance; a
        // zero tolerance means an exact comparison
        if (!(width_ > 0))
          width_ = 1;
      }

      /** \brief Find a stored point that equals x up to the tolerance and whose value satisfies pred
       *
       *  If several stored points match, the first one in search order is
       *  returned (the searched cells in a fixed order, the points of a cell
       *  in the order of insertion).
       *
       *  \tparam Predicate  callable with a `const Value&`, returning a value convertible to bool
       *
       *  \param x     the query point
       *  \param pred  predicate on the stored values, e.g. a further comparison
       *  \returns a pointer to the value of such a point, or nullptr if there is
       *           none; it is invalidated by the next call of insert()
       */
      template<class Predicate>
      Value* find (const Coordinate& x, Predicate&& pred)
      {
        using std::floor;
        // the cell of x and, per component, the range [lower, upper] of the
        // offsets to search (see the class documentation)
        const Field margin = 2*tolerance_;
        Cell cell, lower, upper;
        for (int i = 0; i < n; ++i)
        {
          const Field q = floor(x[i] / width_);
          cell[i] = static_cast<long long>(q);
          lower[i] = (x[i] - q*width_ <= margin) ? -1 : 0;
          upper[i] = ((q+1)*width_ - x[i] <= margin) ? 1 : 0;
        }

        // enumerate the offsets, component 0 fastest
        Cell offset = lower;
        while (true)
        {
          Cell neighbor;
          for (int i = 0; i < n; ++i)
            neighbor[i] = cell[i] + offset[i];
          const auto bucket = buckets_.find(neighbor);
          if (bucket != buckets_.end())
            for (auto& [point, value] : bucket->second)
              if (coordinatesEqual(point, x, tolerance_) && pred(std::as_const(value)))
                return &value;

          int i = 0;
          for (; i < n && offset[i] == upper[i]; ++i)
            offset[i] = lower[i];
          if (i == n)
            return nullptr;
          ++offset[i];
        }
      }

      /** \brief Insert the point x with the given value (equal points are not merged)
       *
       *  \param x      the point
       *  \param value  the value stored with x
       */
      void insert (const Coordinate& x, Value value)
      {
        buckets_[cellOf(x)].emplace_back(x, std::move(value));
      }

    private:
      Cell cellOf (const Coordinate& x) const
      {
        using std::floor;
        Cell cell;
        for (int i = 0; i < n; ++i)
          cell[i] = static_cast<long long>(floor(x[i] / width_));
        return cell;
      }

      Field tolerance_;
      Field width_;
      std::unordered_map<Cell, std::vector<std::pair<Coordinate, Value>>, CellHash> buckets_;
    };

    /** \brief Whether the map moves the point x, i.e. whether x is a periodic copy
     *
     *  The point is moved if map(x) and x differ by more than the tolerance
     *  (see coordinatesEqual()). A moved point is a copy of the point map(x),
     *  but this does not imply that the original is stored on this process.
     *
     *  \tparam Map         type of the periodic map, callable with a Coordinate
     *  \tparam Coordinate  global coordinate type
     *
     *  \param periodicMap  the periodic map, see PeriodicMap
     *  \param x            the point
     *  \param tolerance    absolute tolerance, see coordinateTolerance()
     *  \return whether periodicMap(x) differs from x
     */
    template<class Map, class Coordinate>
    bool isPeriodicCopy (const Map& periodicMap, const Coordinate& x,
                         typename FloatCmp::EpsilonType<Coordinate>::Type tolerance)
    {
      return !coordinatesEqual(periodicMap(x), x, tolerance);
    }

    /** \brief Periodic map for an axis-aligned box [lower,upper)
     *
     *  In each direction with `periodic[i] == true` the coordinate is mapped
     *  into the half-open interval [lower[i],upper[i]) by subtracting a
     *  multiple of the length upper[i]-lower[i]; the other directions are not
     *  changed. Points on the upper boundary, up to a tolerance of
     *  relativeCoordinateTolerance() (in the field type of Coordinate) times
     *  the length of the box, are mapped to the lower boundary, so that both
     *  sides of the seam have the same representative (see also
     *  coordinateTolerance()).
     *
     *  The returned std::function converts to PeriodicMap<Grid> if Coordinate
     *  is the global coordinate type of the grid. For an example see
     *  yaspPeriodicMap() in dune/grid/test/yasp/test-yaspgrid.hh.
     *
     *  \tparam Coordinate  global coordinate type (a FieldVector)
     *  \tparam dim         size of the bitset; must equal the number of components of Coordinate
     *
     *  \param lower     lower left corner of the box
     *  \param upper     upper right corner of the box
     *  \param periodic  the directions in which the box is periodic
     *  \return the periodic map (a copy of lower, upper, and periodic is stored)
     *
     *  \pre upper[i] > lower[i] for each periodic direction i
     *
     *  \see PeriodicMap
     */
    template<class Coordinate, std::size_t dim>
    std::function<Coordinate(Coordinate)> periodicBoxMap (const Coordinate& lower, const Coordinate& upper,
                                                          std::bitset<dim> periodic)
    {
      using Field = typename FieldTraits<Coordinate>::field_type;
      const Field relTol = relativeCoordinateTolerance<Field>();
      return [=](Coordinate x) {
        using std::floor;
        for (std::size_t i = 0; i < dim; ++i)
        {
          if (!periodic[i])
            continue;
          const auto length = upper[i] - lower[i];
          auto t = (x[i] - lower[i]) / length;
          t -= floor(t);
          x[i] = lower[i] + t*length;
          // snap round-off at the upper boundary to the lower boundary
          if (coordinatesEqual(x[i], upper[i], relTol*length))
            x[i] = lower[i];
        }
        return x;
      };
    }

    /** \brief Position of an entity up to the periodic map: geometry type, mapped center, and mapped corners
     *
     *  Periodic copies of an entity have the same position. Neither the center
     *  nor the corners alone identify an entity:
     *  - different entities can share their center, e.g. a coarse face and the
     *    middle child of the refined face of its neighbor in a nonconforming
     *    leaf view,
     *  - different entities can share their set of mapped corners, e.g. the two
     *    cells of a grid with two cells in a periodic direction.
     *
     *  The corners are compared as sets (see equals()), so that the position
     *  does not depend on the numbering of the corners of the element the
     *  entity is taken from.
     *
     *  \tparam Coordinate  global coordinate type
     *  \tparam dim         dimension of the grid (bounds the number of corners by 2^dim)
     */
    template<class Coordinate, int dim>
    class EntityPosition
    {
    public:
      using Corners = ReservedVector<Coordinate, (1 << dim)>;
      //! the field type of Coordinate, the type of the tolerance
      using Field = typename FieldTraits<Coordinate>::field_type;

      /** \brief construct from the mapped center and the mapped corners
       *
       *  \param type     global geometry type index (GlobalGeometryTypeIndex)
       *  \param center   the mapped center
       *  \param corners  the mapped corners, in any order
       */
      EntityPosition (std::size_t type, const Coordinate& center, const Corners& corners)
        : type_(type), center_(center), corners_(corners)
      {}

      //! the global geometry type index (GlobalGeometryTypeIndex) of the entity
      std::size_t type () const { return type_; }
      //! the mapped center
      const Coordinate& center () const { return center_; }
      //! the mapped corners, in the order given to the constructor
      const Corners& corners () const { return corners_; }

      /** \brief Whether two positions are equal up to the tolerance
       *
       *  Positions are equal if they have the same type, their centers are
       *  equal, and their sets of corners are equal, i.e. they have the same
       *  number of corners and each corner of one position equals some corner
       *  of the other one (checked in both directions). Coordinates are
       *  compared with coordinatesEqual().
       *
       *  \param other      the position to compare with
       *  \param tolerance  absolute tolerance, see coordinateTolerance()
       *  \return whether this position and other are equal
       */
      bool equals (const EntityPosition& other, Field tolerance) const
      {
        if (type_ != other.type_ || corners_.size() != other.corners_.size()
            || !coordinatesEqual(center_, other.center_, tolerance))
          return false;
        return containsCorners(other, tolerance) && other.containsCorners(*this, tolerance);
      }

    private:
      // whether each corner of other equals some corner of this position
      bool containsCorners (const EntityPosition& other, Field tolerance) const
      {
        return std::all_of(other.corners_.begin(), other.corners_.end(), [&](const Coordinate& x) {
          return std::any_of(corners_.begin(), corners_.end(), [&](const Coordinate& y) {
            return coordinatesEqual(x, y, tolerance);
          });
        });
      }

      std::size_t type_;
      Coordinate center_;
      Corners corners_;
    };

    /** \brief Group the entities of one codimension of a grid view into classes of local periodic copies
     *
     *  Entities are identified by their EntityKey, i.e. their geometry type
     *  and their index in the index set of the grid view (this works for all
     *  grid views, a mapper would require a copy-assignable grid view); the
     *  checks compute the keys with entityKey() and subEntityKey(). Two
     *  entities belong to the
     *  same class if they have the same EntityPosition, i.e., the same geometry
     *  type, and their centers and their corners are mapped to the same points
     *  by the periodic map. For the identity map, each class consists of a
     *  single entity unless the grid view contains two entities with the same
     *  geometry.
     *
     *  Only entities stored on this process are considered. A class with more
     *  than one member is a local coincidence. In parallel, the original of a
     *  copy is usually stored on another process, then the class of the copy
     *  has a single member.
     *
     *  Ghost entities are not identified: each ghost entity is a class of its
     *  own. Ghosts are virtual copies of entities of other processes with less
     *  consistency requirements; e.g., ALUGrid may store the same remote
     *  element (and its faces) several times as ghost, with different indices
     *  and ids. The grid interface does not forbid this. Ghosts are detected by
     *  the partition type of the subentity, which requires entities of the
     *  codimension (Capabilities::hasEntity); for other codimensions, ghost
     *  subentities are not detected and are grouped like all other entities.
     *
     *  Cost: the entities are visited once per element containing them; each
     *  visit costs an expected O(1) hash lookup. Each new entity costs the
     *  evaluation of the periodic map at its center and corners and one query
     *  of an ApproximatePointMap. The class of an entity is stored in a hash
     *  map (classOf() costs an expected O(1)). The classes are numbered in the
     *  order of their first member in the element traversal of the grid view.
     *
     *  The identification stores no reference to the grid view; it describes
     *  the grid view at the time of construction (the keys are indices) and
     *  must not be used after the grid view changed.
     *
     *  For a non-periodic grid, IdentityIdentification has the same interface
     *  (except size()) and costs nothing.
     *
     *  \tparam GridView  the grid view whose entities are grouped
     */
    template<class GridView>
    class PeriodicIdentification
    {
      // hash of a Key, combining the hashes of its components
      struct KeyHash
      {
        std::size_t operator() (const std::pair<std::size_t, typename GridView::IndexSet::IndexType>& key) const
        {
          std::size_t seed = 0;
          hash_combine(seed, key.first);
          hash_combine(seed, key.second);
          return seed;
        }
      };

    public:
      //! the key of an entity: global geometry type index and index, see EntityKey
      using Key = EntityKey<GridView>;
      //! the global coordinate type of the grid view
      using Coordinate = typename GridView::template Codim<0>::Geometry::GlobalCoordinate;

      /** \brief Build the classes of the entities of one codimension
       *
       *  Visits all elements of the grid view, see the class documentation
       *  for the cost.
       *
       *  \param gridView     the grid view; it is not stored
       *  \param codim        the codimension of the entities to group, in [0, GridView::dimension]
       *  \param periodicMap  the periodic map, see PeriodicMap
       */
      PeriodicIdentification (const GridView& gridView, int codim, const PeriodicMap<GridView>& periodicMap)
      {
        constexpr int dim = GridView::dimension;
        const auto& indexSet = gridView.indexSet();
        const auto tolerance = coordinateTolerance(gridView);

        // group the entities by their position up to the periodic map,
        // searching the groups by the mapped center
        using Position = EntityPosition<Coordinate, dim>;
        std::vector<std::vector<Key>> groups;
        std::vector<Position> groupPositions;
        ApproximatePointMap<Coordinate, std::size_t> groupIds(tolerance);
        std::unordered_set<Key, KeyHash> seen;
        seen.reserve(indexSet.size(codim));
        classOf_.reserve(indexSet.size(codim));

        for (const auto& element : elements(gridView))
        {
          const auto& geometry = element.geometry();
          const auto refElement = referenceElement<typename GridView::ctype, dim>(element.type());
          for (int i = 0; i < refElement.size(codim); ++i)
          {
            const Key key = subEntityKey(indexSet, element, i, codim);
            if (!seen.insert(key).second)
              continue;

            // ghost entities are not identified, see the class documentation
            if (subPartitionType(element, i, codim) == GhostEntity)
            {
              addClass({ key });
              continue;
            }

            typename Position::Corners corners;
            for (int j = 0; j < refElement.size(i, codim, dim); ++j)
              corners.push_back(periodicMap(geometry.corner(refElement.subEntity(i, codim, j, dim))));
            const Position position(key.first, periodicMap(geometry.global(refElement.position(i, codim))),
                                    corners);

            const std::size_t* groupId = groupIds.find(position.center(), [&](std::size_t g) {
              return groupPositions[g].equals(position, tolerance);
            });
            if (groupId)
              groups[*groupId].push_back(key);
            else
            {
              groupIds.insert(position.center(), groups.size());
              groupPositions.push_back(position);
              groups.push_back({ key });
            }
          }
        }

        members_.reserve(members_.size() + groups.size());
        for (auto& group : groups)
          addClass(std::move(group));
      }

      //! the number of classes
      std::size_t size () const { return members_.size(); }

      /** \brief the class of the entity with the given key
       *
       *  \param key  the key of an entity of the grid view and codimension, see entityKey() and subEntityKey()
       *  \return the class, in [0, size())
       *  \throws std::out_of_range if key is not the key of an entity of the grid view and codimension
       */
      std::size_t classOf (const Key& key) const { return classOf_.at(key); }

      /** \brief the keys of all entities in a class
       *
       *  \param classId  the class, in [0, size()), e.g. returned by classOf()
       *  \return the keys; the reference is valid as long as this object
       */
      const std::vector<Key>& members (std::size_t classId) const { return members_[classId]; }

      //! whether some class has more than one member, i.e. this process stores several copies of an entity
      bool hasCoincidences () const { return hasCoincidences_; }

    private:
      // the partition type of a subentity of an element, for a codim given at run time
      template<class Element>
      static PartitionType subPartitionType (const Element& element, int i, int codim)
      {
        PartitionType partitionType = InteriorEntity;
        Hybrid::switchCases(std::make_index_sequence<GridView::dimension+1>{}, codim, [&](auto cd) {
          if constexpr (Capabilities::hasEntity<typename GridView::Grid, cd>::v)
            partitionType = element.template subEntity<cd>(i).partitionType();
        });
        return partitionType;
      }

      void addClass (std::vector<Key> keys)
      {
        for (const auto& key : keys)
          classOf_[key] = members_.size();
        hasCoincidences_ = hasCoincidences_ || (keys.size() > 1);
        members_.push_back(std::move(keys));
      }

      std::unordered_map<Key, std::size_t, KeyHash> classOf_;
      std::vector<std::vector<Key>> members_;
      bool hasCoincidences_ = false;
    };

    /** \brief The periodic information of one grid view, shared by several checks
     *
     *  Holds a grid view, its periodic map, and the PeriodicIdentification of
     *  each codimension c with entities or entity iterators
     *  (Capabilities::hasEntity or Capabilities::hasEntityIterator), which are
     *  built in the constructor. Construction cost: one pass over the
     *  elements of the grid view per such codimension (see
     *  PeriodicIdentification); this is one of the most expensive parts of
     *  the periodic checks. The checks of a grid view that need the identifications
     *  (checkIterators(), checkIndexSet(), checkPartitionType(),
     *  check_communication_correctness()) therefore take an optional info, so
     *  that several checks of the same grid view share them. For a
     *  non-periodic grid, omit the info: the default IdentityPeriodicInfo
     *  costs nothing.
     *
     *  Usage:
     *  \code
     *  const auto gridView = grid.leafGridView();
     *  const Dune::GridCheck::PeriodicInfo info(gridView, periodicMap);
     *  checkIterators(gridView, info);
     *  Dune::GridCheck::check_communication_correctness(gridView, info);
     *  checkPartitionType(gridView, info);
     *  \endcode
     *
     *  Validity and lifetime:
     *  - The identifications describe the grid view at the time they are
     *    built. The info must not be used after the grid view or its index set
     *    changed, e.g. by globalRefine(), adapt(), or loadBalance(); create a new
     *    info for the changed grid view instead.
     *  - The info belongs to its grid view: a check that gets a grid view and
     *    an info asserts (see belongsTo()) that the info was built for that
     *    grid view.
     *  - The grid view and the periodic map are stored by value; the grid must
     *    outlive the info. The info is neither copyable nor movable (copies
     *    would duplicate the identifications); return it from a function by
     *    guaranteed copy elision, see makePeriodicInfo().
     *  - After construction the info is immutable; concurrent const access
     *    is safe.
     *
     *  \tparam GridView  the grid view type
     *
     *  \see IdentityPeriodicInfo, makePeriodicInfo()
     */
    template<class GridView>
    class PeriodicInfo
    {
    public:
      //! the type of the classes of periodic copies of one codimension
      using Identification = PeriodicIdentification<GridView>;

      /** \brief Store the grid view and the periodic map, and build the identifications
       *
       *  Builds the PeriodicIdentification of each codimension c with
       *  Capabilities::hasEntity<Grid,c> or Capabilities::hasEntityIterator<Grid,c>,
       *  i.e. one pass over the elements of the grid view per such codimension.
       *
       *  \param gridView     the grid view; a copy is stored, the grid must outlive the info
       *  \param periodicMap  the periodic map, see PeriodicMap; a copy is stored.
       *                      For a non-periodic grid use IdentityPeriodicInfo instead.
       */
      PeriodicInfo (const GridView& gridView, PeriodicMap<GridView> periodicMap)
        : gridView_(gridView), periodicMap_(std::move(periodicMap))
      {
        using Grid = typename GridView::Grid;
        Hybrid::forEach(std::make_index_sequence<GridView::dimension+1>{}, [&](auto codim) {
          if constexpr (Capabilities::hasEntity<Grid, codim>::v || Capabilities::hasEntityIterator<Grid, codim>::v)
            identifications_[codim] = std::make_unique<const Identification>(gridView_, codim, periodicMap_);
        });
      }

      PeriodicInfo (const PeriodicInfo&) = delete;
      PeriodicInfo& operator= (const PeriodicInfo&) = delete;

      //! the grid view
      const GridView& gridView () const { return gridView_; }

      /** \brief Whether this info was built for the given grid view
       *
       *  Compares the addresses of the index sets: two grid views with the
       *  same index set object have the same entities and indices. (Grid views
       *  that store their index set by value would never match a copy; the
       *  grid views of the grids in dune-grid return the index set of the
       *  grid.)
       *
       *  \param gridView  a grid view
       *  \return whether gridView has the index set of the stored grid view
       */
      bool belongsTo (const GridView& gridView) const
      {
        return &gridView.indexSet() == &gridView_.indexSet();
      }

      //! the periodic map, see PeriodicMap
      const PeriodicMap<GridView>& periodicMap () const { return periodicMap_; }

      /** \brief The classes of periodic copies of the entities of one codimension
       *
       *  The identification was built in the constructor; this is a plain
       *  const access.
       *
       *  \param codim  the codimension, in [0, GridView::dimension], with
       *                Capabilities::hasEntity or Capabilities::hasEntityIterator
       *  \return the identification; valid as long as this info
       *  \throws GridError (DUNE_THROW) if codim is out of range or no
       *          identification was built for it (the grid has neither
       *          entities nor entity iterators of this codimension)
       */
      const Identification& identification (int codim) const
      {
        if (codim < 0 || codim > GridView::dimension || !identifications_[codim])
          DUNE_THROW(GridError, "PeriodicInfo::identification: no identification of codimension " << codim
                     << " (the grid has neither entities nor entity iterators of this codimension,"
                     << " or the codimension is out of range)");
        return *identifications_[codim];
      }

    private:
      GridView gridView_;
      PeriodicMap<GridView> periodicMap_;
      std::array<std::unique_ptr<const Identification>, GridView::dimension+1> identifications_;
    };

    /** \brief The classes of periodic copies of a non-periodic grid: every entity is a class of its own
     *
     *  Stateless counterpart of PeriodicIdentification with the same member
     *  functions except size(): a class is represented by the key of its
     *  only member (see EntityKey), so classOf() returns the key itself and
     *  members() a range with this key. hasCoincidences() is a constant
     *  expression (false), so that the checks can skip the bookkeeping of
     *  periodic copies at compile time (`if constexpr`).
     *
     *  Unlike a PeriodicIdentification with the identity map, two different
     *  entities with the same geometry are not grouped.
     */
    struct IdentityIdentification
    {
      /** \brief the class of the entity with the given key: the key itself
       *
       *  \param key  the key of an entity, see entityKey() and subEntityKey()
       *  \return key
       */
      template<class Key>
      static constexpr Key classOf (const Key& key) { return key; }

      /** \brief the keys of all entities in a class: the key of the class
       *
       *  \param classId  a class, as returned by classOf()
       *  \return an array holding classId (by value)
       */
      template<class Key>
      static constexpr std::array<Key, 1> members (const Key& classId) { return {{ classId }}; }

      //! no class has more than one member
      static constexpr bool hasCoincidences () { return false; }
    };

    /** \brief The periodic information of a non-periodic grid view, the default of the checks of a grid view
     *
     *  Stateless and default-constructible counterpart of PeriodicInfo: the
     *  map is the identity (IdentityMap) and every entity is its own class of
     *  copies (IdentityIdentification). It stores no grid view, so it can be
     *  the default argument `info = {}` of a check that takes the grid view as
     *  another argument, and it belongs to every grid view.
     *
     *  What is optimized away: all member functions are static constexpr and
     *  return empty objects, the checks select the non-periodic code paths
     *  with `if constexpr` on the type, and IdentityMap is inlined. Hence the
     *  checks cost the same as without periodic information: no
     *  identification is built and no map is evaluated through a
     *  std::function.
     */
    struct IdentityPeriodicInfo
    {
      //! the type of the classes of periodic copies of one codimension
      using Identification = IdentityIdentification;

      //! the periodic map: the identity
      static constexpr IdentityMap periodicMap () { return {}; }

      /** \brief The classes of periodic copies of one codimension: every entity is its own class
       *
       *  \param codim  the codimension (unused)
       *  \return an IdentityIdentification (by value; it is empty)
       */
      static constexpr Identification identification ([[maybe_unused]] int codim) { return {}; }

      /** \brief Whether this info was built for the given grid view: always true
       *
       *  \param gridView  a grid view (unused)
       */
      template<class GridView>
      static constexpr bool belongsTo ([[maybe_unused]] const GridView& gridView) { return true; }
    };

    /** \brief Whether Info is a periodic info for GridView, i.e. PeriodicInfo<GridView> or IdentityPeriodicInfo
     *
     *  The checks of a grid view assert this statically, so that passing a
     *  periodic map instead of an info gives a readable error.
     *
     *  \tparam Info      the type to test
     *  \tparam GridView  the grid view type
     */
    template<class Info, class GridView>
    inline constexpr bool isPeriodicInfoFor
      = std::is_same_v<Info, IdentityPeriodicInfo> || std::is_same_v<Info, PeriodicInfo<GridView>>;

    /** \brief Whether Map can be used as periodic map of the grid or grid view GridOrGridView
     *
     *  True if Map is callable with a global coordinate and returns a type
     *  convertible to it, e.g. IdentityMap, PeriodicMap, or the result of
     *  periodicBoxMap(). The checks of a whole grid assert this statically,
     *  so that passing a periodic info instead of a map gives a readable error.
     *
     *  \tparam Map             the type to test
     *  \tparam GridOrGridView  a grid or a grid view; only the global coordinate type is used
     */
    template<class Map, class GridOrGridView>
    inline constexpr bool isPeriodicMapFor
      = std::is_invocable_r_v<typename GridOrGridView::template Codim<0>::Geometry::GlobalCoordinate, const Map&,
                              const typename GridOrGridView::template Codim<0>::Geometry::GlobalCoordinate&>;

    /** \brief Construct the periodic info of a grid view from a periodic map
     *
     *  Used by the checks of a whole grid, which need one info per grid view.
     *
     *  \tparam GridView  the grid view type
     *  \tparam Map       the type of the periodic map, see isPeriodicMapFor
     *
     *  \param gridView     the grid view
     *  \param periodicMap  the periodic map
     *  \return an IdentityPeriodicInfo if Map is IdentityMap (nothing is
     *          stored, gridView is not used), otherwise a
     *          PeriodicInfo<GridView>(gridView, periodicMap), returned by
     *          guaranteed copy elision (`const auto info = makePeriodicInfo(...)`)
     */
    template<class GridView, class Map>
    auto makePeriodicInfo ([[maybe_unused]] const GridView& gridView, [[maybe_unused]] const Map& periodicMap)
    {
      static_assert(isPeriodicMapFor<Map, GridView>,
                    "makePeriodicInfo: the second argument must be a periodic map (e.g. a GridCheck::PeriodicMap)");
      if constexpr (std::is_same_v<Map, IdentityMap>)
        return IdentityPeriodicInfo{};
      else
        return PeriodicInfo<GridView>(gridView, periodicMap);
    }

  } // end namespace GridCheck
} // end namespace Dune

#endif // DUNE_GRID_TEST_PERIODICMAP_HH
