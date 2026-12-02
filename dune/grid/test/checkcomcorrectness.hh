// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
#ifndef DUNE_GRID_TEST_CHECKCOMMCORRECTNESS_HH
#define DUNE_GRID_TEST_CHECKCOMMCORRECTNESS_HH

#include <cassert>
#include <functional>
#include <iostream>
#include <fstream>
#include <sstream>
#include <type_traits>
#include <unordered_set>
#include <unordered_map>

#include <dune/common/hash.hh>
#include <dune/geometry/dimension.hh>
#include <dune/grid/common/capabilities.hh>
#include <dune/grid/common/datahandleif.hh>
#include <dune/grid/common/gridenums.hh>
#include <dune/grid/common/mcmgmapper.hh>
#include <dune/grid/test/coordinatetolerance.hh>
#include <dune/grid/test/periodicmap.hh>

namespace Dune {

  std::size_t hash_value(const PartitionType& pt)
  {
    return static_cast<std::size_t>(pt);
  }

}

DUNE_DEFINE_HASH(DUNE_HASH_TEMPLATE_ARGS(),DUNE_HASH_TYPE(Dune::PartitionType))

namespace Dune {

  namespace GridCheck {

      struct SymmetryVerifyingDataHandle
        : public Dune::CommDataHandleIF<SymmetryVerifyingDataHandle,std::size_t>
      {

        bool contains(int /* dim */, int codim) const
        {
          return codim == _codim;
        }

        bool fixedSize(int /* dim */, int /* codim */) const
        {
          return _fixed_size;
        }

        template<typename E>
        std::size_t size(const E&) const
        {
          return _writes_per_cell;
        }

        template<typename Buf, typename E>
        void gather(Buf& buf, const E&) const
        {
          for (std::size_t i = 0; i < _writes_per_cell; ++i)
            buf.write(std::size_t(42));
          _writes += _writes_per_cell;
        }

        template<typename Buf, typename E>
        void scatter(Buf& buf, const E&, std::size_t n) const
        {
          assert(_writes_per_cell == n);
          for (std::size_t i = 0; i < _writes_per_cell; ++i)
            {
              std::size_t tmp = 0;
              buf.read(tmp);
              assert(tmp == 42);
            }
          _reads += _writes_per_cell;
        }

        SymmetryVerifyingDataHandle(int codim, bool fixed_size, std::size_t writes_per_cell)
          : _codim(codim)
          , _fixed_size(fixed_size)
          , _writes_per_cell(writes_per_cell)
          , _reads(0)
          , _writes(0)
        {}

        const int _codim;
        const bool _fixed_size;
        const std::size_t _writes_per_cell;
        mutable std::size_t _reads;
        mutable std::size_t _writes;

      };

      struct CodimLayout
      {

        bool operator()(Dune::GeometryType gt, int dim) const
        {
          return (static_cast< int >( gt.dim() ) == dim - _codim);
        }

        int _codim;

      };

      /** \brief Verify that communicating entities have the same global id
       *
       * The sender writes the hash of the global id of the entity, the receiver
       * compares it with the hash of the global id of its own entity. In
       * parallel this includes periodic copies whose original is stored on
       * another process, which the local checks cannot see. Only hashes are
       * compared, so a hash collision could hide a mismatch.
       *
       * check_communication_correctness() uses it with the
       * InteriorBorder_All_Interface, in forward and backward direction.
       * Mismatches are printed on std::cerr and counted in _errors; the caller
       * has to check _errors.
       *
       * \tparam GV  the grid view type
       */
      template<typename GV>
      struct IdVerifyingDataHandle
        : public Dune::CommDataHandleIF<IdVerifyingDataHandle<GV>, std::size_t>
      {
        using IdType = typename GV::Grid::GlobalIdSet::IdType;

        bool contains(int /* dim */, int codim) const
        {
          return codim == _codim;
        }

        bool fixedSize(int /* dim */, int /* codim */) const
        {
          return true;
        }

        template<typename E>
        std::size_t size(const E&) const
        {
          return 1;
        }

        template<typename Buf, typename E>
        void gather(Buf& buf, const E& e) const
        {
          buf.write(std::hash<IdType>{}(_gv.grid().globalIdSet().id(e)));
        }

        template<typename Buf, typename E>
        void scatter(Buf& buf, const E& e, std::size_t /* n */)
        {
          std::size_t hash = 0;
          buf.read(hash);
          if (hash != std::hash<IdType>{}(_gv.grid().globalIdSet().id(e)))
          {
            std::cerr << "[" << _gv.comm().rank() << "] Error: received a different global id for codim "
                      << _codim << " entity at " << e.geometry().center() << std::endl;
            ++_errors;
          }
        }

        /** \brief construct the data handle
         *
         * \param gv     the grid view to communicate on
         * \param codim  the codimension of the communicated entities
         */
        IdVerifyingDataHandle(GV gv, int codim)
          : _gv(gv), _codim(codim)
        {}

        GV _gv;
        const int _codim;
        //! the number of received ids that differ from the own id
        std::size_t _errors = 0;
      };

      /** \brief Communicates the (mapped) entity centers and checks partition types, centers and the numbers of writes and reads
       *
       * \tparam GV   the grid view type
       * \tparam Map  the type of the periodic map, see PeriodicMap; the default
       *              IdentityMap (a non-periodic grid) is inlined
       */
      template<typename GV, typename Map = IdentityMap>
      struct CommunicationTestDataHandle
        : public Dune::CommDataHandleIF<CommunicationTestDataHandle<GV, Map>,
                                  typename GV::template Codim<0>::Geometry::GlobalCoordinate>
      {
        using ctype = typename GV::ctype;

        bool contains([[maybe_unused]] int dim, int codim) const
        {
          return codim == _codim;
        }

        bool fixedSize([[maybe_unused]] int dim, [[maybe_unused]] int codim) const
        {
          return true;
        }

        template<typename E>
        std::size_t size([[maybe_unused]] const E& e) const
        {
          return 1;
        }

        /** \brief check a condition; debug output is collected in _log and only printed if a check fails
         *
         * If condition is false, prints what and the debug output collected so
         * far on std::cerr, then asserts the condition (with NDEBUG, the failure
         * is only printed).
         *
         * \param condition  the condition to check
         * \param what       description of the failure
         */
        void require(bool condition, const std::string& what) const
        {
          if (!condition)
            std::cerr << "[" << _gv.comm().rank() << "] Error in communication test: " << what << "\n"
                      << "[" << _gv.comm().rank() << "] debug output of this communication:\n"
                      << _log.str() << std::flush;
          assert(condition);
        }

        // send the center of the entity, mapped to the periodic unit cell
        template<typename Buf, typename E>
        void gather(Buf& buf, const E& e) const
        {
          auto center = e.geometry().center();
          _log << "Gathering from entity " << _mapper.index(e) << " at " << center << "\n";
          require(_allowed_writes.count(e.partitionType()) > 0,
                  "write from a " + PartitionName(e.partitionType()) + " entity is not allowed");
          buf.write(_periodicMap(center));
          ++_writes[_mapper.index(e)];
          require(GridCheck::coordinatesEqual(center, _coords[_mapper.index(e)], _tolerance),
                  "center of the gathered entity differs from the stored one");
        }

        // the received center must match the own center, up to the periodic map
        template<typename Buf, typename E>
        void scatter(Buf& buf, const E& e, [[maybe_unused]] std::size_t n) const
        {
          auto center = e.geometry().center();
          _log << "Scattering to entity " << _mapper.index(e) << " at " << center << "\n";
          require(_allowed_reads.count(e.partitionType()) > 0,
                  "read into a " + PartitionName(e.partitionType()) + " entity is not allowed");
          typename E::Geometry::GlobalCoordinate data;
          buf.read(data);
          ++_reads[_mapper.index(e)];
          require(GridCheck::coordinatesEqual(data, _periodicMap(center), _tolerance),
                  "received center differs from the own center (up to the periodic map)");
          require(GridCheck::coordinatesEqual(center, _coords[_mapper.index(e)], _tolerance),
                  "center of the scattered entity differs from the stored one");
        }

        /** \brief check the numbers of writes and reads of each entity of codim cd, see require()
         *
         * \param codim  the codimension, must be the one of the data handle
         * \param check  predicate called for each entity as
         *               check(partitionType, writeAllowed, readAllowed, writes, reads);
         *               returns whether the numbers of writes and reads are correct
         */
        template<int cd, typename Check>
        void verify(Dune::Codim<cd> codim, Check check)
        {
          assert(codim == _codim);
          for (const auto& e : entities(_gv,codim))
            {
              std::ostringstream entity;
              entity << "Entity of codim " << cd
                     << " at " << e.geometry().center()
                     << " with partition " << PartitionName(e.partitionType())
                     << " and " << _writes[_mapper.index(e)] << " / " << _reads[_mapper.index(e)] << " writes / reads";
              _log << entity.str() << "\n";
              require(check(
                        e.partitionType(),
                        _allowed_writes.count(e.partitionType()) > 0,
                        _allowed_reads.count(e.partitionType()) > 0,
                        _writes[_mapper.index(e)],
                        _reads[_mapper.index(e)]
                        ),
                      "unexpected number of writes / reads: " + entity.str());
            }
        }

        /** \brief construct the data handle
         *
         * \param gv              the grid view to communicate on
         * \param codim           the codimension of the communicated entities
         * \param allowed_writes  the partition types of the entities that may send
         * \param allowed_reads   the partition types of the entities that may receive
         * \param coords          the centers of the entities, indexed by a
         *                        MultipleCodimMultipleGeomTypeMapper of codim;
         *                        must outlive the data handle
         * \param periodicMap     the periodic map applied to the centers (a copy is stored)
         */
        CommunicationTestDataHandle(GV gv, int codim, const std::unordered_set<Dune::PartitionType>& allowed_writes, const std::unordered_set<Dune::PartitionType>& allowed_reads, const std::vector<typename GV::template Codim<0>::Geometry::GlobalCoordinate>& coords,
                                    const Map& periodicMap = {})
          : _gv(gv)
          , _codim(codim)
          , _mapper(gv, CodimLayout{_codim})
          , _allowed_writes(allowed_writes)
          , _allowed_reads(allowed_reads)
          , _reads(_mapper.size(),0)
          , _writes(_mapper.size(),0)
          , _coords(coords)
          , _tolerance(GridCheck::coordinateTolerance(gv))
          , _periodicMap(periodicMap)
        {}

        GV _gv;
        const int _codim;
        Dune::MultipleCodimMultipleGeomTypeMapper<GV> _mapper;
        const std::unordered_set<Dune::PartitionType> _allowed_writes;
        const std::unordered_set<Dune::PartitionType> _allowed_reads;
        mutable std::vector<std::size_t> _reads;
        mutable std::vector<std::size_t> _writes;
        const std::vector<typename GV::template Codim<0>::Geometry::GlobalCoordinate>& _coords;
        const ctype _tolerance;
        const Map _periodicMap;
        mutable std::ostringstream _log;

      };

      /** \brief Check the communication of the entities of codim cd of a grid view
       *
       * See check_communication_correctness() for the list of checks.
       *
       * \tparam Info  PeriodicInfo<GV> or IdentityPeriodicInfo
       *
       * \param gv     the grid view to check
       * \param codim  the codimension to check
       * \param info   the periodic information of gv, see check_communication_correctness()
       */
      template<typename GV, int cd, typename Info = IdentityPeriodicInfo>
      void check_communication_correctness_do(const GV& gv, Codim<cd> codim, const Info& info = {})
      {
        // the periodic map; for IdentityPeriodicInfo an empty IdentityMap, which is inlined
        const auto& periodicMap = info.periodicMap();
        using Map = std::decay_t<decltype(periodicMap)>;

        if (gv.grid().comm().rank() == 0)
          {
            std::cout << "Checking codim " << cd << std::endl;
          }

        std::unordered_map<Dune::PartitionType,std::size_t> count;

        Dune::MultipleCodimMultipleGeomTypeMapper<GV> mapper(gv, CodimLayout{codim});

        std::vector<
          typename GV::template Codim<0>::Geometry::GlobalCoordinate
          > coords(mapper.size());

        // whether this process stores several copies of an entity, i.e. is
        // its own neighbor across a periodic boundary (a copy whose original
        // is stored on another process does not count)
        const bool hasLocalCoincidences = info.identification(cd).hasCoincidences();

        // start by counting entities by partition type and storing entity positions
        for (const auto& e : entities(gv,codim))
          {
            ++count[e.partitionType()];
            coords[mapper.index(e)] = e.geometry().center();
          }

        // communicating entities must have the same global id; in parallel this
        // checks the periodic copies whose original is stored on another process
        {
          IdVerifyingDataHandle<GV> dh(gv, cd);
          gv.communicate(dh, InteriorBorder_All_Interface, ForwardCommunication);
          assert(dh._errors == 0);
          gv.communicate(dh, InteriorBorder_All_Interface, BackwardCommunication);
          assert(dh._errors == 0);
        }

        {
          SymmetryVerifyingDataHandle dh_forward(cd,false,3);
          gv.communicate(dh_forward,InteriorBorder_InteriorBorder_Interface,ForwardCommunication);

          SymmetryVerifyingDataHandle dh_backward(cd,true,3);
          gv.communicate(dh_backward,InteriorBorder_InteriorBorder_Interface,BackwardCommunication);

          if (count[BorderEntity] > 0)
            {
              assert(dh_forward._writes == dh_forward._reads);
              assert(dh_backward._writes == dh_backward._reads);

              assert(dh_forward._writes == dh_backward._writes);
              assert(dh_backward._writes == dh_backward._writes);
            }

          // with two processes each border entity is shared with exactly one other
          // process, unless a process is its own neighbor across a periodic boundary
          if (gv.grid().comm().size() == 2 && !hasLocalCoincidences)
            {
              if (gv.comm().rank() == 0)
                std::cout << "MPI size == 2, checking writes (" << (dh_forward._writes / 3)
                          << ") against count of border entities (" <<  count[BorderEntity] << ")"
                          << std::endl;
              assert((dh_forward._writes / 3) == count[BorderEntity]);
            }

        }

        {
          SymmetryVerifyingDataHandle dh_forward(cd,true,7);
          gv.communicate(dh_forward,All_All_Interface,ForwardCommunication);

          SymmetryVerifyingDataHandle dh_backward(cd,false,7);
          gv.communicate(dh_backward,All_All_Interface,BackwardCommunication);

          if (count[BorderEntity] > 0)
            {
              assert(dh_forward._writes == dh_forward._reads);
              assert(dh_backward._writes == dh_backward._reads);

              assert(dh_forward._writes == dh_backward._writes);
              assert(dh_backward._writes == dh_backward._writes);
            }

        }

        using PTSet = std::unordered_set<PartitionType>;

        {

          PTSet writers({InteriorEntity,BorderEntity});
          PTSet readers({InteriorEntity,BorderEntity,OverlapEntity,FrontEntity,GhostEntity});

          CommunicationTestDataHandle<GV,Map> dh(gv,codim,writers,readers,coords,periodicMap);
          gv.communicate(dh,InteriorBorder_All_Interface,ForwardCommunication);

        }

        {

          PTSet writers({InteriorEntity,BorderEntity,OverlapEntity,FrontEntity,GhostEntity});
          PTSet readers({InteriorEntity,BorderEntity});

          CommunicationTestDataHandle<GV,Map> dh(gv,codim,writers,readers,coords,periodicMap);
          gv.communicate(dh,InteriorBorder_All_Interface,BackwardCommunication);

        }

        {

          PTSet writers({InteriorEntity,BorderEntity});
          PTSet readers({InteriorEntity,BorderEntity});

          CommunicationTestDataHandle<GV,Map> dh(gv,codim,writers,readers,coords,periodicMap);
          gv.communicate(dh,InteriorBorder_InteriorBorder_Interface,ForwardCommunication);
          dh.verify(
            codim,
            [](PartitionType partition, bool /* write_allowed */, bool /* read_allowed */, std::size_t writes, std::size_t reads)
            {
              if (partition == BorderEntity)
                return (writes > 0) && (reads > 0) && (writes == reads);
              else
                return (writes == 0) && (reads == 0);
            });
        }
      }

      /** \brief Check the codims cd, ..., dimension of a grid view for which the grid has entities
       *
       * Codimensions without entities (Capabilities::hasEntity) are skipped.
       *
       * \tparam Info  PeriodicInfo<GV> or IdentityPeriodicInfo
       *
       * \param gv     the grid view to check
       * \param codim  the first codimension to check
       * \param info   the periodic information of gv, see check_communication_correctness()
       */
      template<typename GV, int cd, typename Info = IdentityPeriodicInfo>
      void check_communication_correctness_iter(const GV& gv, Codim<cd> codim, const Info& info = {})
      {
        if constexpr (cd <= GV::dimension)
        {
          if constexpr (Dune::Capabilities::hasEntity<typename GV::Grid, cd>::v)
            check_communication_correctness_do(gv, codim, info);
          check_communication_correctness_iter(gv, Codim<cd+1>(), info);
        }
      }

      /** \brief Check the correctness of the communication on a grid view, starting with codim 0
       *
       * For each codimension for which the grid has entities
       * (Capabilities::hasEntity):
       * - communicating entities have the same global id (IdVerifyingDataHandle,
       *   InteriorBorder_All_Interface, forward and backward); in parallel this
       *   includes periodic copies whose original is stored on another process,
       * - the communication over the InteriorBorder_InteriorBorder_Interface and
       *   the All_All_Interface is symmetric (as many reads as writes, forward
       *   as backward; only checked if this process has border entities),
       * - with 2 processes, the number of writes over the
       *   InteriorBorder_InteriorBorder_Interface equals the number of border
       *   entities; this check is skipped if this process has local
       *   coincidences (see PeriodicIdentification::hasCoincidences()),
       * - only entities of the allowed partition types send and receive, and
       *   the received center equals the own center up to the periodic map
       *   (CommunicationTestDataHandle, InteriorBorder_All_Interface forward and
       *   backward, InteriorBorder_InteriorBorder_Interface forward),
       * - over the InteriorBorder_InteriorBorder_Interface, border entities are
       *   written and read equally often (at least once), other entities not at all.
       *
       * Failures abort by assert (no effect with NDEBUG); the failures of
       * CommunicationTestDataHandle print the collected debug output first, an
       * id mismatch is printed on std::cerr.
       *
       * With the default info (IdentityPeriodicInfo, a non-periodic grid) the
       * periodic map is the inlined IdentityMap and there are no local
       * coincidences (known at compile time); no identification is built.
       *
       * \tparam GV    the grid view type
       * \tparam Info  PeriodicInfo<GV> or IdentityPeriodicInfo
       *
       * \param gv    the grid view to check
       * \param info  the periodic information of gv, see dune/grid/test/periodicmap.hh;
       *              the periodic map and the classes of periodic copies (used to
       *              detect local coincidences) are taken from it, so that other
       *              checks of the same grid view can share them
       *
       * \pre A PeriodicInfo must have been built for gv (asserted, see
       *      PeriodicInfo::belongsTo()) and must describe its current state (no
       *      adaptation or load balancing since it was built).
       */
      template<typename GV, typename Info = IdentityPeriodicInfo>
      void check_communication_correctness(const GV& gv, const Info& info = {})
      {
        static_assert(isPeriodicInfoFor<Info, GV>,
                      "check_communication_correctness: pass a GridCheck::PeriodicInfo<GV> or a GridCheck::IdentityPeriodicInfo"
                      " (not a PeriodicMap; construct a PeriodicInfo(gv, periodicMap))");
        assert(info.belongsTo(gv));
        check_communication_correctness_iter(gv, Codim<0>(), info);
      }

  } // namespace GridCheck
} // namespace Dune

#endif
