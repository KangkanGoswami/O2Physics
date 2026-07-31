// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#include "Framework/runDataProcessing.h"
#include "Framework/AnalysisTask.h"
#include "Framework/HistogramRegistry.h"
#include "Framework/ASoA.h"
#include "Framework/Expressions.h"
#include <CCDB/BasicCCDBManager.h>
#include "DPG/Tasks/TPC/utilsTpcSkimsTableCreator.h"

#include "DPG/Tasks/TPC/tpcSkimsTableCreator.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "PWGLF/DataModel/LFStrangenessPIDTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"
#include "PWGDQ/DataModel/ReducedInfoTables.h"

#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/OccupancyTables.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"
#include "Common/TableProducer/PID/pidTPCBase.h"
#include <CommonConstants/PhysicsConstants.h>

#include <array>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <numeric>
#include <string>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2;

// ---------------------------------------------------------------------------
// Output-table definition
// ---------------------------------------------------------------------------
namespace o2::aod
{
namespace trd::col
{
DECLARE_SOA_COLUMN(Q00, q00, float);
DECLARE_SOA_COLUMN(Q01, q01, float);
DECLARE_SOA_COLUMN(Q02, q02, float);
DECLARE_SOA_COLUMN(Q03, q03, float);
DECLARE_SOA_COLUMN(Q04, q04, float);
DECLARE_SOA_COLUMN(Q05, q05, float);
DECLARE_SOA_COLUMN(Q10, q10, float);
DECLARE_SOA_COLUMN(Q11, q11, float);
DECLARE_SOA_COLUMN(Q12, q12, float);
DECLARE_SOA_COLUMN(Q13, q13, float);
DECLARE_SOA_COLUMN(Q14, q14, float);
DECLARE_SOA_COLUMN(Q15, q15, float);
DECLARE_SOA_COLUMN(Q20, q20, float);
DECLARE_SOA_COLUMN(Q21, q21, float);
DECLARE_SOA_COLUMN(Q22, q22, float);
DECLARE_SOA_COLUMN(Q23, q23, float);
DECLARE_SOA_COLUMN(Q24, q24, float);
DECLARE_SOA_COLUMN(Q25, q25, float);
DECLARE_SOA_COLUMN(Pt, pt, float);
// Species label: 0 = electron (from gamma V0), 1 = pion (from K0S V0), -1 = unknown
DECLARE_SOA_COLUMN(Species, species, int);
} // namespace trd::col

DECLARE_SOA_TABLE(TRDPID, "AOD", "TRDPID", o2::soa::Index<>,
                  trd::col::Q00, trd::col::Q01, trd::col::Q02, trd::col::Q03, trd::col::Q04, trd::col::Q05,
                  trd::col::Q10, trd::col::Q11, trd::col::Q12, trd::col::Q13, trd::col::Q14, trd::col::Q15,
                  trd::col::Q20, trd::col::Q21, trd::col::Q22, trd::col::Q23, trd::col::Q24, trd::col::Q25,
                  trd::col::Pt,
                  trd::col::Species);
} // namespace o2::aod

// ---------------------------------------------------------------------------
// Analysis task
// ---------------------------------------------------------------------------
struct TRDPIDStudy {
  Produces<aod::TRDPID> pidTable;
  HistogramRegistry mRegistry{"output", {}, OutputObjHandlingPolicy::AnalysisObject};

  // ----- General track quality cuts -----
  Configurable<bool>   mFilterNeighbors{"filterNeighbors", true,  "Filter tracklets with neighbors"};
  Configurable<bool>   mFilterCrossings{"filterCrossings", true,  "Filter tracklets crossing pads"};
  Configurable<size_t> mMinTracklets{"minTracklets", 4,           "Minimum number of tracklets"};
  Configurable<float>  mMinPt{"minPt", 0.1,                       "Minimum track-pt required"};
  Configurable<float>  mMaxPt{"maxPt", 20,                        "Maximum track-pt allowed"};

  // ----- nSigma cuts used to tag V0 daughters -----
  // Electrons: TPC nSigma only (gamma → e+e- daughters, no TOF requirement)
  // Pions:     TPC nSigma always; TOF nSigma applied when track is TOF-matched
  Configurable<float> mMaxNSigmaTpcEl{"maxNSigmaTpcEl", 3.0f,
                                       "Maximum TPC nSigma(el) to tag electron daughters from gamma V0"};
  Configurable<float> mMaxNSigmaTpcPi{"maxNSigmaTpcPi", 3.0f,
                                       "Maximum TPC nSigma(pi) to tag pion daughters from K0S V0"};
  Configurable<float> nSigmaTofDauTrackPi{"nSigmaTofDauTrackPi", 999.f,
                                           "Maximum TOF nSigma(pi) for TOF-matched pion daughters"};
  Configurable<bool>  rejectNoTofDauTrackPi{"rejectNoTofDauTrackPi", false,
                                             "Reject pion daughters not matched to TOF"};

  // ----- Downsampling (kept for config compatibility) -----
  Configurable<float>  downsamplingTsalisElectrons{"downsamplingTsalisElectrons", -1.,
                                                    "Downsampling factor for electrons"};
  Configurable<float>  downsamplingTsalisPions{"downsamplingTsalisPions", -1.,
                                               "Downsampling factor for pions"};
  Configurable<float>  maxPt4dwnsmplTsalisPions{"maxPt4dwnsmplTsalisPions", 100.,
                                                 "Maximum Pt for pion downsampling"};
  Configurable<float>  maxPt4dwnsmplTsalisElectrons{"maxPt4dwnsmplTsalisElectrons", 100.,
                                                     "Maximum Pt for electron downsampling"};
  Configurable<double> dwnSmplFactorPi{"dwnSmplFactorPi", 1., "Downsampling fraction to keep for pions"};
  Configurable<double> dwnSmplFactorEl{"dwnSmplFactorEl", 1., "Downsampling fraction to keep for electrons"};

  // Species labels stored in the output table
  enum SpeciesLabel : int {
    SpeciesUnknown  = -1,
    SpeciesElectron =  0,
    SpeciesPion     =  1
  };

  // ---------------------------------------------------------------------------
  // Track type: V0Bits lets us call posTrack_as / negTrack_as on V0s;
  //             TPC/TOF PID tables provide nSigma accessors.
  // ---------------------------------------------------------------------------
  using Tracks = soa::Join<aod::TracksIU, aod::V0Bits, aod::TracksExtra,
                            aod::TracksCovIU,
                            aod::pidTPCFullEl, aod::pidTPCFullPi,
                            aod::pidTOFFullEl, aod::pidTOFFullPi>;

  // ---------------------------------------------------------------------------
  // init
  // ---------------------------------------------------------------------------
  void init(InitContext& /*ctx*/)
  {
    // Raw charge — all species passing filterTrack
    mRegistry.add("Q0",    "Q0",    HistType::kTH1F, {{127, 0, 127}});
    mRegistry.add("Q1",    "Q1",    HistType::kTH1F, {{127, 0, 127}});
    mRegistry.add("Q2",    "Q2",    HistType::kTH1F, {{127, 0, 127}});
    mRegistry.add("QTot",  "QTot",  HistType::kTH1F, {{300, 0, 300}});
    // Corrected charge — all species
    mRegistry.add("Q0Cor",   "Q0Cor",   HistType::kTH1F, {{127, 0, 127}});
    mRegistry.add("Q1Cor",   "Q1Cor",   HistType::kTH1F, {{127, 0, 127}});
    mRegistry.add("Q2Cor",   "Q2Cor",   HistType::kTH1F, {{127, 0, 127}});
    mRegistry.add("QTotCor", "QTotCor", HistType::kTH1F, {{300, 0, 300}});
    // Corrected charge — V0-tagged electrons
    mRegistry.add("Q0_El", "Electron TRD Q0 (V0-tagged)", HistType::kTH1F, {{300, 0.0, 300.0}});
    mRegistry.add("Q1_El", "Electron TRD Q1 (V0-tagged)", HistType::kTH1F, {{300, 0.0, 300.0}});
    mRegistry.add("Q2_El", "Electron TRD Q2 (V0-tagged)", HistType::kTH1F, {{300, 0.0, 300.0}});
    // Corrected charge — V0-tagged pions
    mRegistry.add("Q0_Pi", "Pion TRD Q0 (V0-tagged)", HistType::kTH1F, {{300, 0.0, 300.0}});
    mRegistry.add("Q1_Pi", "Pion TRD Q1 (V0-tagged)", HistType::kTH1F, {{300, 0.0, 300.0}});
    mRegistry.add("Q2_Pi", "Pion TRD Q2 (V0-tagged)", HistType::kTH1F, {{300, 0.0, 300.0}});
    // Diagnostics
    mRegistry.add("tofNSigmaEl",      "TOF nSigma Electron",           HistType::kTH1F, {{200, -10.0, 10.0}});
    mRegistry.add("tofNSigmaEl_vs_p", "TOF Electron;p (GeV/c);nSigma", HistType::kTH2F, {{200, 0.0, 10.0}, {200, -10.0, 10.0}});
    mRegistry.add("tofNSigmaPi",      "TOF nSigma Pion",               HistType::kTH1F, {{200, -10.0, 10.0}});
    mRegistry.add("tofNSigmaPi_vs_p", "TOF Pion;p (GeV/c);nSigma",    HistType::kTH2F, {{200, 0.0, 10.0}, {200, -10.0, 10.0}});
    mRegistry.add("hasTOF",      "Track has TOF",           HistType::kTH1F, {{2, 0, 2}});
    mRegistry.add("nV0s",        "Number of V0s",           HistType::kTH1F, {{200, 0, 200}});
    mRegistry.add("speciesLabel","Species label in output;species;counts", HistType::kTH1F, {{3, -1.5, 1.5}});
  }

  // ---------------------------------------------------------------------------
  // tagV0Daughters
  //
  // Loops over all V0s in the event and fills two sets:
  //   electronTrackIds — daughters that look like electrons (gamma → e+e-)
  //   pionTrackIds     — daughters that look like pions    (K0S  → pi+pi-)
  //
  // Strategy (no v0addid needed on plain aod::V0s):
  //   • A V0 is treated as a gamma candidate when BOTH daughters pass the
  //     electron TPC nSigma cut and NEITHER passes the pion TPC nSigma cut.
  //   • A V0 is treated as a K0S  candidate when BOTH daughters pass the
  //     pion TPC nSigma cut (and optional TOF cut) and NEITHER passes the
  //     electron TPC nSigma cut.
  //   This mutual-exclusion guard keeps the two samples clean.
  // ---------------------------------------------------------------------------
  void tagV0Daughters(aod::V0s const& v0s,
                      std::unordered_set<int64_t>& electronTrackIds,
                      std::unordered_set<int64_t>& pionTrackIds)
  {
    // Read configurable values once into plain floats so comparisons with
    // doubles/floats work without ambiguity inside a non-const context.
    const float nSigTpcEl     = (float)mMaxNSigmaTpcEl;
    const float nSigTpcPi     = (float)mMaxNSigmaTpcPi;
    const float nSigTofPi     = (float)nSigmaTofDauTrackPi;
    const bool  requireTofPi  = (bool)rejectNoTofDauTrackPi;

    for (const auto& v0 : v0s) {
      const auto posTrack = v0.posTrack_as<Tracks>();
      const auto negTrack = v0.negTrack_as<Tracks>();

      // ---- per-track booleans ------------------------------------------------
      // Electron hypothesis: TPC nSigma(el) in window
      const bool posPassElTpc = std::abs(posTrack.tpcNSigmaEl()) < nSigTpcEl;
      const bool negPassElTpc = std::abs(negTrack.tpcNSigmaEl()) < nSigTpcEl;

      // Pion hypothesis: TPC nSigma(pi) in window
      const bool posPassPiTpc = std::abs(posTrack.tpcNSigmaPi()) < nSigTpcPi;
      const bool negPassPiTpc = std::abs(negTrack.tpcNSigmaPi()) < nSigTpcPi;

      // Pion TOF check (only relevant when track is TOF-matched)
      // Tracks not matched to TOF get a large sentinel value from the PID task;
      // we consider |nSigma| > 900 as "not matched".
      auto passPiTof = [&](const auto& trk) -> bool {
        const bool hasTof = std::abs(trk.tofNSigmaPi()) < 900.f;
        if (requireTofPi && !hasTof) {
          return false; // require TOF but track has none
        }
        if (hasTof && std::abs(trk.tofNSigmaPi()) >= nSigTofPi) {
          return false; // TOF-matched but outside window
        }
        return true;
      };

      const bool posPassPi = posPassPiTpc && passPiTof(posTrack);
      const bool negPassPi = negPassPiTpc && passPiTof(negTrack);

      // ---- gamma → e+e- candidate ------------------------------------------
      // Both daughters look like electrons AND neither looks like a pion
      if (posPassElTpc && negPassElTpc && !posPassPiTpc && !negPassPiTpc) {
        electronTrackIds.insert(posTrack.globalIndex());
        electronTrackIds.insert(negTrack.globalIndex());
        continue; // a V0 can only be one topology
      }

      // ---- K0S → pi+pi- candidate ------------------------------------------
      // Both daughters look like pions AND neither looks like an electron
      if (posPassPi && negPassPi && !posPassElTpc && !negPassElTpc) {
        pionTrackIds.insert(posTrack.globalIndex());
        pionTrackIds.insert(negTrack.globalIndex());
      }
    }
  }

  // ---------------------------------------------------------------------------
  // process
  // ---------------------------------------------------------------------------
  void process(Tracks const& tracks,
               aod::TRDsExtra const& trdExtra,
               aod::V0s const& v0s)
  {
    mRegistry.fill(HIST("nV0s"), v0s.size());

    // Step 1: tag electron and pion track IDs via V0 topology
    std::unordered_set<int64_t> electronTrackIds;
    std::unordered_set<int64_t> pionTrackIds;
    tagV0Daughters(v0s, electronTrackIds, pionTrackIds);

    // Step 2: loop TRD tracklets, apply quality filter, fill histos and table
    for (const auto& trd : trdExtra) {
      const auto& track = tracks.rawIteratorAt(trd.trackId());

      std::bitset<6> good;
      if (!filterTrack(track, trd, good)) {
        continue;
      }

      const auto& q0s    = trd.trdQ0s();
      const auto& q1s    = trd.trdQ1s();
      const auto& q2s    = trd.trdQ2s();
      const auto& q0sCor = trd.trdQ0sCorrected();
      const auto& q1sCor = trd.trdQ1sCorrected();
      const auto& q2sCor = trd.trdQ2sCorrected();

      // Diagnostic histograms
      mRegistry.fill(HIST("tofNSigmaEl"),      track.tofNSigmaEl());
      mRegistry.fill(HIST("tofNSigmaPi"),      track.tofNSigmaPi());
      mRegistry.fill(HIST("tofNSigmaEl_vs_p"), track.tpcInnerParam(), track.tofNSigmaEl());
      mRegistry.fill(HIST("tofNSigmaPi_vs_p"), track.tpcInnerParam(), track.tofNSigmaPi());
      mRegistry.fill(HIST("hasTOF"),            track.hasTOF());

      // Determine species from V0 tag maps
      const int64_t gIdx    = track.globalIndex();
      const bool isElectron = (electronTrackIds.count(gIdx) > 0);
      const bool isPion     = (!isElectron && pionTrackIds.count(gIdx) > 0);

      const int speciesLabel = isElectron ? SpeciesElectron
                             : isPion     ? SpeciesPion
                                          : SpeciesUnknown;
      mRegistry.fill(HIST("speciesLabel"), speciesLabel);

      // Per-layer charge histograms
      for (int i{0}; i < 6; ++i) {
        if (!good[i]) {
          continue;
        }
        mRegistry.fill(HIST("Q0"),    q0s[i]);
        mRegistry.fill(HIST("Q1"),    q1s[i]);
        mRegistry.fill(HIST("Q2"),    q2s[i]);
        mRegistry.fill(HIST("QTot"),  q0s[i] + q1s[i] + q2s[i]);
        mRegistry.fill(HIST("Q0Cor"),   q0sCor[i]);
        mRegistry.fill(HIST("Q1Cor"),   q1sCor[i]);
        mRegistry.fill(HIST("Q2Cor"),   q2sCor[i]);
        mRegistry.fill(HIST("QTotCor"), q0sCor[i] + q1sCor[i] + q2sCor[i]);

        if (isElectron) {
          mRegistry.fill(HIST("Q0_El"), q0sCor[i]);
          mRegistry.fill(HIST("Q1_El"), q1sCor[i]);
          mRegistry.fill(HIST("Q2_El"), q2sCor[i]);
        } else if (isPion) {
          mRegistry.fill(HIST("Q0_Pi"), q0sCor[i]);
          mRegistry.fill(HIST("Q1_Pi"), q1sCor[i]);
          mRegistry.fill(HIST("Q2_Pi"), q2sCor[i]);
        }
      }

      // Write output row: 18 corrected Q values + pT + species label
      pidTable(
        q0sCor[0], q0sCor[1], q0sCor[2], q0sCor[3], q0sCor[4], q0sCor[5],
        q1sCor[0], q1sCor[1], q1sCor[2], q1sCor[3], q1sCor[4], q1sCor[5],
        q2sCor[0], q2sCor[1], q2sCor[2], q2sCor[3], q2sCor[4], q2sCor[5],
        track.pt(),
        speciesLabel);
    }
  }

  // ---------------------------------------------------------------------------
  // filterTrack: TRD quality gate (unchanged from original)
  // ---------------------------------------------------------------------------
  template <typename Track, typename TRD>
  bool filterTrack(Track const& trk, TRD const& trd, std::bitset<6>& good)
  {
    if (trk.trdNTracklets() < (int)mMinTracklets) {
      return false;
    }
    if (trk.trdHasNeighbor()) {
      return false;
    }
    if (trk.trdHasCrossing()) {
      return false;
    }

    const auto& q0s = trd.trdQ0s();
    const auto& q1s = trd.trdQ1s();
    const auto& q2s = trd.trdQ2s();

    for (int i{0}; i < 6; ++i) {
      if ((trk.trdPattern() & (1 << i)) == 0) {
        continue;
      }
      if (q2s[i] >= 62 || q2s[i] < 6) {
        continue;
      }
      if (q1s[i] >= 127 || q1s[i] < 6) {
        continue;
      }
      if (q0s[i] >= 127 || q0s[i] < 6) {
        continue;
      }
      good.set(i);
    }

    return good.count() >= (size_t)mMinTracklets;
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<TRDPIDStudy>(cfgc),
  };
}