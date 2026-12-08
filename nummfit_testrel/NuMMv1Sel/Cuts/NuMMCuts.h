#pragma once

///
/// Cuts used for the EventCVN (Wenjie's and Yiwen's) nu-on-e analysis
/// More details can be found at doc-db:55336
///

#include "CAFAna/Core/Cut.h"
#include "CAFAna/Vars/Vars.h"
#include "CAFAna/Cuts/TruthCuts.h"
#include "NuMMv1Sel/Vars/NuoneVars.h"
#include "NuMMv1Sel/Cuts/NuoneCuts.h"
#include "NDAna/Classifiers/MuonID.h"
#include "NDAna/Classifiers/NueID.h"
#include "NDAna/numubarcc_inc/NumubarCCIncCuts.h"
#include "3FlavorAna/Cuts/NumuCuts2020.h"
#include "TVector3.h"

namespace nuonev1::numm
{
  using ana::Cut;



  // Fiducial regions
  const TVector3 kNuMMFiducialMin(-185, -175, 95);
  const TVector3 kNuMMFiducialMax(175, 175, 1095);

  extern const ana::NuTruthCut kNuMMFiducialCut_NT;




  /// Remove events with nnu==0. See docdb:59111
  const ana::Cut kClosestSliceCut = nuonev1::kClosestSliceTime < -25 ||
                                    nuonev1::kClosestSliceTime >  25 ||
                                    nuonev1::kClosestSliceTime == -5;




  ////// BASIC RECONSTRUCTION QUALITY CUTS
  ////// Inspired by the nue appearance selection (docdb:61640) and the
  ////// NueCC XSec analysis (docdb:37668)
  /// Remove events without a reconstructed vertex
  const ana::Cut kVtxIsValidCut  = nuonev1::kVtxIsValid > 0;
  /// Remove events without a reconstructed prong
  const ana::Cut kNPngCut        = nuonev1::kNPng > 0;
  ////// Remove events in the beginning that are obviously not NuMM signal
  /// Remove obvious muon tracks (copied from nue appearance sel.)
  const ana::Cut kLongestProngCut = ana::kLongestProng < 600 && 
                                    ana::kLongestProng > 0;
  const ana::Cut kNPlaneCut       = nuonev1::kNPlaneLongest < 95; 
  /// Remove events with too much activity (copied from lowE nue app.)
  const ana::Cut kNHitsCut        = nuonev1::kNAllHits < 200;  




  ////// FIDUCIAL AND CONTAINMENT CUTS
  /// fiducial cut for the NuMM analysis
  extern const ana::Cut kNuMMFiducialCut;

  const ana::Cut kminx = nuonev1::kMinX > -190;
  const ana::Cut kmaxx = nuonev1::kMaxX < 180;
  const ana::Cut kminy = nuonev1::kMinY > -180;
  const ana::Cut kmaxy = nuonev1::kMaxY < 190;
  const ana::Cut kminz = nuonev1::kMinZ > 105;
  const ana::Cut kmaxz = nuonev1::kMaxZ < 1275;

  /// containment cut
  /// suppress backgrounds induced by neutrino interactions in the rock
  /// (mostly upstream of the ND)
  const ana::Cut kNuMMContainmentCut = kminx && kmaxx &&
                                       kminy && kmaxy &&
                                       kminz && kmaxz;



  ////// SINGLE PARTICLE REQUIREMENT
  ////// the topology of signal event requires one EM shower with no other
  ////// particles in the final state
  const ana::Cut kShwEFracCut = nuonev1::kShwEFrac > 0.8; 
  const ana::Cut kVtxECut     = nuonev1::kEvtx < 0.016; 
  const ana::Cut kGapCut      = nuonev1::kGap < 10; 

 
  ////// ML-based nu-on-e classifiers
  /// separating signals from substantial backgrounds using CNN technique
  const ana::Cut kNuoneIDCut = nuonev1::kNuoneID > 0.73; 
  const ana::Cut kEpi0IDCut  = nuonev1::kEpi0ID  > 0.92; 

  // Etheta2
  // the scattered electron is very forward going
  const ana::Cut kETheta2Cut = nuonev1::kEAbsTh2 < 0.005; 



  // Shower Energy Variants
  const ana::Cut kCalECutFull = nuonev1::kShwCalE <= 5
				&& nuonev1::kShwCalE > 0.3;
  const ana::Cut kCalECutSignal = nuonev1::kShwCalE > 0.3
				&& nuonev1::kShwCalE <= 1.43;
  const ana::Cut kCalECutSB = nuonev1::kShwCalE > 1.43
				&& kShwCalE <= 5;



  // Cut Groups
  const ana::Cut kPreselection  =  kVtxIsValidCut   &&
                                   kNPngCut         &&
				   kLongestProngCut &&
                                   kNPlaneCut       &&
				   kNHitsCut        &&
				   kClosestSliceCut;

  const ana::Cut kContained = kNuMMFiducialCut && 
			      kNuMMContainmentCut;

  const ana::Cut kSingleParticle = kShwEFracCut && 
				   kVtxECut     && 
				   kGapCut;

  const ana::Cut kCNNCuts  = kNuoneIDCut && 
			     kEpi0IDCut;




  const std::vector<SelDef> NuMMCutFlow = {
    {"slicing",      ana::kNoCut},
    {"vtxIsValid",   kVtxIsValidCut},
    {"npng",         kVtxIsValidCut && kNPngCut},
    {"longestPng",   kVtxIsValidCut && kNPngCut && kLongestProngCut},
    {"nplane",       kVtxIsValidCut && kNPngCut && kLongestProngCut && kNPlaneCut},
    {"nhits",        kVtxIsValidCut && kNPngCut && kLongestProngCut && kNPlaneCut && kNHitsCut},
    {"closestSlc",   kPreselection},
    {"fiducial",     kPreselection && kNuMMFiducialCut},
    {"containment",  kPreselection && kContained},
    {"showerEFrac",  kPreselection && kContained && kShwEFracCut},
    {"vtxE",         kPreselection && kContained && kShwEFracCut && kVtxECut},
    {"gap",          kPreselection && kContained && kSingleParticle},
    {"showerE",      kPreselection && kContained && kSingleParticle && kCalECutFull},
    {"nuoneid",      kPreselection && kContained && kSingleParticle && kCalECutFull && kNuoneIDCut},
    {"epi0id",       kPreselection && kContained && kSingleParticle && kCalECutFull && kCNNCuts},
    {"etheta2",      kPreselection && kContained && kSingleParticle && kCalECutFull && kCNNCuts && kETheta2Cut},
  };

} // namespace
