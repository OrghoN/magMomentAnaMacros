#pragma once

///
/// \brief Variables useful for the single electron analyses
///
/// Combined from:
/// Wenjie's and Yiwen's work (doc-db:55336):
/// https://github.com/novaexperiment/novasoft/tree/feature/wenjiewu_nuone_ana/CAFAna/Vars
/// which uses event level CVNs (eventCVN);
///
/// Athula's and Barnali's work (doc-db:53583):
/// /nova/app/users/bbrahma/nue/test/AthulaCodes/
/// which uses single-particle trained CVNs (singlesCVN).
///
/// Plus variables necessary for the light dark matter and the neutrino magnetic
/// moment analyses.
///
////////////////////////////////////////////////////////////////////////////////

#include "CAFAna/Core/Var.h"
#include "CAFAna/Vars/Vars.h"
#include "StandardRecord/Proxy/FwdDeclare.h"

namespace nuonev1
{
  extern const ana::Var kAll;

  //////////////////////////////////////////////////////////////////////////////
  /////                                                                    /////
  /////              Useful TRUTH information from rec.mc.nu               /////
  /////                                                                    /////
  //////////////////////////////////////////////////////////////////////////////
  extern const ana::Var kNuVtxX;
  extern const ana::Var kNuVtxY;
  extern const ana::Var kNuVtxZ;
  extern const ana::Var kNuIntType; ///< interaction type - depreciated
  extern const ana::Var kIsCCVar;
  extern const ana::Var kNuPdgorig;
  extern const ana::Var kNuTgtZ;
  extern const ana::Var kNuTgtA;
  extern const ana::Var kNuX;
  extern const ana::Var kNuY;
  extern const ana::Var kIsVtxCont;
  extern const ana::Var kNuSlcEff; ///< slice efficiency for all events
  extern const ana::Var kNuonESlcEff_OV; ///< slice efficiency for overlay nuonev1 events
  extern const ana::Var kNuonESlcEff; ///< slice efficiency for nuonev1 events
  extern const ana::Var kTrueElectronTheta; ///< true angle between electron and beam directions
  extern const ana::Var kNTrueElectrons; ///< number of true electron primaries
  extern const ana::Var kTrueElectronE; ///< true electron energy
  extern const ana::Var kTrueElectronIdx; ///< Index of the true electron primary
  /// true electron energy multiplied by electron angle squared
  const ana::Var kTrueElectronEThetaSq = kTrueElectronE *
                                         kTrueElectronTheta *
                                         kTrueElectronTheta;
  extern const ana::Var kPrimPDG; ///< pdg of the first true primary

  //////////////////////////////////////////////////////////////////////////////
  /////                                                                    /////
  /////           Useful TRUTH information from fuzzyk.png.truth           /////
  /////                                                                    /////
  //////////////////////////////////////////////////////////////////////////////
  extern const ana::Var kTrueElIdx; ///< true prong index belonging to an electron
  extern const ana::Var kPrimPDG_FuzzyK; ///< pdg of the first fuzzyK prong
  extern const ana::Var kMotherPrimPDG_FuzzyK; ///< pdg of the first prong's mother (the particle produced in the neutrino interaction)
  extern const ana::Var kMotherSecPDG_FuzzyK; ///< similar to kMotherPrimPDG but for the second prong
  extern const ana::Var kPrimEff; ///< true Edep collection efficiency
  extern const ana::Var kPrimPur; ///< true Edep purity
  extern const ana::Var kTrueElectronE_FuzzyK; ///< true electron energy from the fuzzyK prong (for LDM)

  //////////////////////////////////////////////////////////////////////////////
  /////                                                                    /////
  /////                       Reconstructed variables                      /////
  /////                                                                    /////
  //////////////////////////////////////////////////////////////////////////////
  // Slice information:
  extern const ana::Var kNSlcHits;
  extern const ana::Var kNSlcContPlanes;
  extern const ana::Var kClosestSliceTime;

  // Track information:
  extern const ana::Var kNKalmanTracks;
  extern const ana::Var kBestMuonTrkID;
  extern const ana::Var kNCosmicTracks;
  extern const ana::Var kBestMuonTrkStopZ;
  extern const ana::Var kBestMuonTrkYPos;
  extern const ana::Var kBestMuonTrkBakCellND;
  extern const ana::Var kBestMuonTrkFwdCellND;

  // Vertex information:
  extern const ana::Var kVtxIsValid;
  extern const ana::Var kVtxX;
  extern const ana::Var kVtxY;
  extern const ana::Var kVtxZ;

  // Prong and shower information
  extern const ana::Var kNPng; ///< number of prongs
  extern const ana::Var kNPng2D; ///< number of 2D prongs

  extern const ana::Var kNShw; ///< number of showers
  extern const ana::Var kNPlane; ///< number of planes of primary shower
  extern const ana::Var kNPlaneLongest; ///< number of planes of longest shower
  extern const ana::Var kNHits; ///< number of hits for primary shower
  extern const ana::Var kNAllHits; ///< summed hits for all shower
  extern const ana::Var kNHitsX; ///< number of X hits for primary shower
  extern const ana::Var kNAllHitsX; ///< summed X hits for all shower
  extern const ana::Var kNHitsY; ///< number of Y hits for primary shower
  extern const ana::Var kNAllHitsY; ///< summed Y hits for all shower
  extern const ana::Var kSlcHitsPerPlane; ///< number of slice hits per plane
  extern const ana::Var kHitsPerPlane; ///< number of shower hits per plane
  extern const ana::Var kHitAsymmetry; ///< X-Y assymetry for shower hits
  extern const ana::Var kHitsInSlice; ///< portion of primary shower's hits in slice hits
  extern const ana::Var kAllHitsInSlice; ///< portion of all shower hits in slice hits

  extern const ana::Var kShwLen; ///< length of primary shower
  extern const ana::Var kLongestShwLen; ///< length of longest shower
  extern const ana::Var kShwWidth; ///< width of primary shower
  extern const ana::Var kShwMaxPlaneCont; ///< maximum number of contiguous planes in shower
  extern const ana::Var kShwMaxPlaneGap; ///< maximum number of gapped planes in shower
  extern const ana::Var kShwDirX; ///< X direction of primary shower
  extern const ana::Var kShwDirY; ///< Y direction of primary shower
  extern const ana::Var kShwDirZ; ///< Z direction of primary shower
  extern const ana::Var kShwAngle; ///< angle between two main showers

  // Extreme positions of reconstructed showers
  // Used for containment cuts
  extern const ana::Var kMinX;
  extern const ana::Var kMaxX;
  extern const ana::Var kMinY;
  extern const ana::Var kMaxY;
  extern const ana::Var kMinZ;
  extern const ana::Var kMaxZ;

  // shower start positions
  extern const ana::Var kShwStartX;
  extern const ana::Var kShwStartY;
  extern const ana::Var kShwStartZ;

  // energy of the primary shower
  extern const ana::Var kShwCalE; ///< energy based on summed calibrated deposited charge [GeV]
  extern const ana::Var kShwE; ///< reconstructed shower energy [GeV]
  extern const ana::Var kShwDepE; ///< total energy deposited in shower [GeV]
  extern const ana::Var kShwHadE; ///< reconstructed shower hadronic energy [GeV]

  // shower lid information:
  extern const ana::Var kShwEFrac; ///< fraction of energy of leading shower out of total energy of slice
  extern const ana::Var kEvtx; ///< Energy of slice in vertex region
  extern const ana::Var kGap; ///< gap from vertex to start of shower
  extern const ana::Var kShwIsMuon; ///< showerLID boolean to distinguish muons from electrons
  extern const ana::Var kShwCosTheta; ///< cosine of track with respest to beam direction

  // energy and angle resolution variables
  extern const ana::Var kTrueElectronRecoTheta;
  extern const ana::Var kTrueElectronRecoEFHCTuned;
  extern const ana::Var kTrueElectronRecoShwE;
  extern const ana::Var kTrueElectronRecoCalE;
  extern const ana::Var kTrueElectronRecoRegCVNProngE;

  // CVN variables from the SRNuonEResult class
  // Developed by Wenjie and Yiwen (doc-db:49767)
  extern const ana::Var kNuoneID; ///< likelihood of nu-on-e event
  extern const ana::Var kEpi0ID; ///< likelihood primary prong is a pi0

  // other selection variables
  extern const ana::Var kNHitsPerPlane; ///< number of hits per plane
  extern const ana::Var kNPlanesToFront; ///< number of planes to front of det.
  extern const ana::Var kRemidPID;
  extern const ana::Var kNumuTrkE;

  /// electron energy multiplied by electron angle from the beam direction squared
  /// This variable is used to effectively distinguish nu-on-e from CC events
  /// as nu-on-e events have a forward going angle dependence
  /// WARNING: backwards-going showers have Theta->3.14, therefore large ETh2
  /// If you want to treat forward and backward going showers the same use kEAbsTh2
  extern const ana::Var kETheta2;
  extern const ana::Var kEAbsTh2; ///< calE x abs(th)^2, where th is the angle from the beam dir
  extern const ana::Var kTheta2; ///< reconstructed angle between electron and beam directions (in rad)
  extern const ana::Var kTheta;


  /// vertex energy (GeV) calculated using all 3D prong hits for 10cm^3 around vertex
  /// Developed by Chatura Kuruppu (doc-db:47585) as part of NDRecoVertexObj class,
  /// used by Athula (singlesCVN) for event selection
  extern const ana::Var kProng3DvertexEnergyVol10;

  // maxima of CVN PID outputs over all fuzzyK prongs
  extern const ana::Var kProngCVNEle; ///< maximum electron likelihood
  extern const ana::Var kProngCVNElIdx; ///< idx of max electron likelihood prong
  extern const ana::Var kProngCVNMuon; ///< maximum muon likelihood
  extern const ana::Var kProngCVNPhoton; ///< maximum photon likelihood
  extern const ana::Var kProngCVNPhotonPlusEle; ///< sum of maximum photon and electron likelihoods

  /// hadronic energy calculated as total calorimetric energy - electromagnetic calE
  /// uses energy based on summed calibrated deposited charge [GeV] from fuzzyK
  /// and CVN scores from SRCVNParticleResult also from fuzzyK
  extern const ana::Var kCVNhadE;

  /// single particle-trained prong CVN, Electron/Photon/Proton/Pion/Muon (doc-db:51176)
  extern const ana::Var k5labelEleID;
} // end of namespace
