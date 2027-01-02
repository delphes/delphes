#############################################################################################
# ATLAS detector, LHC Run 2 (13 TeV, 2015-2018)
#
# Object definitions: electrons Medium ID + Loose isolation, muons Medium ID + Loose isolation,
# photons Tight ID + Loose isolation, particle-flow anti-kt R=0.4 jets, DL1r b-tagging at 77%,
# RNN tau identification at Medium, Tight ETmiss with a track-based soft term.
#
# Pile-up events are not simulated, but the efficiencies and resolutions already contain the average Run 2 pile-up (<mu> = 34).
#
# The generator must keep particles with c*tau > 10 mm stable, as in the ATLAS particle-level
# definitions. K0S and Lambda that decay before the calorimeter are otherwise lost. For Pythia 8:
#   ParticleDecays:limitTau0 = on
#   ParticleDecays:tau0Max = 10.
#
# The numbers are derived from the ATLAS publication quoted next to them. Exceptions, marked in place:
# the hadronic and forward calorimeter resolution is the one of delphes_card_ATLAS.tcl, and the jet
# scale and smearing formulas are tuned so that this card reproduces the published jet performance.
# The digitised input, the fits, the validation and the known limitations are at
# https://github.com/sherkaicode/delphes-atlas-run2
#
# References
#   [DET]   JINST 3 (2008) S08003         The ATLAS experiment at the CERN LHC
#   [CSC]   arXiv:0901.0512               Expected performance of the ATLAS experiment
#   [MB]    arXiv:1602.01633              Charged-particle distributions at 13 TeV
#   [TRK]   arXiv:2605.07585              Run 2 track reconstruction performance
#   [EGAM]  arXiv:1908.00005              Electron and photon performance, 2015-2017 data
#   [EGCAL] arXiv:1812.03848              Electron and photon energy calibration, 2015-2016 data
#   [MUON]  arXiv:2012.00578              Muon reconstruction and identification, full Run 2
#   [MUCAL] arXiv:2212.07338              Muon momentum calibration, full Run 2
#   [JET]   arXiv:2007.02645              Jet energy scale and resolution, 2015-2017 data
#   [BTAG]  arXiv:2211.16345              Flavour-tagging algorithms, full Run 2
#   [TAU]   arXiv:2303.05441              quotes the RNN tau working points
#   [MET]   arXiv:2402.05858              Missing transverse momentum, full Run 2
#############################################################################################

#######################################
# Order of execution of various modules
#######################################

set ExecutionPath {
  ParticlePropagator

  ChargedHadronTrackingEfficiency
  ElectronTrackingEfficiency
  MuonTrackingEfficiency

  ChargedHadronSmearing
  ElectronSmearing
  MuonSmearing

  TrackMerger

  ECal
  HCal

  Calorimeter
  EFlowMerger
  EFlowFilter
  ChargedHadronFilter
  JetInputFilter

  PhotonEfficiency
  PhotonTrackIsolation
  PhotonIsolation

  ElectronEfficiency
  ElectronTrackIsolation
  ElectronIsolation

  MuonEfficiency
  MuonTrackIsolation
  MuonIsolation

  NeutrinoFilter
  GenJetInputFilter
  GenJetFinder
  GenMissingET

  FastJetFinder
  JetEnergyScale
  JetEnergyResolution
  JetSelection

  JetFlavorAssociation
  BTagging
  TauTagging

  UniqueObjectFinder

  METPhotonSelection
  METJetSelection
  METJetFinder
  METJetTracks
  METTracksOutsideJets
  METObjectFinder
  MissingET

  ScalarHT

  TreeWriter
}

#################################
# Propagate particles in cylinder
#################################

module ParticlePropagator ParticlePropagator {
  set InputArray Delphes/stableParticles

  set OutputArray stableParticles
  set ChargedHadronOutputArray chargedHadrons
  set ElectronOutputArray electrons
  set MuonOutputArray muons

  # radius of the magnetic field coverage, in m [DET]
  set Radius 1.15
  # half-length of the magnetic field coverage, in m [DET]
  set HalfLength 3.51

  # magnetic field
  set Bz 2.0
}

####################################
# Charged hadron tracking efficiency
####################################

module Efficiency ChargedHadronTrackingEfficiency {
  set InputArray ParticlePropagator/chargedHadrons
  set OutputArray chargedHadrons

  # [MB] fig. 2, primary charged particles with pT > 0.5 GeV
  # the figure gives the eta and pT projections only, hence eff(eta) * eff(pT) / average
  set EfficiencyFormula {
    (
    (abs(eta) <= 0.6)                   * (0.879) +
    (abs(eta) > 0.6 && abs(eta) <= 1)   * (0.865) +
    (abs(eta) > 1 && abs(eta) <= 1.3)   * (0.826) +
    (abs(eta) > 1.3 && abs(eta) <= 1.6) * (0.792) +
    (abs(eta) > 1.6 && abs(eta) <= 1.8) * (0.769) +
    (abs(eta) > 1.8 && abs(eta) <= 2.1) * (0.747) +
    (abs(eta) > 2.1 && abs(eta) <= 2.3) * (0.753) +
    (abs(eta) > 2.3 && abs(eta) <= 2.5) * (0.690)
    ) * (
    (pt > 0.5 && pt <= 0.7) * (0.961) +
    (pt > 0.7 && pt <= 1)   * (0.979) +
    (pt > 1 && pt <= 1.5)   * (0.997) +
    (pt > 1.5 && pt <= 2)   * (1.013) +
    (pt > 2 && pt <= 3)     * (1.027) +
    (pt > 3 && pt <= 5)     * (1.044) +
    (pt > 5 && pt <= 10)    * (1.060) +
    (pt > 10 && pt <= 20)   * (1.060) +
    (pt > 20)               * (1.076)
    )
  }
}

##############################
# Electron tracking efficiency
##############################

module Efficiency ElectronTrackingEfficiency {
  set InputArray ParticlePropagator/electrons
  set OutputArray electrons

  # [EGAM] fig. 5, includes the efficiency of the cluster and of the track matching
  set EfficiencyFormula {
    (abs(eta) <= 2.5) * (
    (pt > 2 && pt <= 2.5) * (0.003) +
    (pt > 2.5 && pt <= 3) * (0.049) +
    (pt > 3 && pt <= 3.5) * (0.203) +
    (pt > 3.5 && pt <= 4) * (0.388) +
    (pt > 4 && pt <= 4.5) * (0.547) +
    (pt > 4.5 && pt <= 5) * (0.662) +
    (pt > 5 && pt <= 6)   * (0.778) +
    (pt > 6 && pt <= 7)   * (0.862) +
    (pt > 7 && pt <= 8)   * (0.900) +
    (pt > 8 && pt <= 10)  * (0.928) +
    (pt > 10 && pt <= 12) * (0.945) +
    (pt > 12 && pt <= 15) * (0.956) +
    (pt > 15 && pt <= 20) * (0.967) +
    (pt > 20)             * (0.974)
    )
  }
}

##########################
# Muon tracking efficiency
##########################

module Efficiency MuonTrackingEfficiency {
  set InputArray ParticlePropagator/muons
  set OutputArray muons

  # inner detector [TRK]
  # the muon spectrometer alone covers 2.5 < |eta| < 2.7, its efficiency is included in MuonEfficiency
  set EfficiencyFormula {
    (abs(eta) <= 2.5)                   * (pt > 0.5) * (0.998) +
    (abs(eta) > 2.5 && abs(eta) <= 2.7) * (pt > 3.0) * (1.000)
  }
}

############################
# Track parameter resolution
############################

# D0 and DZ in mm: fitted to [TRK] fig. 21 (2018 data, |eta| < 0.8), eta dependence from [TRK] fig. 15a,b
set D0Resolution {
    sqrt( 0.0100^2 + (0.0606^2/pt^2 + 0.0324^2/pt) * (
    (abs(eta) <= 0.95)                    * (1.00) +
    (abs(eta) > 0.95 && abs(eta) <= 1.25) * (1.15) +
    (abs(eta) > 1.25 && abs(eta) <= 1.55) * (1.33) +
    (abs(eta) > 1.55 && abs(eta) <= 1.9)  * (1.64) +
    (abs(eta) > 1.9 && abs(eta) <= 2.2)   * (2.03) +
    (abs(eta) > 2.2)                      * (2.49)
    )^2 )
}

set DZResolution {
    sqrt( 0.0641^2 + (0.1016^2/pt^2 + 0.0608^2/pt) * (
    (abs(eta) <= 0.95)                    * (1.00) +
    (abs(eta) > 0.95 && abs(eta) <= 1.25) * (1.19) +
    (abs(eta) > 1.25 && abs(eta) <= 1.55) * (1.57) +
    (abs(eta) > 1.55 && abs(eta) <= 1.9)  * (2.35) +
    (abs(eta) > 1.9 && abs(eta) <= 2.2)   * (3.65) +
    (abs(eta) > 2.2)                      * (6.03)
    )^2 )
}

# [CSC] table 3
set CtgThetaResolution {
    (abs(eta) <= 1.5) * 0.7e-3 * sqrt(1.0 +  5.0^2/pt^2) +
    (abs(eta) >  1.5) * 1.2e-3 * sqrt(1.0 + 10.0^2/pt^2)
}

set PhiResolution {
    (abs(eta) <= 1.5) * 70.0e-6 * sqrt(1.0 + 39.0^2/pt^2) +
    (abs(eta) >  1.5) * 92.0e-6 * sqrt(1.0 + 49.0^2/pt^2)
}

####################################
# Track smearing for charged hadrons
####################################

module TrackSmearing ChargedHadronSmearing {
  set InputArray ChargedHadronTrackingEfficiency/chargedHadrons
  set OutputArray chargedHadrons

  set D0ResolutionFormula $::D0Resolution
  set DZResolutionFormula $::DZResolution
  set CtgThetaResolutionFormula $::CtgThetaResolution
  set PhiResolutionFormula $::PhiResolution

  # inner detector tracks, [MUCAL] fig. 4, eta dependence of the constant term from [TRK] fig. 15c
  set PResolutionFormula {
    sqrt( (
    (abs(eta) <= 0.6)                     * (0.0175) +
    (abs(eta) > 0.6 && abs(eta) <= 0.95)  * (0.0226) +
    (abs(eta) > 0.95 && abs(eta) <= 1.25) * (0.0267) +
    (abs(eta) > 1.25 && abs(eta) <= 1.55) * (0.0316) +
    (abs(eta) > 1.55 && abs(eta) <= 1.9)  * (0.0378) +
    (abs(eta) > 1.9 && abs(eta) <= 2.2)   * (0.0415) +
    (abs(eta) > 2.2 && abs(eta) <= 2.5)   * (0.0575)
    )^2 + pt^2 * (
    (abs(eta) <= 1.05) * (4.2e-4) +
    (abs(eta) >  1.05) * (6.6e-4)
    )^2 )
  }
}

##############################
# Track smearing for electrons
##############################

module TrackSmearing ElectronSmearing {
  set InputArray ElectronTrackingEfficiency/electrons
  set OutputArray electrons

  set D0ResolutionFormula $::D0Resolution
  set DZResolutionFormula $::DZResolution
  set CtgThetaResolutionFormula $::CtgThetaResolution
  set PhiResolutionFormula $::PhiResolution

  # calorimeter resolution, includes 0.55 GeV of pile-up noise and the in situ constant term, [EGAM] fig. 8 and 9b
  # [EGAM] fig. 7a,b only covers 0.8 < |eta| < 1.37 and 2.0 < |eta| < 2.2
  # elsewhere [EGCAL] fig. 2a, converted from fixed-size clusters to the superclusters of [EGAM]
  set PResolutionFormula {
    sqrt( (
    (abs(eta) <= 0.6)                     * (0.0070) +
    (abs(eta) > 0.6 && abs(eta) <= 0.8)   * (0.0080) +
    (abs(eta) > 0.8 && abs(eta) <= 1.2)   * (0.0082) +
    (abs(eta) > 1.2 && abs(eta) <= 1.37)  * (0.0139) +
    (abs(eta) > 1.37 && abs(eta) <= 1.55) * (0.0213) +
    (abs(eta) > 1.55 && abs(eta) <= 1.8)  * (0.0152) +
    (abs(eta) > 1.8 && abs(eta) <= 2.0)   * (0.0108) +
    (abs(eta) > 2.0 && abs(eta) <= 2.2)   * (0.0106) +
    (abs(eta) > 2.2 && abs(eta) <= 2.3)   * (0.0108) +
    (abs(eta) > 2.3)                      * (0.0245)
    )^2 + (
    (abs(eta) <= 0.6)                     * (0.091) +
    (abs(eta) > 0.6 && abs(eta) <= 0.8)   * (0.112) +
    (abs(eta) > 0.8 && abs(eta) <= 1.37)  * (0.171) +
    (abs(eta) > 1.37 && abs(eta) <= 1.55) * (0.316) +
    (abs(eta) > 1.55 && abs(eta) <= 1.8)  * (0.287) +
    (abs(eta) > 1.8 && abs(eta) <= 2.0)   * (0.189) +
    (abs(eta) > 2.0 && abs(eta) <= 2.2)   * (0.205) +
    (abs(eta) > 2.2)                      * (0.167)
    )^2/energy + (
    (abs(eta) <= 0.6)                     * (0.660) +
    (abs(eta) > 0.6 && abs(eta) <= 0.8)   * (0.741) +
    (abs(eta) > 0.8 && abs(eta) <= 1.37)  * (0.807) +
    (abs(eta) > 1.37 && abs(eta) <= 1.55) * (0.816) +
    (abs(eta) > 1.55 && abs(eta) <= 1.8)  * (0.893) +
    (abs(eta) > 1.8 && abs(eta) <= 2.0)   * (0.773) +
    (abs(eta) > 2.0 && abs(eta) <= 2.2)   * (0.627) +
    (abs(eta) > 2.2)                      * (0.647)
    )^2/pt^2 )
  }
}

##########################
# Track smearing for muons
##########################

module TrackSmearing MuonSmearing {
  set InputArray MuonTrackingEfficiency/muons
  set OutputArray muons

  set D0ResolutionFormula $::D0Resolution
  set DZResolutionFormula $::DZResolution
  set CtgThetaResolutionFormula $::CtgThetaResolution
  set PhiResolutionFormula $::PhiResolution

  # inner detector and muon spectrometer combined, [MUCAL] fig. 4
  # eta dependence inside the two regions from the J/psi and Z widths, [MUCAL] fig. 7
  # muon spectrometer alone above |eta| = 2.5, [MUCAL] fig. 4b
  set PResolutionFormula {
    (abs(eta) <= 1.05) *
      ( (abs(eta) <= 0.7) * (0.954) + (abs(eta) > 0.7) * (1.079) ) *
      1.0/sqrt( 1.0/(0.0191^2 + 3.72e-4^2*pt^2) + 1.0/(0.454^2/pt^2 + 0.0435^2 + 1.60e-4^2*pt^2) ) +
    (abs(eta) > 1.05 && abs(eta) <= 2.5) *
      ( (abs(eta) <= 1.3) * (0.890) + (abs(eta) > 1.3) * (1.023) ) *
      1.0/sqrt( 1.0/(0.0345^2 + 5.63e-4^2*pt^2) + 1.0/(0.200^2/pt^2 + 0.0532^2 + 2.13e-4^2*pt^2) ) +
    (abs(eta) > 2.5) * sqrt(0.0495^2 + 2.16e-4^2*pt^2)
  }
}

##############
# Track merger
##############

module Merger TrackMerger {
# add InputArray InputArray
  add InputArray ChargedHadronSmearing/chargedHadrons
  add InputArray ElectronSmearing/electrons
  add InputArray MuonSmearing/muons
  set OutputArray tracks
}

#############
#   ECAL
#############

module SimpleCalorimeter ECal {
  set ParticleInputArray ParticlePropagator/stableParticles
  set TrackInputArray TrackMerger/tracks

  set TowerOutputArray ecalTowers
  set EFlowTrackOutputArray eflowTracks
  set EFlowTowerOutputArray eflowPhotons

  set IsEcal true

  set EnergyMin 0.5
  set EnergySignificanceMin 2.0

  set SmearTowerCenter true

  # granularity from [DET]
  # the number of phi bins applies to the tower below the given eta edge

  # strips of the first layer in eta, needed to separate the photons of pi0 decays, and second layer in phi
  # 0.025/8 for |eta| < 1.4 and 1.5-1.8, 0.025/6 for 1.8-2.0, 0.025/4 for 2.0-2.4, 0.025 elsewhere [CSC]
  set strips {1.425 1.45 1.475 1.5 2.425 2.45 2.475}
  for {set i 1} {$i <= 448} {incr i} { lappend strips [expr {$i / 320.0}] }
  for {set i 481} {$i <= 576} {incr i} { lappend strips [expr {$i / 320.0}] }
  for {set i 433} {$i <= 480} {incr i} { lappend strips [expr {$i / 240.0}] }
  for {set i 321} {$i <= 384} {incr i} { lappend strips [expr {$i / 160.0}] }
  foreach eta $strips {
    add EtaPhiBins $eta 256
    add EtaPhiBins [expr {-$eta}] 256
  }
  add EtaPhiBins 0.0 256
  add EtaPhiBins 2.5 256

  # 0.1 x 0.1 in the endcap inner wheel, 2.5 < |eta| < 3.2
  foreach eta {-3.1 -3.0 -2.9 -2.8 -2.7 -2.6 -2.5 2.6 2.7 2.8 2.9 3.0 3.1 3.2} {
    add EtaPhiBins $eta 64
  }

  # 0.2 x 0.2 in the forward calorimeter, 3.2 < |eta| < 4.9
  foreach eta {-4.9 -4.7 -4.5 -4.3 -4.1 -3.9 -3.7 -3.5 -3.35 -3.2 3.35 3.5 3.7 3.9 4.1 4.3 4.5 4.7 4.9} {
    add EtaPhiBins $eta 32
  }

  add EnergyFraction {0} {0.0}
  # energy fractions for e, gamma and pi0
  add EnergyFraction {11} {1.0}
  add EnergyFraction {22} {1.0}
  add EnergyFraction {111} {1.0}
  # energy fractions for muon, neutrinos and neutralinos
  add EnergyFraction {12} {0.0}
  add EnergyFraction {13} {0.0}
  add EnergyFraction {14} {0.0}
  add EnergyFraction {16} {0.0}
  add EnergyFraction {1000022} {0.0}
  add EnergyFraction {1000023} {0.0}
  add EnergyFraction {1000025} {0.0}
  add EnergyFraction {1000035} {0.0}
  add EnergyFraction {1000045} {0.0}
  # energy fractions for K0short and Lambda
  add EnergyFraction {310} {0.3}
  add EnergyFraction {3122} {0.3}

  # converted and unconverted photons, [EGAM] fig. 7c-f and [EGCAL] fig. 2b,c, treated like the electrons
  # above |eta| = 2.5 test beam values of delphes_card_ATLAS.tcl, the calorimeters are the same as in Run 1
  set ResolutionFormula {
    (abs(eta) <= 2.5) * sqrt( energy^2 * (
    (abs(eta) <= 0.6)                     * (0.0072) +
    (abs(eta) > 0.6 && abs(eta) <= 0.8)   * (0.0078) +
    (abs(eta) > 0.8 && abs(eta) <= 1.2)   * (0.0085) +
    (abs(eta) > 1.2 && abs(eta) <= 1.37)  * (0.0141) +
    (abs(eta) > 1.37 && abs(eta) <= 1.55) * (0.0220) +
    (abs(eta) > 1.55 && abs(eta) <= 1.8)  * (0.0151) +
    (abs(eta) > 1.8 && abs(eta) <= 2.0)   * (0.0108) +
    (abs(eta) > 2.0 && abs(eta) <= 2.2)   * (0.0107) +
    (abs(eta) > 2.2 && abs(eta) <= 2.3)   * (0.0107) +
    (abs(eta) > 2.3)                      * (0.0245)
    )^2 + energy * (
    (abs(eta) <= 0.6)                     * (0.084) +
    (abs(eta) > 0.6 && abs(eta) <= 0.8)   * (0.104) +
    (abs(eta) > 0.8 && abs(eta) <= 1.37)  * (0.135) +
    (abs(eta) > 1.37 && abs(eta) <= 1.55) * (0.280) +
    (abs(eta) > 1.55 && abs(eta) <= 1.8)  * (0.212) +
    (abs(eta) > 1.8 && abs(eta) <= 2.0)   * (0.141) +
    (abs(eta) > 2.0 && abs(eta) <= 2.2)   * (0.164) +
    (abs(eta) > 2.2)                      * (0.140)
    )^2 + cosh(eta)^2 * (
    (abs(eta) <= 0.6)                     * (0.613) +
    (abs(eta) > 0.6 && abs(eta) <= 0.8)   * (0.618) +
    (abs(eta) > 0.8 && abs(eta) <= 1.37)  * (0.637) +
    (abs(eta) > 1.37 && abs(eta) <= 1.55) * (0.619) +
    (abs(eta) > 1.55 && abs(eta) <= 1.8)  * (0.628) +
    (abs(eta) > 1.8 && abs(eta) <= 2.0)   * (0.574) +
    (abs(eta) > 2.0 && abs(eta) <= 2.2)   * (0.553) +
    (abs(eta) > 2.2)                      * (0.562)
    )^2 ) +
    (abs(eta) > 2.5 && abs(eta) <= 3.2) * sqrt(energy^2*0.0070^2 + energy*0.101^2) +
    (abs(eta) > 3.2 && abs(eta) <= 4.9) * sqrt(energy^2*0.0350^2 + energy*0.285^2)
  }
}

#############
#   HCAL
#############

module SimpleCalorimeter HCal {
  set ParticleInputArray ParticlePropagator/stableParticles
  set TrackInputArray ECal/eflowTracks

  set TowerOutputArray hcalTowers
  set EFlowTrackOutputArray eflowTracks
  set EFlowTowerOutputArray eflowNeutralHadrons

  set IsEcal false

  set EnergyMin 1.0
  set EnergySignificanceMin 2.0

  set SmearTowerCenter true

  # granularity from [DET]

  # 0.1 x 0.1 in the tile calorimeter and the hadronic endcap, |eta| < 2.5
  for {set i -24} {$i <= 25} {incr i} {
    add EtaPhiBins [expr {$i / 10.0}] 64
  }

  # 0.2 x 0.2 in the hadronic endcap, 2.5 < |eta| < 3.2, and the forward calorimeter, 3.2 < |eta| < 4.9
  foreach eta {-4.9 -4.7 -4.5 -4.3 -4.1 -3.9 -3.7 -3.5 -3.35 -3.2 -2.9 -2.7 -2.5 2.7 2.9 3.2 3.35 3.5 3.7 3.9 4.1 4.3 4.5 4.7 4.9} {
    add EtaPhiBins $eta 32
  }

  # default energy fractions {abs(PDG code)} {Fecal Fhcal}
  add EnergyFraction {0} {1.0}
  # energy fractions for e, gamma and pi0
  add EnergyFraction {11} {0.0}
  add EnergyFraction {22} {0.0}
  add EnergyFraction {111} {0.0}
  # energy fractions for muon, neutrinos and neutralinos
  add EnergyFraction {12} {0.0}
  add EnergyFraction {13} {0.0}
  add EnergyFraction {14} {0.0}
  add EnergyFraction {16} {0.0}
  add EnergyFraction {1000022} {0.0}
  add EnergyFraction {1000023} {0.0}
  add EnergyFraction {1000025} {0.0}
  add EnergyFraction {1000035} {0.0}
  add EnergyFraction {1000045} {0.0}
  # energy fractions for K0short and Lambda
  add EnergyFraction {310} {0.7}
  add EnergyFraction {3122} {0.7}

  # test beam values of delphes_card_ATLAS.tcl, the calorimeters are the same as in Run 1
  # http://arxiv.org/pdf/hep-ex/0004009v1
  # http://villaolmo.mib.infn.it/ICATPP9th_2005/Calorimetry/Schram.p.pdf
  set ResolutionFormula {
    (abs(eta) <= 1.7)                   * sqrt(energy^2*0.0302^2 + energy*0.5205^2 + 1.59^2) +
    (abs(eta) > 1.7 && abs(eta) <= 3.2) * sqrt(energy^2*0.0500^2 + energy*0.706^2) +
    (abs(eta) > 3.2 && abs(eta) <= 4.9) * sqrt(energy^2*0.0942^2 + energy*1.00^2)
  }
}

##############
# Tower merger
##############

module Merger Calorimeter {
# add InputArray InputArray
  add InputArray ECal/ecalTowers
  add InputArray HCal/hcalTowers
  set OutputArray towers
}

####################
# Energy flow merger
####################

module Merger EFlowMerger {
# add InputArray InputArray
  add InputArray HCal/eflowTracks
  add InputArray ECal/eflowPhotons
  add InputArray HCal/eflowNeutralHadrons
  set OutputArray eflow
}

####################
# Energy flow filter
####################

module PdgCodeFilter EFlowFilter {
  set InputArray EFlowMerger/eflow
  set OutputArray eflow

  add PdgCode {11}
  add PdgCode {-11}
  add PdgCode {13}
  add PdgCode {-13}
}

#######################
# Charged hadron filter
#######################

module PdgCodeFilter ChargedHadronFilter {
  set InputArray HCal/eflowTracks
  set OutputArray chargedHadrons

  add PdgCode {11}
  add PdgCode {-11}
  add PdgCode {13}
  add PdgCode {-13}
}

##################
# Jet input filter
##################

module PdgCodeFilter JetInputFilter {
  set InputArray EFlowMerger/eflow
  set OutputArray eflow

  # ATLAS jets are calibrated to particle jets without muons and neutrinos [JET]
  add PdgCode {13}
  add PdgCode {-13}
}

###################
# Photon efficiency
###################

module Efficiency PhotonEfficiency {
  set InputArray ECal/eflowPhotons
  set OutputArray photons

  # Tight identification, [EGAM] fig. 21 and 22, without the crack at 1.37 < |eta| < 1.52
  # assumes 20%, 35%, 50% and 62% of converted photons in the four eta regions
  set EfficiencyFormula {
    (abs(eta) <= 0.6) * (
    (pt > 10 && pt <= 15)   * (0.681) +
    (pt > 15 && pt <= 20)   * (0.750) +
    (pt > 20 && pt <= 25)   * (0.824) +
    (pt > 25 && pt <= 30)   * (0.846) +
    (pt > 30 && pt <= 35)   * (0.865) +
    (pt > 35 && pt <= 40)   * (0.886) +
    (pt > 40 && pt <= 45)   * (0.897) +
    (pt > 45 && pt <= 50)   * (0.910) +
    (pt > 50 && pt <= 60)   * (0.918) +
    (pt > 60 && pt <= 80)   * (0.929) +
    (pt > 80 && pt <= 100)  * (0.935) +
    (pt > 100 && pt <= 125) * (0.941) +
    (pt > 125)              * (0.939)
    ) +
    (abs(eta) > 0.6 && abs(eta) <= 1.37) * (
    (pt > 10 && pt <= 15)   * (0.603) +
    (pt > 15 && pt <= 20)   * (0.728) +
    (pt > 20 && pt <= 25)   * (0.794) +
    (pt > 25 && pt <= 30)   * (0.833) +
    (pt > 30 && pt <= 35)   * (0.853) +
    (pt > 35 && pt <= 40)   * (0.886) +
    (pt > 40 && pt <= 45)   * (0.894) +
    (pt > 45 && pt <= 50)   * (0.911) +
    (pt > 50 && pt <= 60)   * (0.921) +
    (pt > 60 && pt <= 80)   * (0.935) +
    (pt > 80 && pt <= 100)  * (0.939) +
    (pt > 100 && pt <= 125) * (0.948) +
    (pt > 125)              * (0.950)
    ) +
    (abs(eta) > 1.52 && abs(eta) <= 1.81) * (
    (pt > 10 && pt <= 15)   * (0.606) +
    (pt > 15 && pt <= 20)   * (0.733) +
    (pt > 20 && pt <= 25)   * (0.791) +
    (pt > 25 && pt <= 30)   * (0.840) +
    (pt > 30 && pt <= 35)   * (0.848) +
    (pt > 35 && pt <= 40)   * (0.872) +
    (pt > 40 && pt <= 45)   * (0.891) +
    (pt > 45 && pt <= 50)   * (0.910) +
    (pt > 50 && pt <= 60)   * (0.928) +
    (pt > 60 && pt <= 80)   * (0.937) +
    (pt > 80 && pt <= 100)  * (0.946) +
    (pt > 100 && pt <= 125) * (0.951) +
    (pt > 125)              * (0.960)
    ) +
    (abs(eta) > 1.81 && abs(eta) <= 2.37) * (
    (pt > 10 && pt <= 15)   * (0.599) +
    (pt > 15 && pt <= 20)   * (0.719) +
    (pt > 20 && pt <= 25)   * (0.795) +
    (pt > 25 && pt <= 30)   * (0.829) +
    (pt > 30 && pt <= 35)   * (0.866) +
    (pt > 35 && pt <= 40)   * (0.891) +
    (pt > 40 && pt <= 45)   * (0.901) +
    (pt > 45 && pt <= 50)   * (0.915) +
    (pt > 50 && pt <= 60)   * (0.918) +
    (pt > 60 && pt <= 80)   * (0.927) +
    (pt > 80 && pt <= 100)  * (0.938) +
    (pt > 100 && pt <= 125) * (0.941) +
    (pt > 125)              * (0.944)
    )
  }
}

##################
# Photon isolation
##################

# Loose working point [EGAM]
module Isolation PhotonTrackIsolation {
  set CandidateInputArray PhotonEfficiency/photons
  set IsolationInputArray ChargedHadronFilter/chargedHadrons
  set OutputArray photons

  set DeltaRMax 0.2
  set PTMin 1.0
  set PTRatioMax 0.05
}

module Isolation PhotonIsolation {
  set CandidateInputArray PhotonTrackIsolation/photons
  set IsolationInputArray EFlowFilter/eflow
  set OutputArray photons

  # no core is excluded, so that the second photon of a pi0 decay fails the isolation:
  # ATLAS rejects it with shower shapes, which Delphes does not simulate
  set DeltaRMax 0.2
  set PTMin 0.5
  set PTRatioMax 0.065
}

#####################
# Electron efficiency
#####################

module Efficiency ElectronEfficiency {
  # not HCal/eflowTracks, the calorimeters rescale the tracks a second time
  set InputArray ElectronSmearing/electrons
  set OutputArray electrons

  # Medium identification, [EGAM] fig. 17, eff(eta) / average * eff(ET)
  set EfficiencyFormula {
    (
    (abs(eta) <= 0.1)                     * (0.998) +
    (abs(eta) > 0.1 && abs(eta) <= 0.6)   * (1.047) +
    (abs(eta) > 0.6 && abs(eta) <= 0.8)   * (1.044) +
    (abs(eta) > 0.8 && abs(eta) <= 1.15)  * (1.031) +
    (abs(eta) > 1.15 && abs(eta) <= 1.37) * (0.998) +
    (abs(eta) > 1.37 && abs(eta) <= 1.52) * (0.940) +
    (abs(eta) > 1.52 && abs(eta) <= 1.81) * (1.009) +
    (abs(eta) > 1.81 && abs(eta) <= 2.01) * (0.972) +
    (abs(eta) > 2.01 && abs(eta) <= 2.37) * (0.945) +
    (abs(eta) > 2.37 && abs(eta) <= 2.47) * (0.893)
    ) * (
    (pt > 4.5 && pt <= 7)  * (0.791) +
    (pt > 7   && pt <= 10) * (0.798) +
    (pt > 10  && pt <= 15) * (0.816) +
    (pt > 15  && pt <= 20) * (0.753) +
    (pt > 20  && pt <= 25) * (0.795) +
    (pt > 25  && pt <= 30) * (0.828) +
    (pt > 30  && pt <= 35) * (0.848) +
    (pt > 35  && pt <= 40) * (0.869) +
    (pt > 40  && pt <= 45) * (0.882) +
    (pt > 45  && pt <= 50) * (0.888) +
    (pt > 50  && pt <= 60) * (0.898) +
    (pt > 60  && pt <= 80) * (0.917) +
    (pt > 80)              * (0.933)
    )
  }
}

####################
# Electron isolation
####################

# Loose working point [EGAM]
# the ATLAS track cone shrinks above 50 GeV, Delphes only has fixed cones
module Isolation ElectronTrackIsolation {
  set CandidateInputArray ElectronEfficiency/electrons
  set IsolationInputArray ChargedHadronFilter/chargedHadrons
  set OutputArray electrons

  set DeltaRMax 0.2
  set PTMin 1.0
  set PTRatioMax 0.15
}

module Isolation ElectronIsolation {
  set CandidateInputArray ElectronTrackIsolation/electrons
  set IsolationInputArray EFlowFilter/eflow
  set OutputArray electrons

  # ATLAS subtracts the 5x7 cells (0.125 x 0.172) around the electron, and with them its bremsstrahlung
  # and final state radiation [EGAM]
  set UseMiniCone true
  set DeltaRMin 0.08
  set DeltaRMax 0.2
  set PTMin 0.5
  set PTRatioMax 0.20
}

#################
# Muon efficiency
#################

module Efficiency MuonEfficiency {
  set InputArray MuonSmearing/muons
  set OutputArray muons

  # Medium identification, [MUON] table 1 (3-5 GeV), fig. 13 (pT) and fig. 17 (eta),
  # divided by the inner detector efficiency of MuonTrackingEfficiency
  set EfficiencyFormula {
    (
    (abs(eta) <= 0.1)                   * (0.661) +
    (abs(eta) > 0.1 && abs(eta) <= 0.9) * (0.989) +
    (abs(eta) > 0.9 && abs(eta) <= 1.3) * (0.979) +
    (abs(eta) > 1.3 && abs(eta) <= 2.5) * (0.988) +
    (abs(eta) > 2.5 && abs(eta) <= 2.6) * (0.763) +
    (abs(eta) > 2.6 && abs(eta) <= 2.7) * (0.623)
    ) * (
    (pt > 3 && pt <= 5)  * (0.722) +
    (pt > 5 && pt <= 6)  * (0.959) +
    (pt > 6 && pt <= 7)  * (0.985) +
    (pt > 7 && pt <= 10) * (0.995) +
    (pt > 10)            * (1.000)
    )
  }
}

################
# Muon isolation
################

# Loose working point, [MUON] table 2
# the ATLAS track cone shrinks above 33 GeV, Delphes only has fixed cones
module Isolation MuonTrackIsolation {
  set CandidateInputArray MuonEfficiency/muons
  set IsolationInputArray ChargedHadronFilter/chargedHadrons
  set OutputArray muons

  set DeltaRMax 0.3
  set PTMin 1.0
  set PTRatioMax 0.15
}

module Isolation MuonIsolation {
  set CandidateInputArray MuonTrackIsolation/muons
  set IsolationInputArray EFlowFilter/eflow
  set OutputArray muons

  set DeltaRMax 0.2
  set PTMin 0.5
  set PTRatioMax 0.30
}

#################
# Neutrino filter
#################

module PdgCodeFilter NeutrinoFilter {
  set InputArray Delphes/stableParticles
  set OutputArray filteredParticles

  set PTMin 0.0

  add PdgCode {12}
  add PdgCode {14}
  add PdgCode {16}
  add PdgCode {-12}
  add PdgCode {-14}
  add PdgCode {-16}
  add PdgCode {1000022}
  add PdgCode {1000023}
  add PdgCode {1000025}
  add PdgCode {1000035}
  add PdgCode {1000045}
}

######################
# Gen jet input filter
######################

module PdgCodeFilter GenJetInputFilter {
  set InputArray NeutrinoFilter/filteredParticles
  set OutputArray filteredParticles

  set PTMin 0.0

  add PdgCode {13}
  add PdgCode {-13}
}

#####################
# MC truth jet finder
#####################

module FastJetFinder GenJetFinder {
  set InputArray GenJetInputFilter/filteredParticles

  set OutputArray jets

  # algorithm: 1 CDFJetClu, 2 MidPoint, 3 SIScone, 4 kt, 5 Cambridge/Aachen, 6 antikt
  set JetAlgorithm 6
  set ParameterR 0.4

  set JetPTMin 10.0
}

#########################
# Gen Missing ET merger
########################

module Merger GenMissingET {
# add InputArray InputArray
  add InputArray NeutrinoFilter/filteredParticles
  set MomentumOutputArray momentum
}

############
# Jet finder
############

module FastJetFinder FastJetFinder {
  set InputArray JetInputFilter/eflow

  set OutputArray jets

  # algorithm: 1 CDFJetClu, 2 MidPoint, 3 SIScone, 4 kt, 5 Cambridge/Aachen, 6 antikt
  set JetAlgorithm 6
  set ParameterR 0.4

  # below the 20 GeV of JetSelection, so that jets can migrate across the threshold
  set JetPTMin 8.0
}

##################
# Jet Energy Scale
##################

module EnergyScale JetEnergyScale {
  set InputArray FastJetFinder/jets
  set OutputArray jets

  # not an ATLAS number: brings the energy flow jets of this card to the scale of the particle jets
  set ScaleFormula {
    (abs(eta) <= 0.2)                   * (1.002 + 0.173*exp(-pt/30.0) + 0.068/(1.0 + pt/100.0)) +
    (abs(eta) > 0.2 && abs(eta) <= 0.7) * (1.003 + 0.196*exp(-pt/30.0) + 0.055/(1.0 + pt/100.0)) +
    (abs(eta) > 0.7 && abs(eta) <= 1.3) * (1.002 + 0.176*exp(-pt/30.0) + 0.051/(1.0 + pt/100.0)) +
    (abs(eta) > 1.3 && abs(eta) <= 1.8) * (1.002 + 0.139*exp(-pt/30.0) + 0.045/(1.0 + pt/100.0)) +
    (abs(eta) > 1.8 && abs(eta) <= 2.5) * (1.002 + 0.086*exp(-pt/30.0) + 0.042/(1.0 + pt/100.0)) +
    (abs(eta) > 2.5 && abs(eta) <= 3.2) * (1.007 + 0.039*exp(-pt/30.0) + 0.017/(1.0 + pt/100.0)) +
    (abs(eta) > 3.2 && abs(eta) <= 3.5) * (1.009 + 0.063*exp(-pt/30.0) - 0.005/(1.0 + pt/100.0)) +
    (abs(eta) > 3.5)                    * (1.025 + 0.045*exp(-pt/30.0) - 0.021/(1.0 + pt/100.0))
  }
}

#######################
# Jet Energy Resolution
#######################

module MomentumSmearing JetEnergyResolution {
  set InputArray JetEnergyScale/jets
  set OutputArray jets

  set UseMomentumVector true

  # not an ATLAS number: smearing that the energy flow jets of this card need on top of their own
  # resolution to reach the one of ATLAS particle flow jets with pile-up, [JET] fig. 28 and 30
  set ResolutionFormula {
    (abs(eta) <= 0.2)                   * sqrt(-4.10/pt^2 + 0.824^2/pt + 0.0270^2) +
    (abs(eta) > 0.2 && abs(eta) <= 0.7) * sqrt(-3.40/pt^2 + 0.749^2/pt + 0.0282^2) +
    (abs(eta) > 0.7 && abs(eta) <= 1.3) * sqrt(-5.07/pt^2 + 0.966^2/pt + 0.0235^2) +
    (abs(eta) > 1.3 && abs(eta) <= 1.8) * sqrt(-0.82/pt^2 + 1.007^2/pt + 0.0212^2) +
    (abs(eta) > 1.8 && abs(eta) <= 2.5) * sqrt(1.15/pt^2 + 0.754^2/pt + 0.0019^2) +
    (abs(eta) > 2.5 && abs(eta) <= 3.2) * sqrt(11.09/pt^2 + 0.781^2/pt) +
    (abs(eta) > 3.2 && abs(eta) <= 3.5) * sqrt(25.43/pt^2 + 0.792^2/pt) +
    (abs(eta) > 3.5)                    * sqrt(15.78/pt^2 + 0.599^2/pt)
  }
}

###############
# Jet selection
###############

module Efficiency JetSelection {
  set InputArray JetEnergyResolution/jets
  set OutputArray jets

  set UseMomentumVector true

  # range of the ATLAS jet calibration [JET]
  set EfficiencyFormula { (abs(eta) <= 4.5) * (pt > 20.0) }
}

########################
# Jet Flavor Association
########################

module JetFlavorAssociation JetFlavorAssociation {

  set PartonInputArray Delphes/partons
  set ParticleInputArray Delphes/allParticles
  set ParticleLHEFInputArray Delphes/allParticlesLHEF
  set JetInputArray JetSelection/jets

  # ATLAS labels jets with heavy hadrons above 5 GeV within 0.3 [BTAG]
  set DeltaR 0.3
  set PartonPTMin 5.0
  set PartonEtaMax 2.5

}

###########
# b-tagging
###########

module BTagging BTagging {
  set JetInputArray JetSelection/jets

  set BitNumber 0

  # add EfficiencyFormula {abs(PDG code)} {efficiency formula as a function of eta and pt}
  # PDG code = the highest PDG code of a quark or gluon inside DeltaR cone around jet axis
  # gluon's PDG code has the lowest priority

  # DL1r, 77% operating point, [BTAG] fig. 15 (ttbar, up to 250 GeV) and fig. 12 (Z', above 250 GeV)
  # the Z' points do not join the ttbar points, so only their pT dependence is used

  # default efficiency formula (misidentification rate)
  add EfficiencyFormula {0} {
    (abs(eta) <= 2.5) * (
    (pt > 20 && pt <= 30)     * (0.00700) +
    (pt > 30 && pt <= 40)     * (0.00523) +
    (pt > 40 && pt <= 60)     * (0.00418) +
    (pt > 60 && pt <= 85)     * (0.00383) +
    (pt > 85 && pt <= 110)    * (0.00423) +
    (pt > 110 && pt <= 140)   * (0.00390) +
    (pt > 140 && pt <= 175)   * (0.00402) +
    (pt > 175 && pt <= 210)   * (0.00528) +
    (pt > 210 && pt <= 250)   * (0.00632) +
    (pt > 250 && pt <= 400)   * (0.01161) +
    (pt > 400 && pt <= 600)   * (0.02026) +
    (pt > 600 && pt <= 800)   * (0.02771) +
    (pt > 800 && pt <= 1000)  * (0.03196) +
    (pt > 1000 && pt <= 1200) * (0.03519) +
    (pt > 1200 && pt <= 1400) * (0.03620) +
    (pt > 1400 && pt <= 1500) * (0.03524) +
    (pt > 1500 && pt <= 2000) * (0.03167) +
    (pt > 2000)               * (0.04929)
    )
  }

  # efficiency formula for c-jets (misidentification rate)
  add EfficiencyFormula {4} {
    (abs(eta) <= 2.5) * (
    (pt > 20 && pt <= 30)     * (0.189) +
    (pt > 30 && pt <= 40)     * (0.191) +
    (pt > 40 && pt <= 60)     * (0.180) +
    (pt > 60 && pt <= 85)     * (0.169) +
    (pt > 85 && pt <= 110)    * (0.163) +
    (pt > 110 && pt <= 140)   * (0.159) +
    (pt > 140 && pt <= 175)   * (0.158) +
    (pt > 175 && pt <= 210)   * (0.154) +
    (pt > 210 && pt <= 250)   * (0.164) +
    (pt > 250 && pt <= 400)   * (0.170) +
    (pt > 400 && pt <= 600)   * (0.168) +
    (pt > 600 && pt <= 800)   * (0.158) +
    (pt > 800 && pt <= 1000)  * (0.149) +
    (pt > 1000 && pt <= 1200) * (0.137) +
    (pt > 1200 && pt <= 1400) * (0.128) +
    (pt > 1400 && pt <= 1500) * (0.123) +
    (pt > 1500 && pt <= 2000) * (0.121) +
    (pt > 2000)               * (0.179)
    )
  }

  # efficiency formula for b-jets
  add EfficiencyFormula {5} {
    (abs(eta) <= 2.5) * (
    (pt > 20 && pt <= 30)     * (0.667) +
    (pt > 30 && pt <= 40)     * (0.732) +
    (pt > 40 && pt <= 60)     * (0.771) +
    (pt > 60 && pt <= 85)     * (0.790) +
    (pt > 85 && pt <= 110)    * (0.801) +
    (pt > 110 && pt <= 140)   * (0.806) +
    (pt > 140 && pt <= 175)   * (0.806) +
    (pt > 175 && pt <= 210)   * (0.798) +
    (pt > 210 && pt <= 250)   * (0.795) +
    (pt > 250 && pt <= 400)   * (0.780) +
    (pt > 400 && pt <= 600)   * (0.753) +
    (pt > 600 && pt <= 800)   * (0.718) +
    (pt > 800 && pt <= 1000)  * (0.683) +
    (pt > 1000 && pt <= 1200) * (0.643) +
    (pt > 1200 && pt <= 1400) * (0.614) +
    (pt > 1400 && pt <= 1500) * (0.609) +
    (pt > 1500 && pt <= 2000) * (0.564) +
    (pt > 2000)               * (0.429)
    )
  }
}

#############
# tau-tagging
#############

module TrackCountingTauTagging TauTagging {

  set ParticleInputArray Delphes/allParticles
  set PartonInputArray Delphes/partons
  set TrackInputArray TrackMerger/tracks
  set JetInputArray JetSelection/jets

  set DeltaR 0.2
  set DeltaRTrack 0.2

  set TrackPTMin 1.0

  set TauPTMin 1.0
  set TauEtaMax 2.5

  # instructions: {n-prongs} {eff}

  # 1 - one prong efficiency
  # 2 - two or more efficiency
  # -1 - one prong mistag rate
  # -2 - two or more mistag rate

  set BitNumber 0

  # RNN, Medium working point [TAU], jet rejection 35 (1 prong) and 240 (3 prongs)
  # taus are not reconstructed in the crack, 1.37 < |eta| < 1.52
  add EfficiencyFormula {1}  { (abs(eta) <= 1.37 || (abs(eta) > 1.52 && abs(eta) <= 2.5)) * (0.75) }
  add EfficiencyFormula {2}  { (abs(eta) <= 1.37 || (abs(eta) > 1.52 && abs(eta) <= 2.5)) * (0.60) }
  add EfficiencyFormula {-1} { (abs(eta) <= 1.37 || (abs(eta) > 1.52 && abs(eta) <= 2.5)) * (0.0286) }
  add EfficiencyFormula {-2} { (abs(eta) <= 1.37 || (abs(eta) > 1.52 && abs(eta) <= 2.5)) * (0.0042) }

}

#####################################################
# Find uniquely identified photons/electrons/tau/jets
#####################################################

module UniqueObjectFinder UniqueObjectFinder {
# earlier arrays take precedence over later ones
# add InputArray InputArray OutputArray
  add InputArray ElectronIsolation/electrons electrons
  add InputArray PhotonIsolation/photons photons
  add InputArray MuonIsolation/muons muons
  add InputArray JetSelection/jets jets
}

############
# Missing ET
############

# Tight working point, [MET] table 3 and section 5
# the soft term is made of the tracks that belong to none of the selected objects
module Efficiency METPhotonSelection {
  set InputArray PhotonIsolation/photons
  set OutputArray photons

  set EfficiencyFormula { (pt > 25.0) }
}

module Efficiency METJetSelection {
  set InputArray JetSelection/jets
  set OutputArray jets

  set UseMomentumVector true

  set EfficiencyFormula { (abs(eta) <= 2.4) * (pt > 20.0) + (abs(eta) > 2.4) * (pt > 30.0) }
}

module UniqueObjectFinder METJetFinder {
# earlier arrays take precedence over later ones
# add InputArray InputArray OutputArray
  add InputArray ElectronIsolation/electrons electrons
  add InputArray METPhotonSelection/photons photons
  add InputArray METJetSelection/jets jets
}

module ConstituentFilter METJetTracks {
  add JetInputArray METJetFinder/jets

# add ConstituentInputArray InputArray OutputArray
  add ConstituentInputArray HCal/eflowTracks tracks
}

module UniqueObjectFinder METTracksOutsideJets {
  set UseUniqueID true

  add InputArray METJetTracks/tracks jetTracks
  add InputArray HCal/eflowTracks tracks
}

module UniqueObjectFinder METObjectFinder {
  add InputArray ElectronIsolation/electrons electrons
  add InputArray METPhotonSelection/photons photons
  add InputArray MuonEfficiency/muons muons
  add InputArray METTracksOutsideJets/tracks softTracks
}

module Merger MissingET {
# add InputArray InputArray
  add InputArray METObjectFinder/electrons
  add InputArray METObjectFinder/photons
  add InputArray METObjectFinder/muons
  add InputArray METJetFinder/jets
  add InputArray METObjectFinder/softTracks
  set MomentumOutputArray momentum
}

##################
# Scalar HT merger
##################

module Merger ScalarHT {
# add InputArray InputArray
  add InputArray UniqueObjectFinder/jets
  add InputArray UniqueObjectFinder/electrons
  add InputArray UniqueObjectFinder/photons
  add InputArray UniqueObjectFinder/muons
  set EnergyOutputArray energy
}

##################
# ROOT tree writer
##################

# tracks, towers and eflow objects are stored by default in the output.
# to reduce the size of the output, comment out the relevant "add Branch ..." lines.

module TreeWriter TreeWriter {
# add Branch InputArray BranchName BranchClass
  add Branch Delphes/allParticles Particle GenParticle

  add Branch TrackMerger/tracks Track Track
  add Branch Calorimeter/towers Tower Tower

  add Branch HCal/eflowTracks EFlowTrack Track
  add Branch ECal/eflowPhotons EFlowPhoton Tower
  add Branch HCal/eflowNeutralHadrons EFlowNeutralHadron Tower

  add Branch GenJetFinder/jets GenJet Jet
  add Branch GenMissingET/momentum GenMissingET MissingET

  add Branch UniqueObjectFinder/jets Jet Jet
  add Branch UniqueObjectFinder/electrons Electron Electron
  add Branch UniqueObjectFinder/photons Photon Photon
  add Branch UniqueObjectFinder/muons Muon Muon
  add Branch MissingET/momentum MissingET MissingET
  add Branch ScalarHT/energy ScalarHT ScalarHT
}
