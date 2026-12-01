/*
 *  Delphes: a framework for fast simulation of a generic collider experiment
 *  Copyright (C) 2012-2014  Universite catholique de Louvain (UCL), Belgium
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef ARCTracing_h
#define ARCTracing_h

/** \class ARCTracing
 *
 *  Ray-tracing fast simulation of a RICH made of cells (mirror + photosensor array per cell, gas and aerogel radiators),
 *  such as the ARC (Array of RICH Cells); cards/delphes_card_ALFA.tcl is the first user.
 *
 *  Unlike a parametrised response fitted to the full simulation of one geometry, this module models the
 *  detector: for every charged track it
 *   1. builds the ARC cells from card parameters (vessel, hexagonal cell layout, and per cell type the mirror radius and
 *      centre and the SiPM array offset and tilt, as the k4geo ARC_geo_o1_v01 construction), finds the cell the helix
 *      enters (barrel or endcap) and works in that cell's optical frame;
 *   2. generates the Cherenkov photons along the helix in the aerogel slab and in the gas with the Frank-Tamm yield,
 *      the SiPM PDE and the mirror reflectivity, with the photon energy sampled from the detected spectrum, so that the
 *      dispersion n(E) of each radiator (chromatic error), the thresholds and the yield vs beta come out by themselves;
 *   3. traces every photon: refraction out of the aerogel, absorption and Rayleigh scattering in it, reflection on the
 *      first spherical-cap mirror it meets (its own cell's or a neighbour's), the way back through the aerogel, the SiPM
 *      array of that cell or a neighbouring one (lost if outside),
 *      and the pixel: a ring that falls off the array, a ring larger than the sensor, a track that bends, are all modelled;
 *   4. reconstructs the Cherenkov angle of every pixel hit exactly as the full-simulation analysis does (inverse ray
 *      tracing from the pixel centre on the sensor face, emission assumed at mid-radiator on the track; the reflection point
 *      on the mirror is solved in 2D with Newton steps or in 3D by bisection, parameter ReflectionSolver), and
 *   5. gives the measured Cherenkov angle and the number of photo-electrons of the ring of each radiator. The pi, K and p
 *      hypotheses are only used to find the rings; no identification is stored.
 *
 *  Geometry, gas and aerogel (index tables, dispersion, thickness, scattering), magnetic field, sensor size, pixel pitch,
 *  mirror curvature and photon-detection efficiency are card parameters and tables; no external file is needed. Cells come
 *  from the k4geo-like construction (BarrelCellTypes, EndcapCells), from single "add Cell" lines of any layout, or from a
 *  CellFile, in any combination; DumpCellsFile writes the cells in the "add Cell" form. Optical tables come from
 *  "add OpticsTable" lines or an OpticsFile. The module does not check a layout for overlaps or validate a new design.
 *
 *  \author Apranik Fatehi
 */

#include "classes/DelphesModule.h"

#include <fstream>
#include <string>
#include <vector>

class TIterator;
class TObjArray;
class TRandom3;
class Candidate;

class ARCTracing: public DelphesModule
{
public:
  ARCTracing();
  ~ARCTracing();

  void Init();
  void Process();
  void Finish();

  // types (public: the ROOT dictionary of the module sees them)
  enum { kGas = 0, kAerogel = 1 };
  enum { kBarrel = 0, kEndcap = 1 };
  enum { kNewton2D = 0, kBisection3D = 1 }; // ReflectionSolver

  // tabulated optical property vs photon energy [eV], linear interpolation, no extrapolation
  struct Table
  {
    std::vector<double> e, v;
    double Eval(double x) const;
    bool Ok() const { return e.size() >= 2; }
  };

  // one placed cell, with its optics in the cell frame (mm): z along the cell axis, x along the mirror offset
  struct Cell
  {
    int region, side;
    double O[3], ex[3], ey[3], ez[3]; // frame in world coordinates
    double C[3], R; // mirror centre, reflecting radius
    double S[3], sex[3], sey[3], sez[3], hs[3]; // sensor face centre, axes (sez: normal pointing to the mirror), half sizes
    double aeroZ, aeroHalf; // aerogel slab
    double phi0, zmin, zmax, apothem; // hexagonal cell: vertex direction, axial extent, apothem (at zmin in the barrel)
    double phiAxis, zAxis; // for the barrel pre-selection
    double hexCos[3], hexSin[3]; // normals of the hexagon sides (from phi0)
  };

  // helix from the production vertex, parametrised by the transverse path length sT (mm)
  struct Helix
  {
    double x0, y0, z0, phi0, rc, q, pt, pz, p;
    double c0, s0; // cosine and sine of phi0
    bool straight;
    void Point(double sT, double *P, double *T) const;
  };

  struct Radiator
  {
    Table n, abs, ray;
    double indexScale, thickness;
    std::vector<double> gridE, gridN, gridW, gridInvN2; // energy grid for the yield integral and the energy sampling
  };

  struct Photon
  {
    double thetaGas, thetaAero; // reconstructed angle under each radiator hypothesis [rad]
  };

private:
  void ReadTables(const char *file);
  void ReadTablesFromCard();
  void ReadCells(const char *file);
  void BuildCells();
  void ReadInlineCells();
  void AddCell(int region, const double *raw);
  const Table *FindTable(const std::string &name) const;
  void BuildGrid(Radiator &r, const Table &pde, const Table &refl);
  double Yield(const Radiator &r, double beta, std::vector<double> *cdf) const; // detected photons per mm of path
  double SampleEnergy(const Radiator &r, const std::vector<double> &cdf) const;

  void ToLocal(const Cell &c, const double *P, double *L) const;
  void VecToLocal(const Cell &c, const double *V, double *L) const;
  bool InHex(double x, double y, double a, const Cell &c) const;
  double HexDist(double x, double y, double a, const Cell &c) const;
  const Cell *FindCell(const Helix &h, double &sTentry) const;
  double SolvePlane(const Helix &h, const Cell &c, double zloc, double sT0, bool &ok) const;
  double SolveSphere(const Helix &h, const Cell &c, double sT0, bool &ok) const;
  double SolveRadius(const Helix &h, double r, bool &ok) const;

  bool TracePhoton(const Cell &c, int rad, double beta, double *P, double *T, double energy, double *D, int *cellDet = 0);
  bool RefractZ(double *k, double n1, double n2) const;
  int SlabTransport(double *Q, double *k, double zBot, double zTop, double lAbs, double lRay) const;
  void RayleighScatter(double *k) const;
  bool ReflectionNewton(const Cell &c, const double *e1, const double *e2, double eLen, double p1, double p2, double betaD, double *M) const;
  bool ReflectionBisection(const Cell &c, const double *E, const double *D, const double *e1, const double *e2, double betaD, double *M) const;
  double RecoAngle(const Cell &c, const double *E, const double *T, const double *D, int rad) const;
  void RobustMean(const std::vector<double> &th, double center, double window, double &mean, double &rms, int &n) const;

  Double_t fBz;
  Double_t fPixelPitch, fSensorSizeScale, fSensorShift, fMirrorRadiusScale;
  Double_t fYieldScale, fPDEScale, fDarkCounts;
  Double_t fRecoEnergy, fRecoRadius[2], fRecoZ[2], fWindow, fMinPe;
  Double_t fSigmaCorr[2], fSigmaSingleFloor[2], fSigmaTrack;
  Double_t fDebugMonoEnergy;
  Bool_t fDebugMidEmission;
  Bool_t fSharedCells;
  Int_t fReflectionSolver; // method of the reflection point of a hit (kNewton2D or kBisection3D)
  Bool_t fCalibratedHypotheses;
  Int_t fTestPhotons;
  TRandom3 *fTestRandom; //! own random numbers for the test photons: the simulated event does not depend on them
  Bool_t fAerogelSlabInPath, fAerogelRayleigh, fAerogelAbsorption, fUseTrueTrack, fUseTrueMomentumForPID, fTrueHypothesisAngle;

  std::vector<Table> fTables; //!
  std::vector<std::string> fTableNames; //!
  Table fPDE, fRefl; //!
  Radiator fRad[2]; //!
  double fRecoIndex[2];
  std::vector<Cell> fCells; //!
  std::vector<std::vector<double> > fCellRaw; //! the 44 numbers each cell was given (for DumpCellsFile)
  double fBarrelRin, fEndcapZin;

  // statistics
  Long64_t fNtracks, fNcovered, fNgen[2], fNdet[2];
  Long64_t fNcrossed; // photons reflected by the mirror of a neighbouring cell (MultiCell)
  Long64_t fNsensorNeighbour; // photons detected on the array of a neighbouring cell (MultiCell)
  Bool_t fRecoMidPathFallback;
  Double_t fMirrorCapCos; // cosine of the polar half-angle of the spherical-cap mirrors
  Bool_t fMultiCell; // photons may reach the mirror and sensor of a neighbouring cell; tracks reconstructed in their main cell
  std::vector<std::vector<int> > fNeighbours; //! cells around each cell
  Long64_t fLoss[2][20]; //! photons lost per radiator and reason (see Finish)
  Bool_t fCount; //! count the losses (off for the hypothesis test photons)
  std::string fDebugFile;
  std::ofstream *fDebug; //! per-track / per-photon / per-hypothesis dump for validation studies

  TIterator *fItInputArray; //!
  const TObjArray *fInputArray; //!
  TObjArray *fOutputArray; //!

  ClassDef(ARCTracing, 1)
};

#endif
