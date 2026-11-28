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

#ifndef DelphesEventDisplay7_h
#define DelphesEventDisplay7_h

#include <atomic>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "Rtypes.h"

#include <ROOT/REveElement.hxx>

class TAxis;
class TCanvas;
class TChain;
class TH2F;
class TList;
class TTimer;
class TString;
class ExRootConfReader;
class Delphes3DGeometry;
class DelphesBranchBase7;
class DelphesCaloData7;
class DelphesParticleTable7;
class DelphesSummary7;
class DelphesEventDisplay7;
class ExRootTreeReader;

namespace ROOT {
namespace Experimental {
class REveElement;
class REveManager;
class REveProjectionManager;
class REveScene;
class REveViewer;
} // namespace Experimental
} // namespace ROOT

/** \class DelphesEventNavigator7
 *
 *  Element living in the EVE world whose methods are bound to the
 *  buttons of the web interface (commands are executed under an
 *  REveManager change guard by the EVE7 server).
 */

class DelphesEventNavigator7: public ROOT::Experimental::REveElement
{
public:
  DelphesEventNavigator7(DelphesEventDisplay7 *display = nullptr);
  ~DelphesEventNavigator7() override {}

  void NextEvent();
  void PreviousEvent();
  void FirstEvent();
  void LastEvent();
  void ShowSummary();
  void SetDarkMode(bool dark);
  void QuitRoot();

private:
  DelphesEventDisplay7 *display_;
};

/** \class DelphesToggle7
 *
 *  Element of the tree of the web interface whose checkbox calls a function
 *  (e.g. to show or hide a detector volume in all views).
 */

class DelphesToggle7: public ROOT::Experimental::REveElement
{
public:
  DelphesToggle7(const std::string &name = "", const std::string &title = "", std::function<void()> onToggle = nullptr) :
    REveElement(name, title), onToggle_(onToggle) {}

  // checkbox of a leaf (SetRnrSelf) or of an element with children (SetRnrChildren)
  Bool_t SetRnrSelf(Bool_t rnr) override { return setShown(rnr); }
  Bool_t SetRnrChildren(Bool_t rnr) override { return setShown(rnr); }
  Bool_t SetRnrState(Bool_t rnr) override { return setShown(rnr); }
  bool IsShown() const { return fRnrSelf; }

private:
  Bool_t setShown(Bool_t rnr);
  std::function<void()> onToggle_; //!
};

/** \class DelphesEventDisplay7
 *
 *  Delphes event display based on the web-based ROOT EVE7 framework.
 *
 *  Usage (see examples/EventDisplay7.C):
 *    Delphes3DGeometry det3D(new TGeoManager("delphes", "Delphes geometry"), true);
 *    det3D.readFile(card, ...);
 *    auto display = new DelphesEventDisplay7(card, "delphes_output.root", det3D);
 *    display->GotoEvent(42); // from the ROOT prompt
 */

class DelphesEventDisplay7
{
public:
  DelphesEventDisplay7(const char *configFile, const char *inputFile, Delphes3DGeometry &det3D);

  // calorimeter modules of a card, as needed by Delphes3DGeometry::readFile:
  // those producing the first Tower branch (e.g. "ECal,HCal"), or else the
  // central calorimeters of the execution path; empty if none is found
  static std::string FindCalorimeters(const char *configFile);
  ~DelphesEventDisplay7();

  // navigation from the ROOT prompt (takes the EVE change guard)
  void GotoEvent(Long64_t event);
  void NextEvent();
  void PreviousEvent();

  Long64_t GetCurrentEvent() const { return event_id_; }
  Long64_t GetEntries() const;

  // navigation from the web interface (the caller holds the change guard)
  void LoadEvent(Long64_t event);

  // summary page: distributions of the event and of the sample
  void ShowSummary(); // opens it (from any thread)
  void FillSummary(); // reads the whole sample now (main thread)

  // dark background in the views and the summary page (the web interface
  // switches its own theme; the caller holds the change guard)
  void SetDarkMode(bool dark);
  bool GetDarkMode() const { return darkMode_; }

  // stop the application (from any thread; done in the main thread)
  void RequestQuit() { quitRequested_ = true; }

private:
  void readConfig(const char *configFile);
  void buildGeometry(Delphes3DGeometry &det3D);
  void buildViews();
  void buildDetectorList();
  void updateDetector();
  void buildLego(DelphesCaloData7 *calo);
  void readCaloGrid(ExRootConfReader *confReader, const TString &towerInput);
  void loadEvent();
  void projectEvent();
  void fillLego();
  void warmUpClasses();

  // configuration
  Long64_t event_id_;
  Double_t tkRadius_, totRadius_, tkHalfLength_, muHalfLength_, bz_;
  TAxis *etaAxis_, *phiAxis_;

  // input
  TChain *chain_;
  ExRootTreeReader *treeReader_;
  std::vector<DelphesBranchBase7 *> elements_;
  DelphesBranchBase7 *caloBranch_;

  // EVE7 objects (owned by the EVE manager)
  ROOT::Experimental::REveManager *eveMng_;
  DelphesEventNavigator7 *navigator_;
  ROOT::Experimental::REveProjectionManager *rphiMgr_;
  ROOT::Experimental::REveProjectionManager *rhozMgr_;
  ROOT::Experimental::REveScene *rphiGeomScene_, *rphiEventScene_;
  ROOT::Experimental::REveScene *rhozGeomScene_, *rhozEventScene_;
  ROOT::Experimental::REveScene *legoScene_;
  ROOT::Experimental::REveElement *legoHolder_;

  // calorimeter view (eta-phi map), drawn by JSROOT in the web interface
  TCanvas *legoCanvas_;
  TH2F *legoFrame_;
  TList *legoGrid_; // grid outlines (polygon histogram), kept
  TList *legoObjects_; // objects of the current event
  // grid: eta edges, and the phi edges of each eta bin
  std::vector<Double_t> legoEta_;
  std::vector<std::vector<Double_t>> legoPhi_;
  bool darkMode_;

  // "Quit" from the web interface, handled by a timer in the main thread
  std::atomic<bool> quitRequested_;
  TTimer *quitTimer_;

  // detector volumes in the tree of the web interface: the checkbox of each
  // volume, and the elements drawing it (3D shapes, 2D cross-sections)
  struct Volume
  {
    DelphesToggle7 *control;
    std::vector<ROOT::Experimental::REveElement *> elements;
  };
  std::vector<Volume> volumes_;
  DelphesToggle7 *detectorControl_;
  std::map<std::string, std::string> nodeVolume_; // node -> volume name
  // jet radius of each jet branch (0 if unknown)
  std::map<const DelphesBranchBase7 *, Double_t> jetRadius_;

  DelphesParticleTable7 *table_;
  DelphesSummary7 *summary_;
};

#endif // DelphesEventDisplay7_h
