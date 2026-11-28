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

/** DelphesEventDisplay
 *
 *  Standalone EVE7 (web) event display of a Delphes output file.
 *
 *    DelphesEventDisplay [options] card.tcl delphes_output.root
 *
 *  By default, the display opens in the Qt6 window of ROOT (if available,
 *  otherwise in the default browser); --web=server:PORT only starts the web
 *  server, and prints the address to open in a browser.
 */

#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TApplication.h"
#include "TGeoManager.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"

#include "display/Delphes3DGeometry.h"
#include "display7/DelphesEventDisplay7.h"

#include "external/ExRootAnalysis/ExRootConfReader.h"

using namespace std;

namespace
{

const char *kAppName = "DelphesEventDisplay";

void printUsage(ostream &out)
{
  out << "Usage: " << kAppName << " [options] config_file input_file\n"
      << "\n"
      << "Event display of a Delphes output file, in a web interface.\n"
      << "\n"
      << "Arguments:\n"
      << "  config_file              detector card used to produce the file (e.g. cards/delphes_card_CMS.tcl)\n"
      << "  input_file               Delphes output file (ROOT tree)\n"
      << "\n"
      << "Options:\n"
      << "  -h, --help               show this help and exit\n"
      << "  --web=SPEC               where to show the display: server:PORT only starts the web server and\n"
      << "                           prints the address to open in a browser (e.g. --web=server:8877);\n"
      << "                           chrome, firefox, ... use that browser. Default: the Qt6 window of ROOT\n"
      << "                           if available, otherwise the default browser\n"
      << "  --event=N                first event to show (default: 0)\n"
      << "  --summary                open the summary page at start\n"
      << "\n"
      << "Detector geometry:\n"
      << "  The drawn detector (not the objects shown, which are the branches of the file) is built from\n"
      << "  parameters of modules of the card. The modules are found in the card; set them only if the\n"
      << "  display picks the wrong one (it prints its choice at start).\n"
      << "  --tk-volume-from=MODULE        tracker radius, half-length and magnetic field: Radius, HalfLength\n"
      << "                                 and Bz of a ParticlePropagator module (default: ParticlePropagator)\n"
      << "  --tk-coverage-from=MODULE      tracker eta coverage: where the EfficiencyFormula of a tracking\n"
      << "                                 Efficiency module vanishes (default: ChargedHadronTrackingEfficiency,\n"
      << "                                 or TrackingEfficiency)\n"
      << "  --muon-acceptance-from=MODULE  muon system eta coverage: same, for a muon Efficiency module\n"
      << "                                 (default: MuonEfficiency, or MuonTrackingEfficiency)\n"
      << "  --calo-binning-from=A,B,...    calorimeter layers, innermost first, from the EtaPhiBins of\n"
      << "                                 calorimeter modules (SimpleCalorimeter, Calorimeter,\n"
      << "                                 DualReadoutCalorimeter); the first one gives the binning of the\n"
      << "                                 towers in 3D (default: the calorimeters producing the towers, e.g.\n"
      << "                                 ECal,HCal or Calorimeter)\n"
      << "  If an EfficiencyFormula cannot be used, the coverage is |eta| < 3 (tracker) or 2 (muons).\n"
      << "\n"
      << "Example:\n"
      << "  " << kAppName << " cards/delphes_card_CMS.tcl delphes_output.root --event=12\n";
}

// "--name=value" or "--name value"; returns false if arg is not --name
bool getOption(const string &arg, const string &name, int &i, int argc, char *argv[], string &value)
{
  if(arg == name)
  {
    if(i + 1 >= argc)
    {
      cerr << "** ERROR: option " << name << " needs a value" << endl;
      exit(1);
    }
    value = argv[++i];
    return true;
  }
  if(arg.compare(0, name.size() + 1, name + "=") == 0)
  {
    value = arg.substr(name.size() + 1);
    return true;
  }
  return false;
}

// first module of the list that exists in the card (has the given parameter)
string findModule(ExRootConfReader &confReader, const vector<string> &candidates, const char *parameter)
{
  for(const string &module : candidates)
    if(confReader.GetParam((module + "::" + parameter).c_str()).GetSize() > 0) return module;
  return candidates.front();
}

} // namespace

int main(int argc, char *argv[])
{
  vector<string> positional;
  string web, propagator, tracking, muonEfficiency, calorimeters, eventText;
  bool summary = false;

  for(int i = 1; i < argc; ++i)
  {
    string arg = argv[i], value;
    if(arg == "-h" || arg == "--help")
    {
      printUsage(cout);
      return 0;
    }
    else if(getOption(arg, "--web", i, argc, argv, value))
      web = value;
    else if(getOption(arg, "--event", i, argc, argv, value))
      eventText = value;
    else if(arg == "--summary")
      summary = true;
    else if(getOption(arg, "--tk-volume-from", i, argc, argv, value))
      propagator = value;
    else if(getOption(arg, "--tk-coverage-from", i, argc, argv, value))
      tracking = value;
    else if(getOption(arg, "--muon-acceptance-from", i, argc, argv, value))
      muonEfficiency = value;
    else if(getOption(arg, "--calo-binning-from", i, argc, argv, value))
      calorimeters = value;
    else if(arg.size() > 1 && arg[0] == '-')
    {
      cerr << "** ERROR: unknown option " << arg << "\n\n";
      printUsage(cerr);
      return 1;
    }
    else
      positional.push_back(arg);
  }

  if(positional.size() != 2)
  {
    cerr << "** ERROR: " << (positional.size() < 2 ? "missing" : "too many") << " arguments\n\n";
    printUsage(cerr);
    return 1;
  }
  const string &configFile = positional[0], &inputFile = positional[1];
  for(const string &file : positional)
  {
    if(gSystem->AccessPathName(file.c_str()))
    {
      cerr << "** ERROR: cannot read " << file << endl;
      return 1;
    }
  }

  Long64_t event = 0;
  if(!eventText.empty())
  {
    char *end = nullptr;
    event = strtoll(eventText.c_str(), &end, 10);
    if(*end != '\0' || event < 0)
    {
      cerr << "** ERROR: invalid event number " << eventText << endl;
      return 1;
    }
  }

  // module names, from the command line or found in the card
  ExRootConfReader confReader;
  confReader.ReadFile(configFile.c_str());
  if(propagator.empty()) propagator = findModule(confReader, {"ParticlePropagator"}, "Radius");
  if(tracking.empty()) tracking = findModule(confReader, {"ChargedHadronTrackingEfficiency", "TrackingEfficiency"}, "EfficiencyFormula");
  if(muonEfficiency.empty()) muonEfficiency = findModule(confReader, {"MuonEfficiency", "MuonTrackingEfficiency"}, "EfficiencyFormula");
  if(calorimeters.empty()) calorimeters = DelphesEventDisplay7::FindCalorimeters(configFile.c_str());
  if(calorimeters.empty())
  {
    cerr << "** ERROR: no calorimeter found in " << configFile << ", use --calo-binning-from" << endl;
    return 1;
  }
  // the modules must have the parameters used (a wrong name gives default values)
  auto has = [&confReader](const string &module, const char *parameter) {
    return confReader.GetParam((module + "::" + parameter).c_str()).GetSize() > 0;
  };
  if(!has(propagator, "Radius"))
    cerr << "** WARNING: no " << propagator << "::Radius in the card, using a tracker of radius 1 m and half-length 3 m" << endl;
  if(!has(tracking, "EfficiencyFormula"))
    cerr << "** WARNING: no " << tracking << "::EfficiencyFormula in the card, using a tracker coverage |eta| < 3" << endl;
  if(!has(muonEfficiency, "EfficiencyFormula"))
    cerr << "** WARNING: no " << muonEfficiency << "::EfficiencyFormula in the card, using a muon acceptance |eta| < 2" << endl;
  {
    string list = calorimeters;
    for(char &c : list)
      if(c == ',') c = ' ';
    istringstream stream(list);
    string module;
    while(stream >> module)
    {
      if(!has(module, "EtaPhiBins"))
      {
        cerr << "** ERROR: no " << module << "::EtaPhiBins in the card: not a calorimeter (see --help)" << endl;
        return 1;
      }
    }
  }

  cout << "** Detector geometry: tracker volume from " << propagator << ", tracker coverage from " << tracking
       << ", muon acceptance from " << muonEfficiency << ", calorimeter binning from " << calorimeters << endl;

  // the application, without the command line (parsed above)
  int appArgc = 1;
  char *appArgv[] = {argv[0], nullptr};
  TApplication app(kAppName, &appArgc, appArgv);

  // where to show the display
  if(web.empty())
  {
    TString qt6 = "libROOTQt6WebDisplay";
    if(gSystem->FindDynamicLibrary(qt6, kTRUE)) web = "qt6";
  }
  if(!web.empty()) gROOT->SetWebDisplay(web.c_str());
  if(web.compare(0, 6, "server") == 0)
    cout << "** Web server mode: open the address printed below in a browser" << endl;

  // the detector and the display
  Delphes3DGeometry det3D(new TGeoManager("delphes", "Delphes geometry"), true);
  det3D.readFile(configFile.c_str(), propagator.c_str(), tracking.c_str(), muonEfficiency.c_str(), calorimeters.c_str());
  auto *display = new DelphesEventDisplay7(configFile.c_str(), inputFile.c_str(), det3D);
  if(event > 0) display->GotoEvent(event);
  if(summary) display->ShowSummary();

  // until "Quit" in the web interface (or Ctrl-C)
  app.Run(kTRUE);
  delete display;
  return 0;
}
