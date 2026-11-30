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

#include <functional>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <typeinfo>
#include <vector>

#include "TApplication.h"
#include "TAxis.h"
#include "TBase64.h"
#include "TBufferJSON.h"
#include "TCanvas.h"
#include "TChain.h"
#include "TClass.h"
#include "TClonesArray.h"
#include "TGeoBBox.h"
#include "TGeoManager.h"
#include "TGeoMatrix.h"
#include "TGeoNode.h"
#include "TGeoTube.h"
#include "TGeoVolume.h"
#include "TGeoXtru.h"
#include "TMath.h"
#include "TGraph.h"
#include "TH2F.h"
#include "TH2Poly.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLegendEntry.h"
#include "TList.h"
#include "TSystem.h"
#include "TTimer.h"
#include "TVector2.h"

#include <ROOT/REveCalo.hxx>
#include <ROOT/REveCompound.hxx>
#include <ROOT/REveDataCollection.hxx>
#include <ROOT/REveDataTable.hxx>
#include <ROOT/REveGeoShape.hxx>
#include <ROOT/REveJetCone.hxx>
#include <ROOT/REveManager.hxx>
#include <ROOT/REveProjectionManager.hxx>
#include <ROOT/REveScene.hxx>
#include <ROOT/REveSelection.hxx>
#include <ROOT/REveTableInfo.hxx>
#include <ROOT/REveStraightLineSet.hxx>
#include <ROOT/REveTrackProjected.hxx>
#include <ROOT/REveTrans.hxx>
#include <ROOT/REveViewer.hxx>
#include <ROOT/RWebWindow.hxx>

#include "display/Delphes3DGeometry.h"
#include "display7/DelphesBranchElement7.h"
#include "display7/DelphesCaloData7.h"
#include "display7/DelphesEventDisplay7.h"
#include "display7/DelphesParticleTable7.h"
#include "display7/DelphesSummary7.h"

#include "classes/DelphesClasses.h"

#include "external/ExRootAnalysis/ExRootConfReader.h"
#include "external/ExRootAnalysis/ExRootTreeReader.h"

using namespace ROOT::Experimental;

namespace
{
// page of the web interface (see DelphesEventPage7.inc)
const char *kEventPage =
#include "display7/DelphesEventPage7.inc"
  ;
} // namespace

//------------------------------------------------------------------------------
// 2D cross-sections of the detector volumes
//
// EVE7 projects geometry by rebuilding polygons from the tessellated mesh,
// which fails for the composite (boolean) shapes of Delphes3DGeometry. The
// volumes are all axially symmetric, so their R-Z cross-sections are computed
// here by casting radial rays through the TGeo shapes, and drawn directly in
// the projected scenes.
//------------------------------------------------------------------------------

namespace
{

typedef std::pair<double, double> Point2D;
typedef std::vector<Point2D> Polygon2D;

// depth of the geometry in the projected scenes (event data is at depth 0)
const double kFillDepth = -20.;
const double kLineDepth = -10.;

// intervals [r1, r2] of the ray from the beam axis at (z, phi) inside the shape
std::vector<Point2D> radialIntervals(const TGeoShape *shape, const TGeoMatrix *matrix, double z, double phi, double rmax)
{
  std::vector<Point2D> intervals;
  const double masterPoint[3] = {0., 0., z};
  const double masterDir[3] = {std::cos(phi), std::sin(phi), 0.};
  double point[3], dir[3];
  matrix->MasterToLocal(masterPoint, point);
  matrix->MasterToLocalVect(masterDir, dir);

  const double eps = 1e-7 * rmax;
  double r = 0., start = 0.;
  bool inside = shape->Contains(point);
  for(int iter = 0; iter < 1000 && r < rmax; ++iter)
  {
    double step = inside ? shape->DistFromInside(point, dir, 3) : shape->DistFromOutside(point, dir, 3);
    if(step >= TGeoShape::Big() || r + step >= rmax)
    {
      if(inside) intervals.emplace_back(start, std::min(r + step, rmax));
      break;
    }
    r += step + eps;
    for(int k = 0; k < 3; ++k) point[k] += (step + eps) * dir[k];
    bool nowInside = shape->Contains(point);
    if(nowInside == inside) continue; // grazing a surface
    if(inside)
      intervals.emplace_back(start, r - eps);
    else
      start = r - eps;
    inside = nowInside;
  }
  return intervals;
}

// Ramer-Douglas-Peucker simplification of an open polyline
void simplify(const Polygon2D &in, size_t first, size_t last, double tolerance, Polygon2D &out)
{
  double dx = in[last].first - in[first].first, dy = in[last].second - in[first].second;
  double norm = std::hypot(dx, dy);
  double dmax = 0.;
  size_t imax = first;
  for(size_t i = first + 1; i < last; ++i)
  {
    double ex = in[i].first - in[first].first, ey = in[i].second - in[first].second;
    double d = norm > 0. ? std::fabs(ex * dy - ey * dx) / norm : std::hypot(ex, ey);
    if(d > dmax)
    {
      dmax = d;
      imax = i;
    }
  }
  if(dmax > tolerance)
  {
    simplify(in, first, imax, tolerance, out);
    simplify(in, imax, last, tolerance, out);
  }
  else
  {
    out.push_back(in[last]);
  }
}

Polygon2D simplify(const Polygon2D &in, double tolerance)
{
  if(in.size() < 3) return in;
  Polygon2D out{in.front()};
  simplify(in, 0, in.size() - 1, tolerance, out);
  return out;
}

// cross-sections (z, rho) of a placed volume in the half-plane at azimuth phi
std::vector<Polygon2D> crossSections(const TGeoNode *node, double phi, int nLines = 2000)
{
  const TGeoShape *shape = node->GetVolume()->GetShape();
  const TGeoMatrix *matrix = node->GetMatrix();

  // extent of the volume from its bounding box
  const TGeoBBox *box = static_cast<const TGeoBBox *>(shape);
  const double *origin = box->GetOrigin();
  double zmin = TGeoShape::Big(), zmax = -TGeoShape::Big(), rmax = 0.;
  for(int i = 0; i < 8; ++i)
  {
    double local[3] = {origin[0] + ((i & 1) ? 1 : -1) * box->GetDX(),
      origin[1] + ((i & 2) ? 1 : -1) * box->GetDY(),
      origin[2] + ((i & 4) ? 1 : -1) * box->GetDZ()};
    double master[3];
    matrix->LocalToMaster(local, master);
    zmin = std::min(zmin, master[2]);
    zmax = std::max(zmax, master[2]);
    rmax = std::max(rmax, std::hypot(master[0], master[1]));
  }
  rmax *= 1.01;
  const double dz = (zmax - zmin) / nLines;

  // scan along z; a piece is a run of scan lines with one matching interval each
  struct Piece
  {
    std::vector<double> z, lo, hi;
  };
  std::vector<Piece> finished, open;
  auto overlap = [](double a1, double a2, double b1, double b2) { return a1 <= b2 && b1 <= a2; };
  for(int i = 0; i < nLines; ++i)
  {
    double z = zmin + (i + 0.5) * dz;
    std::vector<Point2D> intervals = radialIntervals(shape, matrix, z, phi, rmax);
    std::vector<int> openCount(open.size(), 0), intervalCount(intervals.size(), 0);
    for(size_t p = 0; p < open.size(); ++p)
      for(size_t j = 0; j < intervals.size(); ++j)
        if(overlap(open[p].lo.back(), open[p].hi.back(), intervals[j].first, intervals[j].second))
        {
          ++openCount[p];
          ++intervalCount[j];
        }
    std::vector<Piece> next;
    std::vector<bool> extended(open.size(), false);
    for(size_t j = 0; j < intervals.size(); ++j)
    {
      int match = -1;
      if(intervalCount[j] == 1)
        for(size_t p = 0; p < open.size(); ++p)
          if(!extended[p] && openCount[p] == 1 && overlap(open[p].lo.back(), open[p].hi.back(), intervals[j].first, intervals[j].second)) match = p;
      if(match >= 0)
      {
        extended[match] = true;
        next.push_back(std::move(open[match]));
      }
      else
      {
        next.emplace_back();
      }
      next.back().z.push_back(z);
      next.back().lo.push_back(intervals[j].first);
      next.back().hi.push_back(intervals[j].second);
    }
    for(size_t p = 0; p < open.size(); ++p)
      if(!extended[p]) finished.push_back(std::move(open[p]));
    open = std::move(next);
  }
  for(auto &piece : open) finished.push_back(std::move(piece));

  // each piece becomes a polygon: lower edge forward, upper edge backward;
  // the ends are moved half a scan step out, onto the actual boundary
  const double tolerance = 1e-4 * std::max(zmax - zmin, rmax);
  std::vector<Polygon2D> polygons;
  for(auto &piece : finished)
  {
    size_t n = piece.z.size();
    Polygon2D lower, upper;
    lower.emplace_back(piece.z.front() - dz / 2., piece.lo.front());
    upper.emplace_back(piece.z.front() - dz / 2., piece.hi.front());
    for(size_t k = 0; k < n; ++k)
    {
      lower.emplace_back(piece.z[k], piece.lo[k]);
      upper.emplace_back(piece.z[k], piece.hi[k]);
    }
    lower.emplace_back(piece.z.back() + dz / 2., piece.lo.back());
    upper.emplace_back(piece.z.back() + dz / 2., piece.hi.back());
    Polygon2D polygon = simplify(lower, tolerance);
    upper = simplify(upper, tolerance);
    polygon.insert(polygon.end(), upper.rbegin(), upper.rend());
    polygons.push_back(std::move(polygon));
  }
  return polygons;
}

// projected elements are pickable when their source is
void copyPickable(REveElement *projected)
{
  if(auto *p = dynamic_cast<REveProjected *>(projected))
    if(auto *source = dynamic_cast<REveElement *>(p->GetProjectable())) projected->SetPickable(source->IsPickable());
  for(auto *child : projected->RefChildren()) copyPickable(child);
}

// filled polygon with its outline, in the plane of the projected views
void addPolygon(REveElement *parent, const char *name, const Polygon2D &polygon, Color_t color, Char_t transparency)
{
  std::vector<double> x, y;
  for(const auto &p : polygon)
  {
    x.push_back(p.first);
    y.push_back(p.second);
  }
  auto *xtru = new TGeoXtru(2);
  xtru->DefinePolygon(x.size(), x.data(), y.data());
  xtru->DefineSection(0, kFillDepth - 0.5);
  xtru->DefineSection(1, kFillDepth + 0.5);
  auto *fill = new REveGeoShape(name);
  fill->SetShape(xtru);
  fill->SetMainColor(color);
  fill->SetMainTransparency(transparency);
  fill->SetPickable(kFALSE);
  parent->AddElement(fill);

  auto *outline = new REveStraightLineSet(Form("%s outline", name));
  for(size_t i = 0; i < x.size(); ++i)
  {
    size_t j = (i + 1) % x.size();
    outline->AddLine(x[i], y[i], kLineDepth, x[j], y[j], kLineDepth);
  }
  outline->SetLineColor(color);
  outline->SetPickable(kFALSE);
  parent->AddElement(outline);
}

// filled ring with its outline, in the R-Phi view
void addRing(REveElement *parent, const char *name, double rmin, double rmax, Color_t color, Char_t transparency)
{
  const int nSegments = 72;
  auto *fill = new REveGeoShape(name);
  fill->SetShape(new TGeoTube(rmin, rmax, 0.5));
  fill->SetNSegments(nSegments);
  fill->InitMainTrans();
  fill->RefMainTrans().SetPos(0., 0., kFillDepth);
  fill->SetMainColor(color);
  fill->SetMainTransparency(transparency);
  fill->SetPickable(kFALSE);
  parent->AddElement(fill);

  auto *outline = new REveStraightLineSet(Form("%s outline", name));
  for(double r : {rmin, rmax})
  {
    if(r <= 0.) continue;
    for(int i = 0; i < nSegments; ++i)
    {
      double a1 = TMath::TwoPi() * i / nSegments, a2 = TMath::TwoPi() * (i + 1) / nSegments;
      outline->AddLine(r * std::cos(a1), r * std::sin(a1), kLineDepth, r * std::cos(a2), r * std::sin(a2), kLineDepth);
    }
  }
  outline->SetLineColor(color);
  outline->SetPickable(kFALSE);
  parent->AddElement(outline);
}

} // namespace

//------------------------------------------------------------------------------
// DelphesEventNavigator7
//------------------------------------------------------------------------------

DelphesEventNavigator7::DelphesEventNavigator7(DelphesEventDisplay7 *display) :
  REveElement("Event"), display_(display)
{
}

void DelphesEventNavigator7::NextEvent()
{
  display_->LoadEvent(display_->GetCurrentEvent() + 1);
}

void DelphesEventNavigator7::PreviousEvent()
{
  display_->LoadEvent(display_->GetCurrentEvent() - 1);
}

void DelphesEventNavigator7::FirstEvent()
{
  display_->LoadEvent(0);
}

void DelphesEventNavigator7::LastEvent()
{
  display_->LoadEvent(display_->GetEntries() - 1);
}

void DelphesEventNavigator7::ShowSummary()
{
  display_->ShowSummary();
}

void DelphesEventNavigator7::SetDarkMode(bool dark)
{
  display_->SetDarkMode(dark);
}

void DelphesEventNavigator7::QuitRoot()
{
  // REveManager::QuitRoot passes the termination to the main thread in a way
  // that does not work in all cases (e.g. the Qt6 window of a program)
  display_->RequestQuit();
}

namespace
{
// timer in the main thread, terminating the application when asked to
class DelphesQuitTimer: public TTimer
{
public:
  DelphesQuitTimer(std::atomic<bool> &request) : TTimer(200, kTRUE), request_(request) {}
  Bool_t Notify() override
  {
    if(terminating_)
    {
      // still running: the end of the event loop was cancelled (with the Qt6
      // display, gSystem->ProcessEvents resets it)
      gSystem->Exit(0);
    }
    else if(request_.exchange(false))
    {
      std::cout << "** Quit" << std::endl;
      terminating_ = true;
      if(gApplication)
        gApplication->Terminate(0);
      else
        gSystem->Exit(0);
    }
    Reset();
    return kTRUE;
  }

private:
  std::atomic<bool> &request_;
  bool terminating_ = false;
};
} // namespace

//------------------------------------------------------------------------------
// DelphesEventDisplay7
//------------------------------------------------------------------------------

namespace
{
// bin edges of an axis, for both fixed and variable binnings
std::vector<Double_t> binEdges(const TAxis *axis)
{
  std::vector<Double_t> edges;
  for(Int_t i = 1; i <= axis->GetNbins() + 1; ++i) edges.push_back(axis->GetBinLowEdge(i));
  return edges;
}

// canvas without graphics, only used to produce the JSON of the calorimeter
// view; TCanvas(kFALSE) has no list of primitives (TPad::Add, which creates
// it, needs ROOT 6.34). No ClassDef: it streams as a TCanvas.
class DelphesLegoCanvas : public TCanvas
{
public:
  DelphesLegoCanvas() : TCanvas(kFALSE) { fPrimitives = new TList; }
};
} // namespace

DelphesEventDisplay7::DelphesEventDisplay7(const char *configFile, const char *inputFile, Delphes3DGeometry &det3D) :
  event_id_(0),
  tkRadius_(det3D.getTrackerRadius()),
  totRadius_(det3D.getDetectorRadius()),
  tkHalfLength_(det3D.getTrackerHalfLength()),
  muHalfLength_(det3D.getDetectorHalfLength()),
  bz_(det3D.getBField()),
  etaAxis_(det3D.getCaloAxes().first),
  phiAxis_(det3D.getCaloAxes().second),
  chain_(new TChain("Delphes")),
  treeReader_(nullptr),
  caloBranch_(nullptr),
  eveMng_(nullptr),
  navigator_(nullptr),
  rphiMgr_(nullptr),
  rhozMgr_(nullptr),
  rphiGeomScene_(nullptr),
  rphiEventScene_(nullptr),
  rhozGeomScene_(nullptr),
  rhozEventScene_(nullptr),
  legoScene_(nullptr),
  legoHolder_(nullptr),
  legoCanvas_(nullptr),
  legoFrame_(nullptr),
  legoGrid_(new TList),
  legoObjects_(new TList),
  darkMode_(false),
  quitRequested_(false),
  quitTimer_(nullptr),
  detectorControl_(nullptr),
  table_(nullptr),
  summary_(nullptr)
{
  // initialize the application
  eveMng_ = REveManager::Create();
  // the standard page, with a tree panel restricted to the collections
  eveMng_->GetWebWindow()->SetDefaultPage(kEventPage);

  // open the input file
  std::cout << "** Opening Delphes data file " << inputFile << std::endl;
  chain_->Add(inputFile);
  treeReader_ = new ExRootTreeReader(chain_);

  // the event navigation commands, shown as buttons in the web interface
  navigator_ = new DelphesEventNavigator7(this);
  // the sample, for the names of the screenshots of the web interface
  TString sample = gSystem->BaseName(inputFile);
  if(sample.EndsWith(".root")) sample.Remove(sample.Length() - 5);
  navigator_->SetTitle(sample.Data());
  eveMng_->GetWorld()->AddElement(navigator_);
  eveMng_->GetWorld()->AddCommand("Previous event", "sap-icon://media-rewind", navigator_, "PreviousEvent()");
  eveMng_->GetWorld()->AddCommand("Next event", "sap-icon://media-forward", navigator_, "NextEvent()");
  eveMng_->GetWorld()->AddCommand("First event", "sap-icon://close-command-field", navigator_, "FirstEvent()");
  eveMng_->GetWorld()->AddCommand("Last event", "sap-icon://open-command-field", navigator_, "LastEvent()");
  eveMng_->GetWorld()->AddCommand("Summary", "sap-icon://area-chart", navigator_, "ShowSummary()");
  eveMng_->GetWorld()->AddCommand("Quit", "sap-icon://log", navigator_, "QuitRoot()");

  // the detector
  buildGeometry(det3D);

  // prepare data collections and add them to the event scene
  readConfig(configFile);
  for(auto *element : elements_)
  {
    eveMng_->GetEventScene()->AddElement(element->GetElement());
  }

  // the views: 3D (default viewer), R-Phi, Rho-Z and Lego
  buildViews();
  buildDetectorList();

  // the calorimeter: 3D towers in the event scene, projected with the rest of the event
  if(caloBranch_)
  {
    DelphesCaloData7 *calo = static_cast<DelphesBranchElement7<DelphesCaloData7> *>(caloBranch_)->GetContainer();
    auto *calo3d = new REveCalo3D(calo, "Calorimeter towers");
    calo3d->SetBarrelRadius(tkRadius_);
    calo3d->SetEndCapPos(tkHalfLength_);
    calo3d->SetPickable(kTRUE);
    eveMng_->GetEventScene()->AddElement(calo3d);
    buildLego(calo);
  }

  // the particle list (Table view) and the summary page
  table_ = new DelphesParticleTable7(eveMng_, elements_);
  table_->SetVisibilityCallback([this]() { fillLego(); });
  summary_ = new DelphesSummary7(inputFile, elements_);
  summary_->SetNavigation([this](Long64_t event) { GotoEvent(event); });

  // first event
  loadEvent();

  // The web server threads stream the scenes and need the TClass of each
  // element. Building a TClass can invoke the interpreter, which crashes in
  // these threads (small stacks): build them all now, in the main thread.
  warmUpClasses();

  quitTimer_ = new DelphesQuitTimer(quitRequested_);
  quitTimer_->TurnOn();

  // start the web server and open the browser
  eveMng_->Show();
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::warmUpClasses()
{
  // types that might not be present in the first event
  for(const std::type_info *type : {&typeid(DelphesEventNavigator7), &typeid(DelphesCaloData7),
        &typeid(REveCompound), &typeid(REveCompoundProjected),
        &typeid(REveJetCone), &typeid(REveJetConeProjected),
        &typeid(REveStraightLineSet), &typeid(REveStraightLineSetProjected),
        &typeid(REveTrackList), &typeid(REveTrackListProjected),
        &typeid(REveTrack), &typeid(REveTrackProjected),
        &typeid(REveCalo3D), &typeid(REveCalo2D),
        &typeid(REveGeoShape), &typeid(REveGeoShapeProjected),
        &typeid(REveDataCollection), &typeid(REveDataItemList), &typeid(REveDataTable),
        &typeid(REveDataColumn), &typeid(REveTableViewInfo),
        &typeid(DelphesCollection7), &typeid(DelphesCollectionItem7), &typeid(DelphesToggle7),
        &typeid(TCanvas), &typeid(TH2F), &typeid(TH2Poly), &typeid(TH2PolyBin), &typeid(TGraph),
        &typeid(TLatex), &typeid(TLegend), &typeid(TLegendEntry), &typeid(TList)})
  {
    TClass::GetClass(*type);
  }

  // everything that is already in the scenes
  std::function<void(REveElement *)> warmUp = [&warmUp](REveElement *el) {
    el->IsA();
    for(auto *child : el->RefChildren()) warmUp(child);
  };
  warmUp(eveMng_->GetWorld());
  warmUp(eveMng_->GetScenes());
  warmUp(eveMng_->GetViewers());
}

//------------------------------------------------------------------------------

DelphesEventDisplay7::~DelphesEventDisplay7()
{
  // the EVE elements are owned by the EVE manager
  delete quitTimer_;
  delete summary_;
  delete table_;
  if(legoCanvas_) legoCanvas_->GetListOfPrimitives()->Clear();
  legoObjects_->Delete();
  delete legoObjects_;
  legoGrid_->Delete();
  delete legoGrid_;
  delete legoFrame_;
  delete legoCanvas_;
  for(auto *element : elements_) delete element;
  delete treeReader_;
  delete chain_;
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::ShowSummary()
{
  summary_->RequestShow();
}

void DelphesEventDisplay7::FillSummary()
{
  summary_->FillSample();
}

void DelphesEventDisplay7::SetDarkMode(bool dark)
{
  darkMode_ = dark;
  // the GL viewers (the "Lego" and "Table" viewers are pages of their own)
  for(REveElement *el : eveMng_->GetViewers()->RefChildren())
  {
    auto *viewer = dynamic_cast<REveViewer *>(el);
    if(viewer && el->GetName() != "Lego" && el->GetName() != "Table") viewer->SetBlackBackground(dark);
  }
  fillLego();
  if(summary_) summary_->SetDarkMode(dark);
}

//------------------------------------------------------------------------------

Long64_t DelphesEventDisplay7::GetEntries() const
{
  return treeReader_->GetEntries();
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::buildGeometry(Delphes3DGeometry &det3D)
{
  // The detector is made of a few simple volumes placed in the top volume.
  // Each of them becomes an REveGeoShape, which can be projected.
  TGeoVolume *top = det3D.getDetector(false);
  gGeoManager->SetTopVolume(top);

  auto *geometry = new REveElement("Geometry");
  TIter itNodes(top->GetNodes());
  TGeoNode *node;
  while((node = (TGeoNode *)itNodes.Next()))
  {
    TGeoVolume *volume = node->GetVolume();
    auto *shape = new REveGeoShape(node->GetName());
    shape->SetShape(volume->GetShape());
    shape->InitMainTrans();
    shape->RefMainTrans().SetFrom(*node->GetMatrix());
    shape->SetMainColor(volume->GetLineColor());
    shape->SetMainTransparency(volume->GetTransparency());
    shape->SetPickable(kFALSE); // hovering and clicking should reach the event data
    geometry->AddElement(shape);
    nodeVolume_[node->GetName()] = volume->GetName();
  }
  eveMng_->GetGlobalScene()->AddElement(geometry);
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::buildViews()
{
  // R-Phi projection
  rphiGeomScene_ = eveMng_->SpawnNewScene("RPhi Geometry", "RPhi");
  rphiEventScene_ = eveMng_->SpawnNewScene("RPhi Event Data", "RPhi");
  rphiMgr_ = new REveProjectionManager(REveProjection::kPT_RPhi);
  auto *rphiView = eveMng_->SpawnNewViewer("RPhi View", "");
  rphiView->SetCameraType(REveViewer::kCameraOrthoXOY);
  rphiView->AddScene(rphiGeomScene_);
  rphiView->AddScene(rphiEventScene_);

  // Rho-Z projection
  rhozGeomScene_ = eveMng_->SpawnNewScene("RhoZ Geometry", "RhoZ");
  rhozEventScene_ = eveMng_->SpawnNewScene("RhoZ Event Data", "RhoZ");
  rhozMgr_ = new REveProjectionManager(REveProjection::kPT_RhoZ);
  auto *rhozView = eveMng_->SpawnNewViewer("RhoZ View", "");
  rhozView->SetCameraType(REveViewer::kCameraOrthoXOY);
  rhozView->AddScene(rhozGeomScene_);
  rhozView->AddScene(rhozEventScene_);

  // draw the cross-sections of the detector volumes (see crossSections);
  // the endcaps would cover the whole R-Phi view, they are only drawn in Rho-Z
  auto *rphiGeom = new REveElement("Geometry");
  auto *rhozGeom = new REveElement("Geometry");
  rphiGeomScene_->AddElement(rphiGeom);
  rhozGeomScene_->AddElement(rhozGeom);
  TIter itNodes(gGeoManager->GetTopVolume()->GetNodes());
  TGeoNode *node;
  while((node = (TGeoNode *)itNodes.Next()))
  {
    TGeoVolume *volume = node->GetVolume();
    Color_t color = volume->GetLineColor();
    Char_t transparency = volume->GetTransparency();
    double rmin = TGeoShape::Big(), rmax = 0.;
    for(double phi : {TMath::PiOver2(), -TMath::PiOver2()})
    {
      double sign = phi > 0. ? 1. : -1.;
      for(auto &polygon : crossSections(node, phi))
      {
        for(auto &p : polygon)
        {
          rmin = std::min(rmin, p.second);
          rmax = std::max(rmax, p.second);
          p.second *= sign;
        }
        addPolygon(rhozGeom, node->GetName(), polygon, color, transparency);
      }
    }
    if(rmax > 0. && !TString(node->GetName()).Contains("endcap"))
      addRing(rphiGeom, node->GetName(), rmin < 1e-3 * rmax ? 0. : rmin, rmax, color, transparency);
  }
}

//------------------------------------------------------------------------------

Bool_t DelphesToggle7::setShown(Bool_t rnr)
{
  // (REveElement::SetRnrSelfChildren calls the virtual setters)
  if(rnr == fRnrSelf && rnr == fRnrChildren) return kFALSE;
  fRnrSelf = fRnrChildren = rnr;
  StampVisibility();
  if(onToggle_) onToggle_();
  return kTRUE;
}

// The detector volumes in the tree of the web interface ("Detector" scene,
// next to the collections): one checkbox per volume (the nodes sharing a
// volume, e.g. the two endcaps, together), and one for the whole detector.
void DelphesEventDisplay7::buildDetectorList()
{
  auto *scene = eveMng_->SpawnNewScene("Detector", "Detector volumes");
  detectorControl_ = new DelphesToggle7("Detector", "Detector volumes", [this]() { updateDetector(); });
  scene->AddElement(detectorControl_);

  std::map<std::string, size_t> index; // volume name -> volumes_
  auto collect = [&](REveElement *holder) {
    for(REveElement *el : holder->RefChildren())
    {
      TString node = el->GetName();
      if(node.EndsWith(" outline")) node.Remove(node.Length() - 8);
      auto itNode = nodeVolume_.find(node.Data());
      if(itNode == nodeVolume_.end()) continue;
      auto it = index.find(itNode->second);
      if(it == index.end())
      {
        TString label = itNode->second;
        label.ReplaceAll("_", " ");
        auto *control = new DelphesToggle7(label.Data(), itNode->second, [this]() { updateDetector(); });
        detectorControl_->AddElement(control);
        it = index.emplace(itNode->second, volumes_.size()).first;
        volumes_.push_back({control, {}});
      }
      volumes_[it->second].elements.push_back(el);
    }
  };
  // 3D shapes first, so that the volumes are listed in the order of the detector
  for(REveScene *geomScene : {eveMng_->GetGlobalScene(), rphiGeomScene_, rhozGeomScene_})
    for(REveElement *holder : geomScene->RefChildren()) collect(holder);
}

void DelphesEventDisplay7::updateDetector()
{
  bool all = detectorControl_->IsShown();
  for(Volume &volume : volumes_)
    for(REveElement *el : volume.elements) el->SetRnrSelf(all && volume.control->IsShown());
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::buildLego(DelphesCaloData7 *calo)
{
  if(!etaAxis_ || !phiAxis_) return;

  calo->SetEtaBins(std::unique_ptr<TAxis>((TAxis *)etaAxis_->Clone()));
  calo->SetPhiBins(std::unique_ptr<TAxis>((TAxis *)phiAxis_->Clone()));

  // grid: the calorimeter binning read from the card, or the axes of the 3D view
  if(legoEta_.size() < 2)
  {
    legoEta_ = binEdges(etaAxis_);
    legoPhi_.assign(legoEta_.size() - 1, binEdges(phiAxis_));
  }

  // The web interface has no native lego renderer: a viewer named "Lego"
  // draws with JSROOT the canvas stored (JSON, base64) in the title of the
  // first element of its scene. The canvas is an eta-phi map of the event:
  // a box for the ECAL and HCAL energy in each cell, a circle for each jet
  // and a line for the missing ET.
  legoFrame_ = new TH2F("DelphesLegoFrame", "", 1, legoEta_.front(), legoEta_.back(), 1, -TMath::Pi(), TMath::Pi());
  legoFrame_->SetDirectory(nullptr);
  legoFrame_->SetStats(kFALSE);
  legoFrame_->GetXaxis()->SetTitle("#eta");
  legoFrame_->GetYaxis()->SetTitle("#varphi");
  // fonts with sizes in pixels, readable both docked and in the whole window
  for(TAxis *axis : {legoFrame_->GetXaxis(), legoFrame_->GetYaxis()})
  {
    axis->SetLabelFont(43);
    axis->SetLabelSize(12);
    axis->SetTitleFont(43);
    axis->SetTitleSize(16);
    axis->CenterTitle();
  }
  legoFrame_->GetXaxis()->SetTitleOffset(1.0);
  legoFrame_->GetYaxis()->SetTitleOffset(1.1);
  legoFrame_->GetXaxis()->SetTickLength(0.015);
  legoFrame_->GetYaxis()->SetTickLength(0.01);

  // grid outlines: one line zigzagging along the eta edges (its horizontal
  // parts are on the frame), and one along the phi edges of each region with
  // the same phi binning (its vertical parts are on eta edges). They are the
  // bins of a polygon histogram drawn with lines inside the frame, below the
  // event (primitives above the frame would catch the mouse events of the
  // tooltips); the polygons are closed along grid lines.
  auto *grid = new TH2Poly("Calorimeter grid", "", legoEta_.front(), legoEta_.back(), -TMath::Pi(), TMath::Pi());
  grid->SetDirectory(nullptr);
  grid->SetStats(kFALSE);
  auto addPolygon = [grid](std::vector<Double_t> &x, std::vector<Double_t> &y) {
    auto *polygon = new TGraph(x.size(), x.data(), y.data());
    polygon->SetLineColor(18); // light grey
    polygon->SetFillStyle(0);
    grid->AddBin(polygon);
  };
  std::vector<Double_t> x, y;
  for(size_t i = 0; i < legoEta_.size(); ++i)
  {
    Double_t from = (i % 2) ? TMath::Pi() : -TMath::Pi();
    x.insert(x.end(), {legoEta_[i], legoEta_[i]});
    y.insert(y.end(), {from, -from});
  }
  if(y.back() > 0.)
  {
    x.push_back(x.back());
    y.push_back(-TMath::Pi());
  }
  addPolygon(x, y);
  for(size_t first = 0; first < legoPhi_.size();)
  {
    size_t last = first;
    while(last + 1 < legoPhi_.size() && legoPhi_[last + 1] == legoPhi_[first]) ++last;
    x.clear();
    y.clear();
    for(size_t j = 0; j < legoPhi_[first].size(); ++j)
    {
      Double_t from = (j % 2) ? legoEta_[last + 1] : legoEta_[first];
      Double_t to = (j % 2) ? legoEta_[first] : legoEta_[last + 1];
      x.insert(x.end(), {from, to});
      y.insert(y.end(), {legoPhi_[first][j], legoPhi_[first][j]});
    }
    if(!x.empty())
    {
      x.push_back(x.back());
      y.push_back(y.front());
      addPolygon(x, y);
    }
    first = last + 1;
  }
  legoGrid_->Add(grid);

  legoCanvas_ = new DelphesLegoCanvas;
  legoCanvas_->SetName("DelphesLegoCanvas");
  legoCanvas_->SetTitle("Delphes calorimeter view");
  legoCanvas_->SetMargin(0.11, 0.02, 0.14, 0.15);
  legoCanvas_->SetFillColor(kWhite);

  legoScene_ = eveMng_->SpawnNewScene("Lego", "LegoView");
  auto *legoView = eveMng_->SpawnNewViewer("Lego", "");
  legoView->AddScene(legoScene_);
  legoHolder_ = new REveElement("Calorimeter view");
  legoScene_->AddElement(legoHolder_);
}

//------------------------------------------------------------------------------

namespace
{
// colours of the event objects, readable on a white background (on a black
// one, the colours of the 3D view are fine)
Color_t legoColor(Color_t color, bool dark)
{
  if(dark) return color;
  switch(color)
  {
  case kYellow: return kOrange - 3;
  case kCyan: return kCyan + 2;
  case kGreen: return kGreen + 2;
  default: return color;
  }
}

// index of the bin of x in edges, or -1
int findBin(const std::vector<Double_t> &edges, Double_t x)
{
  auto it = std::upper_bound(edges.begin(), edges.end(), x);
  if(it == edges.begin() || it == edges.end()) return -1;
  return int(it - edges.begin()) - 1;
}
} // namespace

void DelphesEventDisplay7::fillLego()
{
  if(!legoHolder_ || !caloBranch_) return;

  legoCanvas_->GetListOfPrimitives()->Clear();
  auto draw = [this](TObject *obj, Option_t *option) { legoCanvas_->GetListOfPrimitives()->Add(obj, option); };
  legoObjects_->Delete();
  auto own = [this](TObject *obj) { legoObjects_->Add(obj); return obj; };

  // colours of the background, axes, grid and calorimeters
  const Color_t ink = darkMode_ ? kWhite : kBlack;
  const Color_t ecalColor = darkMode_ ? kRed - 4 : kRed;
  const Color_t hcalColor = darkMode_ ? kAzure + 7 : kBlue;
  legoCanvas_->SetFillColor(darkMode_ ? kBlack : kWhite);
  legoCanvas_->SetFrameFillColor(darkMode_ ? kBlack : kWhite);
  legoCanvas_->SetFrameLineColor(ink);
  for(TAxis *axis : {legoFrame_->GetXaxis(), legoFrame_->GetYaxis()})
  {
    axis->SetAxisColor(ink);
    axis->SetLabelColor(ink);
    axis->SetTitleColor(ink);
  }
  for(TObject *grid : *legoGrid_)
    for(TObject *bin : *static_cast<TH2Poly *>(grid)->GetBins())
      static_cast<TGraph *>(static_cast<TH2PolyBin *>(bin)->GetPolygon())->SetLineColor(darkMode_ ? kGray + 3 : 18); // dark or light grey

  draw(legoFrame_, "axis");
  for(TObject *grid : *legoGrid_) draw(grid, "same L0");

  // energy in each cell of the grid: (eta bin, phi bin) -> (ECAL, HCAL)
  DelphesCaloData7 *calo = static_cast<DelphesBranchElement7<DelphesCaloData7> *>(caloBranch_)->GetContainer();
  std::vector<REveCaloData::CellGeom_t> &cells = calo->GetCellGeom();
  std::vector<Float_t> &ecal = calo->GetSliceVals(0);
  std::vector<Float_t> &hcal = calo->GetSliceVals(1);
  std::map<std::pair<int, int>, std::pair<Double_t, Double_t>> energy;
  for(size_t i = 0; i < cells.size(); ++i)
  {
    int ieta = findBin(legoEta_, cells[i].Eta());
    if(ieta < 0) continue;
    int iphi = findBin(legoPhi_[ieta], TVector2::Phi_mpi_pi(cells[i].Phi()));
    if(iphi < 0) continue;
    auto &e = energy[std::make_pair(ieta, iphi)];
    e.first += ecal[i];
    e.second += hcal[i];
  }
  Double_t maxEnergy = 0.;
  for(auto &cell : energy) maxEnergy = std::max({maxEnergy, cell.second.first, cell.second.second});

  // boxes centred in their cell, with an area proportional to the energy on
  // a common scale (a large deposit covers several small cells); the larger
  // ones first so that the smaller ones stay visible
  if(maxEnergy > 0.)
  {
    struct Box
    {
      Double_t size, eta, phi;
      Color_t color;
    };
    std::vector<Box> boxes;
    const Double_t maxSize = 0.05 * (legoEta_.back() - legoEta_.front());
    for(auto &cell : energy)
    {
      Double_t eta = 0.5 * (legoEta_[cell.first.first] + legoEta_[cell.first.first + 1]);
      const std::vector<Double_t> &phiEdges = legoPhi_[cell.first.first];
      Double_t phi = 0.5 * (phiEdges[cell.first.second] + phiEdges[cell.first.second + 1]);
      if(cell.second.first > 0.) boxes.push_back({maxSize * std::sqrt(cell.second.first / maxEnergy), eta, phi, ecalColor});
      if(cell.second.second > 0.) boxes.push_back({maxSize * std::sqrt(cell.second.second / maxEnergy), eta, phi, hcalColor});
    }
    std::stable_sort(boxes.begin(), boxes.end(), [](const Box &a, const Box &b) { return a.size > b.size; });
    // The boxes are the bins of a polygon histogram, drawn inside the frame
    // (TBox primitives would catch the mouse events of the tooltips); their
    // content is zero, so that they have no tooltip of their own.
    auto *boxesHist = new TH2Poly("Calorimeter energy", "", legoEta_.front(), legoEta_.back(), -TMath::Pi(), TMath::Pi());
    boxesHist->SetDirectory(nullptr);
    boxesHist->SetStats(kFALSE);
    for(const Box &box : boxes)
    {
      Double_t h = 0.5 * box.size;
      Double_t x[5] = {box.eta - h, box.eta + h, box.eta + h, box.eta - h, box.eta - h};
      Double_t y[5] = {box.phi - h, box.phi - h, box.phi + h, box.phi + h, box.phi - h};
      auto *polygon = new TGraph(5, x, y);
      polygon->SetFillColor(box.color);
      polygon->SetFillStyle(1001);
      polygon->SetLineWidth(0);
      boxesHist->AddBin(polygon);
    }
    draw(own(boxesHist), "same F0");

    // tooltips: an invisible polygon histogram with the cells of the grid
    // that have energy, named after their content
    auto *cellsHist = new TH2Poly("Calorimeter cell", "Calorimeter cell", legoEta_.front(), legoEta_.back(), -TMath::Pi(), TMath::Pi());
    cellsHist->SetDirectory(nullptr);
    cellsHist->SetStats(kFALSE);
    for(auto &cell : energy)
    {
      Double_t eta0 = legoEta_[cell.first.first], eta1 = legoEta_[cell.first.first + 1];
      const std::vector<Double_t> &phiEdges = legoPhi_[cell.first.first];
      Double_t phi0 = phiEdges[cell.first.second], phi1 = phiEdges[cell.first.second + 1];
      Double_t x[5] = {eta0, eta1, eta1, eta0, eta0}, y[5] = {phi0, phi0, phi1, phi1, phi0};
      auto *polygon = new TGraph(5, x, y);
      polygon->SetName(Form("ECAL %.1f GeV, HCAL %.1f GeV", cell.second.first, cell.second.second));
      polygon->SetFillStyle(0);
      polygon->SetLineWidth(0);
      Int_t bin = cellsHist->AddBin(polygon);
      cellsHist->SetBinContent(bin, cell.second.first + cell.second.second);
    }
    draw(own(cellsHist), "same F");
  }

  // legend, in the top margin
  auto *legend = new TLegend(0.02, 0.86, 0.99, 0.995);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(43);
  legend->SetTextSize(11);
  legend->SetTextColor(ink);
  auto addEntry = [legend](const char *label, const char *option, Color_t color, Style_t lineStyle = 1) {
    TLegendEntry *entry = legend->AddEntry((TObject *)nullptr, label, option);
    entry->SetFillColor(color);
    entry->SetFillStyle(1001);
    entry->SetLineColor(color);
    entry->SetLineStyle(lineStyle);
    entry->SetLineWidth(2);
  };
  addEntry("ECAL", "f", ecalColor);
  addEntry("HCAL", "f", hcalColor);

  // jets: circles of the jet radius, wrapped in phi and clipped in eta
  // missing ET: a line at its phi
  for(DelphesBranchBase7 *branch : elements_)
  {
    TString type = branch->GetType();
    if((type != "Jet" && type != "MissingET") || !branch->GetElement()->GetRnrSelf()) continue;
    Color_t color = legoColor(branch->GetColor(), darkMode_);
    TClonesArray *objects = branch->GetBranch();
    if(type == "Jet")
    {
      Double_t radius = jetRadius_[branch];
      for(Int_t i = 0; i < objects->GetEntriesFast(); ++i)
      {
        if(i >= branch->GetNItemElements() || !branch->GetItemElement(i) || !branch->GetItemElement(i)->GetRnrSelf()) continue;
        Jet *jet = static_cast<Jet *>(objects->At(i));
        Double_t r = radius > 0. ? radius : std::max(0.1f, std::max(jet->DeltaEta, jet->DeltaPhi));
        std::vector<Double_t> x, y;
        // (TGraph rather than TPolyLine, for the tooltip)
        TString label = Form("%s %d: pT %.1f GeV, eta %.2f, phi %.2f", branch->GetName(), i, jet->PT, jet->Eta, jet->Phi);
        auto flush = [&]() {
          if(x.size() > 1)
          {
            auto *line = new TGraph(x.size(), x.data(), y.data());
            line->SetName(label);
            line->SetTitle(label);
            line->SetLineColor(color);
            line->SetLineWidth(2);
            draw(own(line), "L");
          }
          x.clear();
          y.clear();
        };
        const int n = 90;
        for(int k = 0; k <= n; ++k)
        {
          Double_t a = TMath::TwoPi() * k / n;
          Double_t eta = jet->Eta + r * std::cos(a);
          Double_t phi = TVector2::Phi_mpi_pi(jet->Phi + r * std::sin(a));
          if(eta < legoEta_.front() || eta > legoEta_.back() || (!y.empty() && std::abs(phi - y.back()) > TMath::Pi())) flush();
          if(eta < legoEta_.front() || eta > legoEta_.back()) continue;
          x.push_back(eta);
          y.push_back(phi);
        }
        flush();
      }
      addEntry(radius > 0. ? Form("%s R=%.2g", branch->GetName(), radius) : branch->GetName(), "l", color);
    }
    else if(objects->GetEntriesFast() > 0 && branch->GetNItemElements() > 0 && branch->GetItemElement(0) && branch->GetItemElement(0)->GetRnrSelf())
    {
      MissingET *met = static_cast<MissingET *>(objects->At(0));
      Double_t x[2] = {legoEta_.front(), legoEta_.back()}, y[2] = {met->Phi, met->Phi};
      auto *line = new TGraph(2, x, y);
      TString name = Form("%s: %.1f GeV, phi %.2f", branch->GetName(), met->MET, met->Phi);
      line->SetName(name);
      line->SetTitle(name);
      line->SetLineColor(color);
      line->SetLineWidth(2);
      line->SetLineStyle(2);
      draw(own(line), "L");
      auto *label = new TLatex(legoEta_.back() - 0.05 * (legoEta_.back() - legoEta_.front()), met->Phi + 0.08, Form("%s %.1f GeV", branch->GetName(), met->MET));
      label->SetTextColor(color);
      label->SetTextFont(43);
      label->SetTextSize(13);
      label->SetTextAlign(31);
      draw(own(label), "");
      addEntry(branch->GetName(), "l", color, 2);
    }
  }
  if(maxEnergy > 0.) legend->AddEntry((TObject *)nullptr, Form("area #propto E, max %.0f GeV", maxEnergy), "");
  legend->SetNColumns((legend->GetListOfPrimitives()->GetSize() + 1) / 2);
  draw(own(legend), "");

  legoCanvas_->Modified(kTRUE);
  TString json = TBufferJSON::ToJSON(legoCanvas_, TBufferJSON::kNoSpaces + TBufferJSON::kSameSuppression);
  legoHolder_->SetTitle(TBase64::Encode(json).Data());
  legoHolder_->StampObjProps();
}

//------------------------------------------------------------------------------

namespace
{
// Follow an input array ("Module/array") back through the modules of the
// card: InputArray parameters, either a single array, a list of arrays
// (Merger) or pairs of input and output arrays (UniqueObjectFinder).
// Returns the inputs of the module that produced the array.
std::vector<TString> moduleInputs(ExRootConfReader *confReader, const TString &array)
{
  std::vector<TString> inputs;
  Ssiz_t slash = array.Index("/");
  if(slash < 0) return inputs;
  TString module = array(0, slash), output = array(slash + 1, array.Length());
  ExRootConfParam param = confReader->GetParam(module + "::InputArray");
  int size = param.GetSize();
  // pairs of (input, output): the input of this output
  if(size >= 2 && size % 2 == 0)
  {
    for(int i = 0; i < size / 2; ++i)
      if(output == param[2 * i + 1].GetString() && TString(param[2 * i].GetString()).Contains("/")) return {param[2 * i].GetString()};
  }
  for(int i = 0; i < size; ++i)
  {
    TString input = param[i].GetString();
    if(input.Contains("/")) inputs.push_back(input);
  }
  return inputs;
}

// jet radius (ParameterR) of the jet finder that produced an array, or 0
Double_t jetRadius(ExRootConfReader *confReader, const TString &array, int depth = 0)
{
  if(depth > 20) return 0.;
  TString module = array(0, std::max(0, (int)array.Index("/")));
  ExRootConfParam param = confReader->GetParam(module + "::ParameterR");
  if(param.GetSize() > 0) return param.GetDouble();
  for(const TString &input : moduleInputs(confReader, array))
  {
    Double_t r = jetRadius(confReader, input, depth + 1);
    if(r > 0.) return r;
  }
  return 0.;
}

// calorimeter modules (Calorimeter, SimpleCalorimeter, DualReadoutCalorimeter)
// have a tower binning and energy fractions (DenseTrackFilter has a binning only)
bool isCalorimeter(ExRootConfReader *confReader, const TString &module)
{
  return confReader->GetParam(module + "::EtaPhiBins").GetSize() > 0 && confReader->GetParam(module + "::EnergyFraction").GetSize() > 0;
}

// whether the tower binning of a calorimeter covers eta = 0 (not a forward calorimeter)
bool isCentral(ExRootConfReader *confReader, const TString &module)
{
  ExRootConfParam param = confReader->GetParam(module + "::EtaPhiBins");
  double etaMin = 1e9, etaMax = -1e9;
  for(int i = 0; i < param.GetSize() / 2; ++i)
  {
    ExRootConfParam etaBins = param[i * 2];
    for(int j = 0; j < etaBins.GetSize(); ++j)
    {
      etaMin = std::min(etaMin, etaBins[j].GetDouble());
      etaMax = std::max(etaMax, etaBins[j].GetDouble());
    }
  }
  return etaMin < 0. && etaMax > 0.;
}

// calorimeter modules that produced an array
void caloModules(ExRootConfReader *confReader, const TString &array, std::vector<TString> &modules, int depth = 0)
{
  if(depth > 20) return;
  TString module = array(0, std::max(0, (int)array.Index("/")));
  if(isCalorimeter(confReader, module))
  {
    if(std::find(modules.begin(), modules.end(), module) == modules.end()) modules.push_back(module);
    return;
  }
  for(const TString &input : moduleInputs(confReader, array)) caloModules(confReader, input, modules, depth + 1);
}
} // namespace

std::string DelphesEventDisplay7::FindCalorimeters(const char *configFile)
{
  ExRootConfReader confReader;
  confReader.ReadFile(configFile);
  ExRootConfParam branches = confReader.GetParam("TreeWriter::Branch");
  for(Int_t b = 0; b < branches.GetSize() / 3; ++b)
  {
    TString input = branches[b * 3].GetString();
    TString name = branches[b * 3 + 1].GetString();
    if(TString(branches[b * 3 + 2].GetString()) != "Tower") continue;
    if(input.Contains("eflow", TString::kIgnoreCase) || name.Contains("eflow", TString::kIgnoreCase)) continue;
    std::vector<TString> modules;
    caloModules(&confReader, input, modules);
    std::string result;
    for(const TString &module : modules) result += (result.empty() ? "" : ",") + std::string(module.Data());
    if(!result.empty()) return result;
  }
  // no tower branch: the calorimeters of the execution path, without the
  // forward ones (luminosity, beam calorimeters...) if there are central ones
  std::string central, all;
  ExRootConfParam path = confReader.GetParam("::ExecutionPath");
  for(int i = 0; i < path.GetSize(); ++i)
  {
    TString module = path[i].GetString();
    if(!isCalorimeter(&confReader, module)) continue;
    all += (all.empty() ? "" : ",") + std::string(module.Data());
    if(isCentral(&confReader, module)) central += (central.empty() ? "" : ",") + std::string(module.Data());
  }
  return central.empty() ? all : central;
}

// The grid of the calorimeter view: the binning of the calorimeter that
// produced the towers (the coarsest one if there are several, e.g. ECAL and
// HCAL), read as in modules/Calorimeter.cc. A tower in the eta bin
// [eta_i, eta_i+1] uses the phi edges given with eta_i+1.
void DelphesEventDisplay7::readCaloGrid(ExRootConfReader *confReader, const TString &towerInput)
{
  std::vector<TString> modules;
  caloModules(confReader, towerInput, modules);
  size_t bestCells = 0;
  for(const TString &module : modules)
  {
    std::map<Double_t, std::set<Double_t>> binMap;
    ExRootConfParam param = confReader->GetParam(module + "::EtaPhiBins");
    for(int i = 0; i < param.GetSize() / 2; ++i)
    {
      ExRootConfParam etaBins = param[i * 2], phiBins = param[i * 2 + 1];
      std::vector<Double_t> phis;
      if(phiBins.GetSize() == 1)
      {
        int n = phiBins.GetInt() / 2;
        for(int k = -n; k <= n; ++k) phis.push_back(n > 0 ? TMath::Pi() * k / n : 0.);
      }
      else
      {
        for(int k = 0; k < phiBins.GetSize(); ++k) phis.push_back(phiBins[k].GetDouble());
      }
      for(int j = 0; j < etaBins.GetSize(); ++j) binMap[etaBins[j].GetDouble()].insert(phis.begin(), phis.end());
    }
    if(binMap.size() < 2) continue;
    std::vector<Double_t> eta;
    std::vector<std::vector<Double_t>> phi;
    size_t cells = 0;
    for(auto it = binMap.begin(); it != binMap.end(); ++it)
    {
      eta.push_back(it->first);
      if(it == binMap.begin()) continue;
      phi.emplace_back(it->second.begin(), it->second.end());
      cells += phi.back().size() > 1 ? phi.back().size() - 1 : 0;
    }
    if(legoEta_.empty() || cells < bestCells)
    {
      legoEta_ = eta;
      legoPhi_ = phi;
      bestCells = cells;
    }
  }
}

//------------------------------------------------------------------------------

// parses the config to extract the branches of interest and prepare containers
void DelphesEventDisplay7::readConfig(const char *configFile)
{
  ExRootConfReader *confReader = new ExRootConfReader;
  confReader->ReadFile(configFile);
  ExRootConfParam branches = confReader->GetParam("TreeWriter::Branch");
  Int_t nBranches = branches.GetSize() / 3;
  DelphesBranchElement7<REveTrackList> *tlist;
  DelphesBranchElement7<REveCompound> *elist;
  // first loop with all but tracks
  for(Int_t b = 0; b < nBranches; ++b)
  {
    TString input = branches[b * 3].GetString();
    TString name = branches[b * 3 + 1].GetString();
    TString className = branches[b * 3 + 2].GetString();
    if(className == "Tower")
    {
      if(input.Contains("eflow", TString::kIgnoreCase) || name.Contains("eflow", TString::kIgnoreCase)) continue; //no eflow
      if(caloBranch_) continue; // only the first calorimeter is displayed
      caloBranch_ = new DelphesBranchElement7<DelphesCaloData7>(name, treeReader_->UseBranch(name), kBlack);
      elements_.push_back(caloBranch_);
      readCaloGrid(confReader, input);
    }
    else if(className == "Jet")
    {
      if(input.Contains("GenJetFinder"))
      {
        elist = new DelphesBranchElement7<REveCompound>(name, treeReader_->UseBranch(name), kCyan);
      }
      else
      {
        elist = new DelphesBranchElement7<REveCompound>(name, treeReader_->UseBranch(name), kYellow);
      }
      elist->SetTrackingVolume(tkRadius_, tkHalfLength_, bz_);
      elements_.push_back(elist);
      jetRadius_[elist] = jetRadius(confReader, input);
    }
    else if(className == "Electron")
    {
      tlist = new DelphesBranchElement7<REveTrackList>(name, treeReader_->UseBranch(name), kRed);
      tlist->SetTrackingVolume(tkRadius_, tkHalfLength_, bz_);
      elements_.push_back(tlist);
    }
    else if(className == "Photon")
    {
      tlist = new DelphesBranchElement7<REveTrackList>(name, treeReader_->UseBranch(name), kYellow);
      tlist->SetTrackingVolume(tkRadius_, tkHalfLength_, bz_);
      elements_.push_back(tlist);
    }
    else if(className == "Muon")
    {
      tlist = new DelphesBranchElement7<REveTrackList>(name, treeReader_->UseBranch(name), kGreen);
      tlist->SetTrackingVolume(totRadius_, muHalfLength_, bz_);
      elements_.push_back(tlist);
    }
    else if(className == "MissingET")
    {
      elist = new DelphesBranchElement7<REveCompound>(name, treeReader_->UseBranch(name), kViolet);
      elist->SetTrackingVolume(tkRadius_, tkHalfLength_, bz_);
      elements_.push_back(elist);
    }
    else if(className == "GenParticle")
    {
      tlist = new DelphesBranchElement7<REveTrackList>(name, treeReader_->UseBranch(name), kCyan);
      tlist->SetTrackingVolume(tkRadius_, tkHalfLength_, bz_);
      elements_.push_back(tlist);
    }
    else
      continue;

    // a branch of the card missing in the file is not displayed
    if(!elements_.back()->GetBranch())
    {
      std::cout << "** Branch " << name << " not found in the input file, not displayed" << std::endl;
      if(elements_.back() == caloBranch_) caloBranch_ = nullptr;
      jetRadius_.erase(elements_.back());
      delete elements_.back();
      elements_.pop_back();
      continue;
    }

    // generator-level objects (particles, jets, missing ET) are hidden by
    // default; they can be shown from the tree of the web interface
    bool generated = className == "GenParticle" || input.BeginsWith("Gen") || name.BeginsWith("Gen");
    if(generated) elements_.back()->GetElement()->SetRnrSelfChildren(kFALSE, kFALSE);
  }
  // second loop for tracks
  for(Int_t b = 0; b < nBranches; ++b)
  {
    TString input = branches[b * 3].GetString();
    TString name = branches[b * 3 + 1].GetString();
    TString className = branches[b * 3 + 2].GetString();
    if(className == "Track")
    {
      if(input.Contains("eflow", TString::kIgnoreCase) || name.Contains("eflow", TString::kIgnoreCase)) continue; //no eflow
      TClonesArray *array = treeReader_->UseBranch(name);
      if(!array)
      {
        std::cout << "** Branch " << name << " not found in the input file, not displayed" << std::endl;
        continue;
      }
      tlist = new DelphesBranchElement7<REveTrackList>(name, array, kBlue);
      tlist->SetTrackingVolume(tkRadius_, tkHalfLength_, bz_);
      elements_.push_back(tlist);
    }
  }
  delete confReader;
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::GotoEvent(Long64_t event)
{
  REveManager::ChangeGuard guard;
  LoadEvent(event);
}

void DelphesEventDisplay7::NextEvent()
{
  GotoEvent(event_id_ + 1);
}

void DelphesEventDisplay7::PreviousEvent()
{
  GotoEvent(event_id_ - 1);
}

void DelphesEventDisplay7::LoadEvent(Long64_t event)
{
  if(event < 0 || event >= GetEntries())
  {
    std::cout << "** No such event: " << event << " (the file has " << GetEntries() << " events)" << std::endl;
    return;
  }
  event_id_ = event;
  loadEvent();
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::loadEvent()
{
  // the selected objects are about to disappear
  eveMng_->GetSelection()->ClearSelection();
  eveMng_->GetHighlight()->ClearSelection();

  // drop the projections of the previous event before its content
  rphiEventScene_->DestroyElements();
  rhozEventScene_->DestroyElements();
  for(auto *element : elements_) element->Reset();

  // load selected branches with data from the current event
  treeReader_->ReadEntry(event_id_);
  for(auto *element : elements_) element->ReadBranch();

  fillLego();
  projectEvent();
  if(table_) table_->LoadEvent();
  if(summary_) summary_->SetEvent(event_id_, GetEntries());

  navigator_->SetName(Form("Event %lld / %lld", event_id_, GetEntries()));
  navigator_->StampObjProps();
  std::cout << "** Loaded event " << event_id_ << std::endl;
}

//------------------------------------------------------------------------------

void DelphesEventDisplay7::projectEvent()
{
  for(auto *el : eveMng_->GetEventScene()->RefChildren())
  {
    if(dynamic_cast<REveCaloData *>(el)) continue; // not a visual element
    for(auto mgrScene : {std::make_pair(rphiMgr_, rphiEventScene_), std::make_pair(rhozMgr_, rhozEventScene_)})
    {
      REveElement *projected = mgrScene.first->ImportElements(el, mgrScene.second);
      if(!projected) continue;
      projected->SetRnrSelfChildren(el->GetRnrSelf(), el->GetRnrChildren());
      copyPickable(projected);
    }
  }
}

//------------------------------------------------------------------------------
