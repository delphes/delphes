"""Detector description read from the card: Delphes3DGeometry (shared with the
classic display) and the choice of the calorimeters (DelphesEventDisplay7)."""

import pytest
import ROOT

import subprocess
import sys

from .conftest import CARDS_DIR, CMS_CARD, REPO_ROOT, geometry_manager, needs_library

pytestmark = needs_library

DEFAULT_MODULES = ("ParticlePropagator", "ChargedHadronTrackingEfficiency", "MuonEfficiency", "ECal,HCal")

CM = 100.0  # the geometry is in cm, the card in m
_keep = []


def read_geometry(card, propagator="ParticlePropagator", tracking="ChargedHadronTrackingEfficiency",
                  muons="MuonEfficiency", calorimeters="ECal,HCal"):
    geometry = ROOT.Delphes3DGeometry(geometry_manager(), True)
    geometry.readFile(str(card), propagator, tracking, muons, calorimeters)
    _keep.append(geometry)
    return geometry


def geometry_messages(card, tracking="ChargedHadronTrackingEfficiency", muons="MuonEfficiency"):
    """Output of the reading of the geometry, in a process of its own (once a display exists,
    EVE7 takes over the messages of ROOT)."""
    script = (
        "import ROOT\n"
        "ROOT.gSystem.Load('libDelphesDisplay7')\n"
        f"ROOT.gInterpreter.AddIncludePath('{REPO_ROOT}')\n"
        "ROOT.gInterpreter.Declare('#include \"display/Delphes3DGeometry.h\"')\n"
        "geometry = ROOT.Delphes3DGeometry(ROOT.TGeoManager('delphes', 'Delphes geometry'), True)\n"
        f"geometry.readFile('{card}', 'ParticlePropagator', '{tracking}', '{muons}', 'ECal,HCal')\n"
    )
    result = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    return result.stdout + result.stderr


def card_with(tmp_path, extra):
    """The CMS card with additional modules."""
    card = tmp_path / "card.tcl"
    card.write_text(CMS_CARD.read_text() + "\n" + extra + "\n")
    return card


def test_cms_tracker():
    geometry = read_geometry(CMS_CARD)
    assert geometry.getTrackerRadius() == pytest.approx(1.29 * CM)
    assert geometry.getTrackerHalfLength() == pytest.approx(3.00 * CM)
    assert geometry.getBField() == pytest.approx(3.8)
    assert geometry.getDetectorRadius() > geometry.getTrackerRadius()
    assert geometry.getDetectorHalfLength() > geometry.getTrackerHalfLength()


def test_tower_binning_from_the_first_calorimeter():
    geometry = read_geometry(CMS_CARD)
    eta, phi = geometry.getCaloAxes()
    assert eta.GetNbins() > 10 and phi.GetNbins() > 10
    assert eta.GetXmin() == pytest.approx(-eta.GetXmax())
    assert phi.GetXmin() == pytest.approx(-ROOT.TMath.Pi(), abs=0.01)
    assert phi.GetXmax() == pytest.approx(ROOT.TMath.Pi(), abs=0.01)


def test_tracker_volume_and_field_from_the_given_propagator(tmp_path):
    card = card_with(tmp_path, "module ParticlePropagator DenseProp {\n  set Radius 1.0\n  set HalfLength 2.0\n  set Bz 2.0\n}")
    dense = read_geometry(card, propagator="DenseProp")
    assert (dense.getTrackerRadius(), dense.getTrackerHalfLength(), dense.getBField()) == pytest.approx((1.0 * CM, 2.0 * CM, 2.0))
    default = read_geometry(card)
    assert (default.getTrackerRadius(), default.getTrackerHalfLength(), default.getBField()) == pytest.approx((1.29 * CM, 3.0 * CM, 3.8))


def test_propagator_without_field(tmp_path):
    card = card_with(tmp_path, "module ParticlePropagator NoField {\n  set Radius 1.0\n  set HalfLength 2.0\n}")
    assert read_geometry(card, propagator="NoField").getBField() == 0.0


@pytest.mark.parametrize("formula, message", [
    ("{no_such_function(pt)}", "cannot evaluate BadEfficiency::EfficiencyFormula, using |eta| < 3"),
    ("{0.0}", "BadEfficiency::EfficiencyFormula is zero everywhere, using |eta| < 3"),
])
def test_unusable_tracking_efficiency_formula(tmp_path, formula, message):
    card = card_with(tmp_path, f"module Efficiency BadEfficiency {{\n  set EfficiencyFormula {formula}\n}}")
    assert message in geometry_messages(card, tracking="BadEfficiency")


def test_unusable_muon_efficiency_formula(tmp_path):
    card = card_with(tmp_path, "module Efficiency BadMuons {\n  set EfficiencyFormula {0.0}\n}")
    assert "BadMuons::EfficiencyFormula is zero everywhere, using |eta| < 2" in geometry_messages(card, muons="BadMuons")


def test_valid_formulas_give_no_warning():
    assert "Delphes3DGeometry::readFile" not in geometry_messages(CMS_CARD)


def test_detector_volumes():
    volume = read_geometry(CMS_CARD).getDetector(False)
    names = {volume.GetNode(i).GetVolume().GetName() for i in range(volume.GetNdaughters())}
    assert {"tracker", "ECal_barrel", "ECal_endcap", "HCal_barrel", "HCal_endcap", "muons_barrel", "muons_endcap"} <= names


@pytest.mark.parametrize("card, calorimeters", [
    ("delphes_card_CMS.tcl", "ECal,HCal"),
    ("delphes_card_ATLAS.tcl", "ECal,HCal"),
    ("delphes_card_LHCb.tcl", "ECal,HCal"),
    ("delphes_card_FCCeh.tcl", "Calorimeter"),
    ("delphes_card_IDEA.tcl", "Calorimeter"),
    ("delphes_card_ILCgen.tcl", "ECal,HCal"),
    ("delphes_card_CLICdet_Stage3_fcal.tcl", "ECal,HCal"),
    ("delphes_card_MuonColliderDet.tcl", "ECal,HCal"),
])
def test_calorimeters_found_in_the_cards(card, calorimeters):
    assert ROOT.DelphesEventDisplay7.FindCalorimeters(str(CARDS_DIR / card)) == calorimeters


def test_no_calorimeter(tmp_path):
    card = tmp_path / "card.tcl"
    card.write_text("set ExecutionPath {ParticlePropagator}\nmodule ParticlePropagator ParticlePropagator {\n  set Radius 1.0\n}\n")
    assert ROOT.DelphesEventDisplay7.FindCalorimeters(str(card)) == ""
