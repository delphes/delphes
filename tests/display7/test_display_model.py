"""The display, created in the test process and inspected through its EVE
scenes (what the web interface shows), compared with the Delphes tree."""

import math
import re

import pytest
import ROOT

from .conftest import change_guard, child, children, needs_library

pytestmark = needs_library

BRANCHES = ["Particle", "GenJet", "GenMissingET", "Jet", "Electron", "Photon", "Muon", "FatJet", "MissingET", "Track"]
GENERATED = {"Particle", "GenJet", "GenMissingET"}
VIEWERS = ["Default Viewer", "RPhi View", "RhoZ View", "Lego", "Table"]
DETECTOR = ["tracker", "ECal endcap", "ECal barrel", "HCal endcap", "HCal barrel", "muons barrel", "muons endcap"]
JET_RADIUS = {"Jet": 0.5, "FatJet": 0.8}  # ParameterR of the jet finders of the CMS card
KBLACK, KWHITE = 1, 0


def branch(tree, name, event):
    tree.GetEntry(event)
    return getattr(tree, name)


def first_event_with(tree, name, minimum=1):
    for event in range(tree.GetEntries()):
        if branch(tree, name, event).GetEntriesFast() >= minimum:
            return event
    pytest.skip(f"no event with {minimum} {name} in the sample")


def values(array):
    """Values of an array of the JSON of TBufferJSON (plain, or {"$arr", "len", "v"} with optional
    positions "p" and repetitions "n", possibly in several pieces v0, v1, ...)."""
    if isinstance(array, list):
        return array
    out = [0.0] * array["len"]
    pieces = [""] + [str(k) for k in range(array["len"])]
    for k in pieces:
        if "v" + k not in array:
            continue
        pos, value, count = array.get("p" + k, 0), array["v" + k], array.get("n" + k)
        if count:
            out[pos:pos + count] = [value] * count
        elif isinstance(value, list):
            out[pos:pos + len(value)] = value
        else:
            out[pos] = value
    return out


def wrap(phi):
    return math.atan2(math.sin(phi), math.cos(phi))


def navigator(model):
    def walk(element):
        for c in children(element):
            if type(c).__name__ == "DelphesEventNavigator7":
                return c
            found = walk(c)
            if found:
                return found
        return None

    return walk(model.eve.GetWorld())


#------------------------------------------------------------------------------
# structure


def test_sample_and_first_event(model):
    assert model.display.GetEntries() == 10
    assert model.display.GetCurrentEvent() == 0


def test_views(model):
    assert [v.GetName() for v in children(model.eve.GetViewers())] == VIEWERS
    scenes = {s.GetName() for s in children(model.eve.GetScenes())}
    assert {"Geometry scene", "Event scene", "RPhi Geometry", "RPhi Event Data", "RhoZ Geometry",
            "RhoZ Event Data", "Detector", "Lego", "Tables", "Collections"} <= scenes


def test_one_collection_per_branch(model, sample_tree):
    assert [c.GetName() for c in model.collections()] == BRANCHES
    for name in BRANCHES:
        assert sample_tree.GetBranch(name), name
        # the item editor of EVE7 comes first
        assert children(model.collection(name))[0].GetName() == f"{name}Items"


def test_generator_level_branches_start_hidden(model):
    for c in model.collections():
        assert bool(c.GetRnrSelf()) == (c.GetName() not in GENERATED), c.GetName()


def test_navigator_title_and_name(model):
    nav = navigator(model)
    assert nav, "no DelphesEventNavigator7 in the EVE world"
    assert nav.GetTitle() == "sample"
    assert nav.GetName() == "Event 0 / 10"
    model.display.GotoEvent(4)
    assert nav.GetName() == "Event 4 / 10"


#------------------------------------------------------------------------------
# objects of the current event


def drawn_objects(tree, name, event):
    """Objects of a branch shown by the display: all, but only the final-state generated particles."""
    objects = list(branch(tree, name, event))
    return [p for p in objects if p.Status == 1] if name == "Particle" else objects


@pytest.mark.parametrize("event", [0, 3, 9])
def test_one_entry_per_object(model, sample_tree, event):
    model.display.GotoEvent(event)
    for name in BRANCHES:
        assert len(model.items(name)) == len(drawn_objects(sample_tree, name, event)), name


def test_jet_entries(model, sample_tree):
    event = first_event_with(sample_tree, "Jet", 2)
    model.display.GotoEvent(event)
    jets = branch(sample_tree, "Jet", event)
    expected = [f"jet {i}: pT {j.PT:.1f} GeV, eta {j.Eta:.2f}, phi {j.Phi:.2f}" for i, j in enumerate(jets)]
    assert [item.GetName() for item in model.items("Jet")] == expected


def test_missing_et_entry(model, sample_tree):
    met = branch(sample_tree, "MissingET", 0).At(0)
    assert [item.GetName() for item in model.items("MissingET")] == [f"Missing Et: {met.MET:.1f} GeV, phi {met.Phi:.2f}"]


def test_entries_are_ascii(model):
    # the Qt6 window decodes the names as Latin-1
    for name in BRANCHES:
        for item in model.items(name):
            assert item.GetName().isascii(), item.GetName()


#------------------------------------------------------------------------------
# navigation


def test_next_and_previous_event(model):
    model.display.NextEvent()
    assert model.display.GetCurrentEvent() == 1
    model.display.NextEvent()
    model.display.PreviousEvent()
    assert model.display.GetCurrentEvent() == 1


@pytest.mark.parametrize("start, move", [(0, "PreviousEvent"), (9, "NextEvent")])
def test_navigation_stops_at_the_ends(model, start, move):
    model.display.GotoEvent(start)
    getattr(model.display, move)()
    assert model.display.GetCurrentEvent() == start


@pytest.mark.parametrize("event", [-1, 10, 1000])
def test_goto_missing_event(model, event):
    model.display.GotoEvent(5)
    model.display.GotoEvent(event)
    assert model.display.GetCurrentEvent() == 5


def test_expanded_state_does_not_leak_between_events(model, sample_tree):
    # entries are rebuilt at each event
    for event in (2, 0, 2):
        model.display.GotoEvent(event)
        assert len(model.items("Track")) == len(drawn_objects(sample_tree, "Track", event))


#------------------------------------------------------------------------------
# showing and hiding


def drawn(model, scene, name):
    return child(model.scene(scene), name)


def test_hide_and_show_a_collection(model):
    with change_guard():
        model.collection("Jet").SetRnrState(False)
    for scene, name in (("Event scene", "Jet"), ("RPhi Event Data", "Jet [P]"), ("RhoZ Event Data", "Jet [P]")):
        element = drawn(model, scene, name)
        assert not element.GetRnrSelf() and not element.GetRnrChildren(), (scene, name)
    with change_guard():
        model.collection("Jet").SetRnrState(True)
    assert drawn(model, "Event scene", "Jet").GetRnrChildren()


def test_show_generated_particles(model):
    with change_guard():
        model.collection("Particle").SetRnrState(True)
    assert drawn(model, "Event scene", "Particle").GetRnrChildren()


def test_hide_one_object(model, sample_tree):
    event = first_event_with(sample_tree, "Jet", 2)
    model.display.GotoEvent(event)
    with change_guard():
        model.items("Jet")[0].SetRnrSelf(False)
    cones = children(drawn(model, "Event scene", "Jet"))
    assert not cones[0].GetRnrSelf()
    assert cones[1].GetRnrSelf()
    assert not any(g["fName"].startswith("Jet 0:") for g in model.lego_primitives("TGraph"))
    assert any(g["fName"].startswith("Jet 1:") for g in model.lego_primitives("TGraph"))


def test_detector_list(model):
    assert [t.GetName() for t in model.detector_toggles()] == DETECTOR
    assert all(t.GetRnrSelf() for t in model.detector_toggles())


def test_hide_a_detector_volume(model):
    tracker = child(child(model.scene("Detector"), "Detector"), "tracker")
    elements = model.geometry_elements("tracker")
    assert elements, "no tracker in the geometry scenes"
    with change_guard():
        tracker.SetRnrState(False)
    assert not any(e.GetRnrSelf() for e in elements)
    assert all(e.GetRnrSelf() for e in model.geometry_elements("ECal_barrel"))
    with change_guard():
        tracker.SetRnrState(True)
    assert all(e.GetRnrSelf() for e in elements)


def test_hide_the_whole_detector(model):
    with change_guard():
        child(model.scene("Detector"), "Detector").SetRnrState(False)
    for volume in ("tracker", "ECal_barrel", "HCal_endcap", "muons_barrel"):
        assert not any(e.GetRnrSelf() for e in model.geometry_elements(volume)), volume


#------------------------------------------------------------------------------
# calorimeter view (eta-phi map drawn by JSROOT)


def test_lego_canvas_contents(model):
    names = [(p["_typename"], p.get("fName")) for p in model.lego_primitives()]
    assert names[:4] == [("TH2F", "DelphesLegoFrame"), ("TH2Poly", "Calorimeter grid"),
                         ("TH2Poly", "Calorimeter energy"), ("TH2Poly", "Calorimeter cell")]
    assert any(t == "TLegend" for t, _ in names)


def test_lego_legend(model):
    legend = model.lego_primitives("TLegend")[0]
    labels = [e["fLabel"] for e in legend["fPrimitives"]["arr"]]
    for label in ("ECAL", "HCAL", "Jet R=0.5", "FatJet R=0.8", "MissingET"):
        assert label in labels
    assert any(re.fullmatch(r"area #propto E, max \d+ GeV", label) for label in labels)


@pytest.mark.parametrize("name", ["Jet", "FatJet"])
def test_lego_jet_circles(model, sample_tree, name):
    event = first_event_with(sample_tree, name)
    model.display.GotoEvent(event)
    jets = list(branch(sample_tree, name, event))
    # a circle crossing phi = +-pi is drawn as two graphs of the same name
    points = {}
    for graph in model.lego_primitives("TGraph"):
        if graph["fName"].startswith(f"{name} "):
            points.setdefault(graph["fName"], []).extend(zip(values(graph["fX"]), values(graph["fY"])))
    assert list(points) == [f"{name} {i}: pT {j.PT:.1f} GeV, eta {j.Eta:.2f}, phi {j.Phi:.2f}" for i, j in enumerate(jets)]
    for jet, circle in zip(jets, points.values()):
        distances = [math.hypot(x - jet.Eta, wrap(y - jet.Phi)) for x, y in circle]
        assert max(abs(d - JET_RADIUS[name]) for d in distances) < 1e-3


def test_lego_missing_et_line(model, sample_tree):
    met = branch(sample_tree, "MissingET", 0).At(0)
    lines = [g for g in model.lego_primitives("TGraph") if g["fName"].startswith("MissingET")]
    assert len(lines) == 1
    assert all(y == pytest.approx(met.Phi) for y in values(lines[0]["fY"]))
    assert any(t["fTitle"] == f"MissingET {met.MET:.1f} GeV" for t in model.lego_primitives("TLatex"))


def test_lego_cells(model, sample_tree):
    cells = [p for p in model.lego_primitives("TH2Poly") if p["fName"] == "Calorimeter cell"][0]["fBins"]["arr"]
    assert cells, "no calorimeter cell"
    total = 0.0
    for cell in cells:
        # the tooltip shows the name of the polygon of the bin
        name = cell["fPoly"]["fName"]
        match = re.fullmatch(r"ECAL (\d+\.\d) GeV, HCAL (\d+\.\d) GeV", name)
        assert match, name
        assert cell["fContent"] == pytest.approx(float(match.group(1)) + float(match.group(2)), abs=0.11)
        total += cell["fContent"]
    towers = branch(sample_tree, "Tower", 0)
    assert total == pytest.approx(sum(t.E for t in towers), rel=1e-3)


def test_lego_follows_the_event(model, sample_tree):
    before = model.lego_canvas()
    model.display.GotoEvent(1)
    assert model.lego_canvas() != before


def test_lego_follows_the_collections(model):
    with change_guard():
        model.collection("Jet").SetRnrState(False)
    graphs = [g["fName"] for g in model.lego_primitives("TGraph")]
    assert not any(n.startswith("Jet ") for n in graphs)
    labels = [e["fLabel"] for e in model.lego_primitives("TLegend")[0]["fPrimitives"]["arr"]]
    assert "Jet R=0.5" not in labels


#------------------------------------------------------------------------------
# dark mode


def test_dark_mode(model):
    assert not model.display.GetDarkMode()
    assert model.lego_canvas()["fFillColor"] == KWHITE
    with change_guard():
        model.display.SetDarkMode(True)
    assert model.display.GetDarkMode()
    canvas = model.lego_canvas()
    assert canvas["fFillColor"] == KBLACK
    assert canvas["fFrameFillColor"] == KBLACK
    # dark mode survives a change of event
    model.display.GotoEvent(1)
    assert model.lego_canvas()["fFillColor"] == KBLACK
