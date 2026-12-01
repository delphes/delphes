"""Fixtures of the tests of the EVE7 event display (display7/).

The tests need the CMake build of the display (libDelphesDisplay7 and the
DelphesEventDisplay program), which is only made when ROOT provides EVE7;
they are skipped otherwise. The program and the DelphesHepMC2 reader used to
make the sample are looked for in $DELPHES_BIN_DIR, in the PATH, then in
install/bin, build/display7, build/readers and the top directory; the
libraries must be in the library path, e.g.

    LD_LIBRARY_PATH=$PWD/install/lib python -m pytest tests/display7

The tests of the web interface (test_web_ui.py) also need Playwright with a
Chromium browser (pip install playwright; playwright install chromium); they
are skipped without it.
"""

import base64
import contextlib
import json
import os
import re
import shutil
import socket
import subprocess
import time
from pathlib import Path

import pytest
import ROOT

REPO_ROOT = Path(__file__).resolve().parents[2]
CARDS_DIR = REPO_ROOT / "cards"
CMS_CARD = CARDS_DIR / "delphes_card_CMS.tcl"
HEPMC_SAMPLE = REPO_ROOT / "tests" / "data" / "test.hepmc2"


def find_program(name, *subdirs):
    """Path of a program of the Delphes build, or None."""
    candidates = []
    if os.environ.get("DELPHES_BIN_DIR"):
        candidates.append(Path(os.environ["DELPHES_BIN_DIR"]) / name)
    found = shutil.which(name)
    if found:
        candidates.append(Path(found))
    candidates += [REPO_ROOT / d / name for d in ("install/bin",) + subdirs + ("",)]
    for path in candidates:
        if path.is_file() and os.access(path, os.X_OK):
            return path
    return None


EVENT_DISPLAY = find_program("DelphesEventDisplay", "build/display7")
HEPMC2_READER = find_program("DelphesHepMC2", "build/readers", "build")

ROOT.gSystem.Load("libDelphes")
DISPLAY7_LIBRARY = ROOT.gSystem.Load("libDelphesDisplay7") >= 0
if DISPLAY7_LIBRARY:
    ROOT.gInterpreter.AddIncludePath(str(REPO_ROOT))
    ROOT.gInterpreter.AddIncludePath(str(REPO_ROOT / "external"))
    ROOT.gInterpreter.Declare(
        '#include "display/Delphes3DGeometry.h"\n'
        '#include "display7/DelphesEventDisplay7.h"\n'
        '#include "ROOT/REveManager.hxx"\n'
        '#include "ROOT/REveScene.hxx"\n'
        '#include "ROOT/REveViewer.hxx"\n'
    )

needs_library = pytest.mark.skipif(not DISPLAY7_LIBRARY, reason="libDelphesDisplay7 not built (no ROOT EVE7) or not in the library path")
needs_program = pytest.mark.skipif(EVENT_DISPLAY is None, reason="DelphesEventDisplay not built (no ROOT EVE7)")


_geometry_manager = []


def geometry_manager():
    """The TGeoManager of all the tests: a new one deletes the geometry of the previous one."""
    if not _geometry_manager:
        manager = ROOT.TGeoManager("delphes", "Delphes geometry")
        ROOT.SetOwnership(manager, False)
        _geometry_manager.append(manager)
    return _geometry_manager[0]


def free_port():
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        return sock.getsockname()[1]


@pytest.fixture(scope="session")
def sample(tmp_path_factory):
    """Delphes output file of the 10 events of tests/data/test.hepmc2 (CMS card)."""
    if HEPMC2_READER is None:
        pytest.skip("DelphesHepMC2 not found")
    directory = tmp_path_factory.mktemp("display7")
    # the CMS card with a fixed random seed (0, the default, takes one from the clock)
    card = directory / "delphes_card_CMS_seed.tcl"
    card.write_text(CMS_CARD.read_text() + "\nset RandomSeed 12345\n")
    output = directory / "sample.root"
    result = subprocess.run([str(HEPMC2_READER), str(card), str(output), str(HEPMC_SAMPLE)],
                            cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stdout + result.stderr
    return output


@pytest.fixture(scope="session")
def sample_tree(sample):
    """The Delphes tree of the sample, to compare with the display."""
    tfile = ROOT.TFile.Open(str(sample))
    tree = tfile.Get("Delphes")
    yield tree
    tfile.Close()


#------------------------------------------------------------------------------
# the DelphesEventDisplay program


class DisplayProcess:
    """DelphesEventDisplay started in web server mode, with its output in a log file."""

    def __init__(self, args, log_path, cwd=REPO_ROOT):
        self.log_path = Path(log_path)
        self.port = free_port()
        self.log = open(self.log_path, "w")
        self.process = subprocess.Popen([str(EVENT_DISPLAY), f"--web=server:{self.port}"] + [str(a) for a in args],
                                        cwd=cwd, stdout=self.log, stderr=subprocess.STDOUT)

    def output(self):
        return self.log_path.read_text(errors="replace")

    def wait_for(self, pattern, timeout=120):
        """First match of the regular expression in the output (None if the program ends first)."""
        deadline = time.time() + timeout
        while time.time() < deadline:
            match = re.search(pattern, self.output())
            if match:
                return match
            if self.process.poll() is not None:
                return re.search(pattern, self.output())
            time.sleep(0.2)
        raise TimeoutError(f"no {pattern!r} in the output of DelphesEventDisplay:\n{self.output()[-3000:]}")

    def window_url(self, window=1):
        """Address of the main page (window 1) or of the summary page (window 2)."""
        match = self.wait_for(rf"(http://localhost:\d+/win{window}/\S*)")
        assert match, self.output()[-3000:]
        return match.group(1)

    def wait_exit(self, timeout=10):
        try:
            return self.process.wait(timeout)
        except subprocess.TimeoutExpired:
            return None

    def stop(self):
        if self.process.poll() is None:
            self.process.terminate()
            if self.wait_exit(10) is None:
                self.process.kill()
                self.process.wait()
        self.log.close()


@pytest.fixture
def start_display(tmp_path):
    """Starts DelphesEventDisplay in web server mode; stopped at the end of the test."""
    processes = []

    def start(*args, name="display"):
        process = DisplayProcess(args, tmp_path / f"{name}{len(processes)}.log")
        processes.append(process)
        return process

    yield start
    for process in processes:
        process.stop()


#------------------------------------------------------------------------------
# the display created in the test process


def children(element):
    return list(element.RefChildren())


def child(element, name):
    for c in children(element):
        if c.GetName() == name:
            return c
    raise KeyError(f"no {name!r} in {element.GetName()!r}: {[c.GetName() for c in children(element)]}")


@contextlib.contextmanager
def change_guard():
    """Changes of the EVE elements, as done by the web interface."""
    guard = ROOT.ROOT.Experimental.REveManager.ChangeGuard()
    try:
        yield
    finally:
        del guard


def resolve_refs(data):
    """Replaces the {"$ref": n} of the JSON of TBufferJSON by the n-th object (counted in the
    order they are written, from 0 for the top object)."""
    objects = []

    def collect(value):
        if isinstance(value, dict):
            if "_typename" in value:
                objects.append(value)
            for v in value.values():
                collect(v)
        elif isinstance(value, list):
            for v in value:
                collect(v)

    def replace(value):
        if isinstance(value, dict):
            if set(value) == {"$ref"}:
                return objects[value["$ref"]]
            for k, v in value.items():
                value[k] = replace(v)
        elif isinstance(value, list):
            for i, v in enumerate(value):
                value[i] = replace(v)
        return value

    collect(data)
    return replace(data)


class DisplayModel:
    """Access to the EVE scenes of a DelphesEventDisplay7 created in this process."""

    def __init__(self, display):
        self.display = display
        self.eve = ROOT.ROOT.Experimental.gEve

    def scene(self, name):
        return child(self.eve.GetScenes(), name)

    def viewer(self, name):
        return child(self.eve.GetViewers(), name)

    def collections(self):
        return children(self.scene("Collections"))

    def collection(self, name):
        return child(self.scene("Collections"), name)

    def items(self, name):
        """Per-object entries of a collection (without its item editor)."""
        return [c for c in children(self.collection(name)) if not c.GetName().endswith("Items")]

    def detector_toggles(self):
        return children(child(self.scene("Detector"), "Detector"))

    def lego_canvas(self):
        """The JSON of the canvas of the calorimeter view, as sent to the browser."""
        element = child(self.scene("Lego"), "Calorimeter view")
        return resolve_refs(json.loads(base64.b64decode(str(element.GetTitle()))))

    def lego_primitives(self, typename=None):
        primitives = self.lego_canvas()["fPrimitives"]["arr"]
        return [p for p in primitives if typename is None or p["_typename"] == typename]

    def geometry_elements(self, prefix):
        """Elements of the detector named prefix_* in the 3D, R-Phi and Rho-Z scenes."""
        found = []

        def walk(element):
            for c in children(element):
                if c.GetName().startswith(prefix + "_"):
                    found.append(c)
                walk(c)

        for scene in ("Geometry scene", "RPhi Geometry", "RhoZ Geometry"):
            walk(self.scene(scene))
        return found


@pytest.fixture(scope="session")
def display_model(sample):
    """One DelphesEventDisplay7 (CMS card) for all the tests of the session: EVE7
    has a single manager per process. Tests that change it restore its state."""
    if not DISPLAY7_LIBRARY:
        pytest.skip("libDelphesDisplay7 not available")
    # web server mode: the server is started, no browser is opened
    ROOT.gROOT.SetWebDisplay(f"server:{free_port()}")
    geometry = ROOT.Delphes3DGeometry(geometry_manager(), True)
    geometry.readFile(str(CMS_CARD), "ParticlePropagator", "ChargedHadronTrackingEfficiency", "MuonEfficiency", "ECal,HCal")
    display = ROOT.DelphesEventDisplay7(str(CMS_CARD), str(sample), geometry)
    ROOT.SetOwnership(display, False)
    model = DisplayModel(display)
    model.geometry = geometry
    yield model


@pytest.fixture
def model(display_model):
    """The display at the first event, in light mode, with the default visibility."""
    display = display_model.display
    defaults = {c.GetName(): bool(c.GetRnrSelf()) for c in display_model.collections()}
    display.GotoEvent(0)
    yield display_model
    with change_guard():
        for c in display_model.collections():
            if bool(c.GetRnrSelf()) != defaults[c.GetName()]:
                c.SetRnrState(defaults[c.GetName()])
        for toggle in [child(display_model.scene("Detector"), "Detector")] + display_model.detector_toggles():
            toggle.SetRnrState(True)
        display.SetDarkMode(False)
    display.GotoEvent(0)
