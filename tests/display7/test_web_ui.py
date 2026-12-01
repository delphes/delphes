"""End-to-end tests of the web interface: DelphesEventDisplay in web server
mode, driven by a headless Chromium (Playwright).

The tests of one page run in the order of the file and leave it as they
found it (light mode, all views open, no dialog); those that change the
program (quit, reload) use their own instance."""

import re
import struct
import zipfile

import pytest

from .conftest import CMS_CARD, DisplayProcess, needs_program

pytestmark = needs_program
playwright_api = pytest.importorskip("playwright.sync_api")

BRANCHES = ["Particle", "GenJet", "GenMissingET", "Jet", "Electron", "Photon", "Muon", "FatJet", "MissingET", "Track"]
DETECTOR = ["tracker", "ECal endcap", "ECal barrel", "HCal endcap", "HCal barrel", "muons barrel", "muons endcap"]
GL_VIEWS = ["Default Viewer", "RPhi View", "RhoZ View"]
BROWSER_ARGS = ["--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist"]
# resources missing in a standard ROOT installation
ALLOWED_404 = ("Component-preload.js", "favicon.ico")
# console errors from ROOT's code: recent Chrome versions refuse the "unload"
# handler of OpenUI5 (JSROOT closes the connection on "beforeunload")
ALLOWED_ERRORS = ("Component-preload", "Failed to load resource", "Permissions policy violation: unload is not allowed")


@pytest.fixture(scope="session")
def browser():
    with playwright_api.sync_playwright() as pw:
        try:
            chromium = pw.chromium.launch(channel="chrome", headless=True, args=BROWSER_ARGS)
        except Exception:
            try:
                chromium = pw.chromium.launch(headless=True, args=BROWSER_ARGS)
            except Exception as error:
                pytest.skip(f"no Chromium for Playwright: {error}")
        yield chromium
        chromium.close()


class UI:
    """The main page of the display, and helpers to read and drive it."""

    def __init__(self, browser, process):
        self.process = process
        self.context = browser.new_context(viewport={"width": 1600, "height": 1000}, accept_downloads=True)
        self.context.set_default_timeout(15000)
        self.page = self.context.new_page()
        self.errors, self.missing = [], []
        self.page.on("console", lambda m: self.errors.append(m.text) if m.type == "error" else None)
        self.page.on("pageerror", lambda e: self.errors.append(f"page error: {e}"))
        self.page.on("response", lambda r: self.missing.append(r.url) if r.status == 404 else None)
        self.open(process.window_url())

    def open(self, url):
        self.page.goto(url)
        self.wait_ready()

    def wait_ready(self):
        self.page.wait_for_function(
            "() => [...document.querySelectorAll('li.sapMTreeItemBase .sapMText')].some(e => e.textContent.trim() == 'Detector')"
            " && document.querySelector('[id$=legoPlotPlace] svg')", timeout=60000)
        self.page.wait_for_timeout(1000)

    def close(self):
        self.context.close()

    def unexpected_errors(self):
        errors = [e for e in self.errors if not any(a in e for a in ALLOWED_ERRORS)]
        missing = [u for u in self.missing if not u.split("?")[0].endswith(ALLOWED_404)]
        return errors + [f"404 {u}" for u in missing]

    # reading the page

    def evaluate(self, script, arg=None):
        return self.page.evaluate(script, arg)

    def tree_labels(self):
        return self.evaluate("() => [...document.querySelectorAll('li.sapMTreeItemBase .sapMText')]"
                             ".filter(e => e.offsetParent).map(e => e.textContent.trim())")

    def tree_checkbox(self, label):
        row = self.page.locator("xpath=//li[contains(@class,'sapMTreeItemBase')]"
                                f"[.//span[contains(@class,'sapMText') and normalize-space(.)='{label}']]").first
        return row.locator(".sapMCb").first

    def is_checked(self, label):
        return self.tree_checkbox(label).get_attribute("aria-checked") == "true"

    def table_rows(self):
        """Cells of the particle list, row by row (only the filled rows)."""
        cells = self.evaluate("() => [...document.querySelectorAll('.eveTableCellFiltered, .eveTableCellUnfiltered')]"
                              ".filter(e => e.offsetParent).map(e => e.textContent)")
        headers = self.evaluate("() => [...document.querySelectorAll('.sapUiTableHeaderCell, .sapUiTableColCell')]"
                                ".filter(e => e.offsetParent).map(e => e.textContent.trim())")
        rows = [cells[i:i + len(headers)] for i in range(0, len(cells), len(headers))] if headers else []
        return headers, [r for r in rows if r and r[0] not in ("", "null")]

    def view_bars(self, title):
        """Number of visible view toolbars with this title."""
        return self.evaluate("t => [...document.querySelectorAll('.sapMTB')].filter(e => e.offsetParent && "
                             "[...e.querySelectorAll('*')].some(x => x.childElementCount == 0 && x.textContent.trim() == t)).length", title)

    def view_bar(self, title):
        """The toolbar of a view: the innermost visible toolbar with this title and buttons."""
        found = self.evaluate("""t => {
            const bars = [...document.querySelectorAll('.sapMTB')].filter(e => e.offsetParent && e.querySelector('button') &&
                [...e.querySelectorAll('*')].some(x => x.childElementCount == 0 && x.textContent.trim() == t));
            bars.sort((a, b) => a.querySelectorAll('*').length - b.querySelectorAll('*').length);
            document.querySelectorAll('[data-test-view]').forEach(e => e.removeAttribute('data-test-view'));
            if (bars.length) bars[0].setAttribute('data-test-view', t);
            return bars.length > 0; }""", title)
        assert found, f"no toolbar of the view {title!r}"
        return self.page.locator(f"[data-test-view='{title}']")

    def toolbar_button(self, text):
        return self.page.locator(f"xpath=//button[.//*[normalize-space(.)='{text}']]").first

    def manager(self, script):
        """Evaluates script(mgr) with the EveManager of the page."""
        return self.evaluate("s => { const c = sap.ui.core.Element.registry.filter(c => c.getController && c.getController()"
                             " && c.getController().mgr)[0].getController(); return (new Function('mgr', s))(c.mgr); }", script)

    def lego_texts(self):
        return self.evaluate("() => [...document.querySelectorAll('[id$=legoPlotPlace] svg text')].map(t => t.textContent)")

    def wait_lego_text(self, text, shown, timeout=15000):
        """Waits until the calorimeter view shows (or no longer shows) a text."""
        self.page.wait_for_function("([text, shown]) => [...document.querySelectorAll('[id$=legoPlotPlace] svg text')]"
                                    ".some(t => t.textContent == text) == shown", arg=[text, shown], timeout=timeout)

    def lego_tooltip_at(self, eta, phi, pattern):
        """Tooltip of the calorimeter view near (eta, phi) that matches the regular expression ("" if none)."""
        x, y = self.evaluate("""([eta, phi]) => {
            const place = [...document.querySelectorAll('[id$=legoPlotPlace]')].filter(e => e.getBoundingClientRect().width > 0)[0];
            const svg = place.querySelector('svg').getBoundingClientRect();
            const ctrl = sap.ui.core.Element.registry.filter(c => c.getController && c.getController() && c.getController().canv_painter)[0].getController();
            const frame = ctrl.canv_painter.getFramePainter();  // JSROOT axis to pixel conversions
            return [svg.left + frame.getFrameX() + frame.grx(eta), svg.top + frame.getFrameY() + frame.gry(phi)]; }""", [eta, phi])
        for dx, dy in [(0, 0), (3, 0), (-3, 0), (0, 3), (0, -3), (6, 0), (-6, 0), (0, 6), (0, -6)]:
            self.page.mouse.move(x + dx, y + dy)
            self.page.wait_for_timeout(200)
            texts = [t for t in self.lego_texts() if re.search(pattern, t)]
            if texts:
                return " | ".join(texts)
        return ""

    # actions

    def click(self, text, wait=3000):
        self.toolbar_button(text).click()
        self.page.wait_for_timeout(wait)

    def download(self, click):
        with self.page.expect_download(timeout=30000) as info:
            click()
        return info.value

    def help_dialog(self, item):
        self.toolbar_button("Help").click()
        self.page.locator(f"xpath=//li[.//*[normalize-space(.)='{item}']]").first.click()
        dialog = self.page.locator(".sapMDialog").last
        dialog.wait_for(state="visible")
        return dialog


@pytest.fixture(scope="module")
def ui(browser, sample, tmp_path_factory):
    process = DisplayProcess([CMS_CARD, sample], tmp_path_factory.mktemp("ui") / "display.log")
    page = UI(browser, process)
    yield page
    page.close()
    process.stop()


@pytest.fixture
def own_ui(browser, sample, tmp_path):
    """A display of its own, for the tests that stop or reload it."""
    started = []

    def start(*args):
        process = DisplayProcess(list(args) + [CMS_CARD, sample], tmp_path / f"display{len(started)}.log")
        page = UI(browser, process)
        started.append((page, process))
        return page

    yield start
    for page, process in started:
        page.close()
        process.stop()


def png_size(data):
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    return struct.unpack(">II", data[16:24])


#------------------------------------------------------------------------------
# layout


def test_page_loads_without_errors(ui):
    assert ui.page.title() == "Delphes event display"
    assert ui.unexpected_errors() == []


def test_tree_lists_collections_and_detector(ui):
    assert ui.tree_labels() == ["Collections"] + BRANCHES + ["Detector"] + DETECTOR


def test_default_visibility(ui):
    for branch in BRANCHES:
        assert ui.is_checked(branch) == (branch not in ("Particle", "GenJet", "GenMissingET")), branch
    assert all(ui.is_checked(volume) for volume in DETECTOR)


def test_table_is_below_the_tree(ui):
    tree = ui.page.locator("xpath=//li[contains(@class,'sapMTreeItemBase')][.//span[normalize-space(.)='Collections']]").first.bounding_box()
    table = ui.view_bar("Table").bounding_box()
    main = ui.view_bar("Default Viewer").bounding_box()
    assert table["y"] > tree["y"]
    assert table["x"] + table["width"] <= main["x"] + 1
    # the table cannot be swapped with or closed like the other views
    assert [b.get_attribute("title") for b in ui.view_bar("Table").locator("button").all() if b.is_visible()] == ["single view"]


def test_all_views_are_shown(ui):
    for view in GL_VIEWS + ["Lego", "Table"]:
        assert ui.view_bars(view) == 1, view


def test_table_lists_the_jets(ui, sample_tree):
    sample_tree.GetEntry(0)
    headers, rows = ui.table_rows()
    assert headers[:5] == ["Idx", "Filtered", "pT", "eta", "phi"]
    assert [r[2] for r in rows] == [f"{j.PT:.2f}" for j in sample_tree.Jet]


#------------------------------------------------------------------------------
# calorimeter view


def test_calorimeter_view(ui):
    texts = ui.lego_texts()
    for label in ("ECAL", "HCAL", "Jet R=0.5", "FatJet R=0.8", "MissingET"):
        assert label in texts
    assert any(re.fullmatch(r"area ∝ E, max \d+ GeV", t) for t in texts)


def test_calorimeter_tooltips(ui, sample_tree):
    sample_tree.GetEntry(0)
    jet = sample_tree.Jet.At(0)
    # on the circle of the leading jet
    assert ui.lego_tooltip_at(jet.Eta + 0.5, jet.Phi, re.escape(f"Jet 0: pT {jet.PT:.1f} GeV"))
    # in the cells of the most energetic towers (away from the borders of the map)
    towers = sorted((t for t in sample_tree.Tower if abs(t.Eta) < 2.5 and abs(t.Phi) < 2.8), key=lambda t: -t.E)[:5]
    assert towers
    assert any(ui.lego_tooltip_at(t.Eta, t.Phi, r"ECAL \d+\.\d GeV, HCAL \d+\.\d GeV") for t in towers)


def test_maximized_calorimeter_view(ui):
    ui.view_bar("Lego").locator("button[title='single view']").click()
    ui.page.wait_for_timeout(3000)
    buttons = [b.get_attribute("title") or b.inner_text().strip() for b in ui.page.locator("button").all() if b.is_visible()]
    assert "Save this view as a PNG file" in buttons and "Back" in buttons
    assert "ECAL" in ui.lego_texts()
    download = ui.download(lambda: ui.page.locator("button[title='Save this view as a PNG file']").first.click())
    assert re.fullmatch(r"sample_event0_\d{8}-\d{6}_Lego\.png", download.suggested_filename)
    width, height = png_size(open(download.path(), "rb").read())
    assert width > 500 and height > 300
    ui.click("Back")
    for view in GL_VIEWS + ["Lego", "Table"]:
        assert ui.view_bars(view) == 1, view


#------------------------------------------------------------------------------
# showing and hiding


def test_collection_checkbox(ui):
    ui.tree_checkbox("Jet").click()
    ui.wait_lego_text("Jet R=0.5", shown=False)
    assert not ui.is_checked("Jet")
    ui.tree_checkbox("Jet").click()
    ui.wait_lego_text("Jet R=0.5", shown=True)
    assert ui.is_checked("Jet")


def test_detector_checkbox(ui):
    ui.tree_checkbox("tracker").click()
    ui.page.wait_for_timeout(1500)
    assert not ui.is_checked("tracker")
    assert ui.is_checked("ECal barrel")
    ui.tree_checkbox("tracker").click()
    ui.page.wait_for_timeout(1500)
    assert ui.is_checked("tracker")


def test_close_and_reopen_a_view(ui):
    ui.view_bar("RhoZ View").locator("button[title='destroy']").click()
    ui.page.wait_for_timeout(2000)
    assert ui.view_bars("RhoZ View") == 0
    ui.toolbar_button("Views").click()
    ui.page.locator("xpath=//*[@role='menuitem'][normalize-space(.)='RhoZ View' or .//*[normalize-space(.)='RhoZ View']]").first.click()
    ui.page.wait_for_timeout(3000)
    assert ui.view_bars("RhoZ View") == 1


#------------------------------------------------------------------------------
# dark mode and screenshots


def test_dark_mode(ui):
    ui.click("Dark", wait=4000)
    try:
        assert ui.evaluate("() => sap.ui.getCore().getConfiguration().getTheme()") == "sap_fiori_3_dark"
        viewers = ui.manager("return Object.fromEntries(mgr.FindViewers().map(v => [v.fName, !!v.BlackBg]))")
        assert viewers == {"Default Viewer": True, "RPhi View": True, "RhoZ View": True, "Lego": False, "Table": False}
        # the particle list stays readable
        color = ui.evaluate("() => getComputedStyle([...document.querySelectorAll('.eveTableCellFiltered')].filter(e => e.offsetParent)[0]).color")
        assert color == "rgb(250, 250, 250)"
    finally:
        ui.click("Dark", wait=4000)
    assert ui.evaluate("() => sap.ui.getCore().getConfiguration().getTheme()") == "sap_fiori_3"
    assert not any(ui.manager("return mgr.FindViewers().map(v => !!v.BlackBg)"))


def test_screenshot_of_all_views(ui):
    download = ui.download(lambda: ui.toolbar_button("Screenshot").click())
    name = download.suggested_filename
    match = re.fullmatch(r"(sample_event0_\d{8}-\d{6})\.zip", name)
    assert match, name
    with zipfile.ZipFile(download.path()) as archive:
        assert archive.testzip() is None  # CRCs of the zip encoder of the page
        assert archive.namelist() == [f"{match.group(1)}_{v}.png" for v in ("3D", "RPhi", "RhoZ", "Lego")]
        for member in archive.namelist():
            width, height = png_size(archive.read(member))
            assert width > 100 and height > 100, member


#------------------------------------------------------------------------------
# help


def test_user_guide(ui):
    dialog = ui.help_dialog("User Guide")
    text = dialog.inner_text()
    try:
        assert "User guide" in text
        for heading in ("Navigating", "Views", "Calorimeter view", "Showing and hiding", "Particle list",
                        "Summary page", "Dark mode and screenshots", "About"):
            assert heading in text
        assert "arXiv:1307.6346" in text
    finally:
        dialog.locator("xpath=.//button[.//*[normalize-space(.)='Close']]").click()


def test_contact(ui):
    dialog = ui.help_dialog("Contact")
    try:
        assert "Delphes support" in dialog.inner_text()
        assert "github.com/delphes/delphes/issues" in dialog.inner_html()
        assert dialog.locator("xpath=.//button[.//*[normalize-space(.)='Open the issue tracker']]").count() == 1
    finally:
        dialog.locator("xpath=.//button[.//*[normalize-space(.)='Close']]").click()


#------------------------------------------------------------------------------
# navigation and summary page


def test_navigation(ui, sample_tree):
    try:
        for button, event in (("Next event", 1), ("Last event", 9), ("Previous event", 8), ("First event", 0)):
            ui.click(button)
            assert ui.process.wait_for(rf"\*\* Loaded event {event}\s*$", timeout=10)
            assert ui.manager("return mgr.commands.length") > 0
        sample_tree.GetEntry(0)
        assert [r[2] for r in ui.table_rows()[1]] == [f"{j.PT:.2f}" for j in sample_tree.Jet]
    finally:
        ui.click("First event")


def test_summary_page(ui):
    ui.click("Summary", wait=1000)
    summary = ui.context.new_page()
    summary.goto(ui.process.window_url(window=2))
    summary.wait_for_function("() => document.querySelectorAll('#plots svg').length > 0", timeout=30000)
    assert summary.title()
    assert summary.locator("#event").input_value() == "0"
    assert summary.locator("#entries").inner_text().strip().endswith("10")
    # the summary page follows the display, and navigates it
    ui.click("Next event")
    summary.wait_for_function("() => document.querySelector('#event').value == '1'", timeout=10000)
    summary.locator("#prev").click()
    assert ui.process.wait_for(r"\*\* Loaded event 0\s*$", timeout=10)
    # the sample distributions
    summary.locator("#fill").click()
    summary.wait_for_function("() => /10 events/.test(document.body.innerText)", timeout=60000)
    summary.close()


#------------------------------------------------------------------------------
# tests with a display of their own


def test_dark_mode_is_remembered(own_ui):
    ui = own_ui()
    ui.click("Dark", wait=4000)
    ui.open(ui.page.url)
    assert ui.evaluate("() => sap.ui.getCore().getConfiguration().getTheme()") == "sap_fiori_3_dark"
    assert ui.toolbar_button("Dark").get_attribute("aria-pressed") == "true"


def test_first_event_option(own_ui, sample_tree):
    ui = own_ui("--event=3")
    sample_tree.GetEntry(3)
    assert [r[2] for r in ui.table_rows()[1]] == [f"{j.PT:.2f}" for j in sample_tree.Jet]


def test_quit(own_ui):
    ui = own_ui()
    ui.toolbar_button("Quit").click()
    assert ui.process.wait_exit(15) == 0
    assert "** Quit" in ui.process.output()


def test_no_errors_in_any_event(own_ui):
    # e.g. particles produced outside the propagator volume have tracks without points, whose
    # projections broke the binary stream of the scenes ("offset mismatch" in the console)
    ui = own_ui()
    for event in range(1, 10):
        ui.click("Next event", wait=2500)
        assert ui.process.wait_for(rf"\*\* Loaded event {event}\s*$", timeout=10)
    assert ui.unexpected_errors() == []
