# Delphes EVE7 event display (prototype)

Web-based event display built on ROOT EVE7 (`ROOT::Experimental::REve*`).
It sits next to the classic EVE display in `display/` and does not replace it.

## Requirements

ROOT 6.32 or later, built with `root7` and `webgui` (it provides
`libROOTEve`); tested with ROOT 6.32 and 6.40. With the ROOT packages of Fedora, install `root-graf3d-eve7`
(and `root-gui-qt6webdisplay` for the Qt6 window). CMake builds
`libDelphesDisplay7` and the `DelphesEventDisplay` program only when the
EVE7, web display and HTTP libraries of ROOT and their headers are found
(it prints whether it builds the display).
The legacy `./configure && make` build does not build it yet.

## Usage

```
DelphesEventDisplay cards/delphes_card_CMS.tcl delphes_output.root
```

The program opens the display in the Qt6 window of ROOT (or in the default
browser if ROOT has no Qt6 support), and runs until "Quit" in the toolbar or
Ctrl-C. Options (`DelphesEventDisplay --help`):

- `--web=server:PORT`: only start the web server, and print the address to
  open in a browser (e.g. on a remote machine, through an SSH tunnel);
  `--web=chrome`, `--web=firefox`, ... use that browser;
- `--event=N`: first event to show;
- `--summary`: open the summary page at start;
- `--tk-volume-from`, `--tk-coverage-from`, `--muon-acceptance-from`,
  `--calo-binning-from`: the modules of the card from which the drawn
  detector is built (tracker radius, half-length and magnetic field from a
  `ParticlePropagator`; tracker and muon eta coverage from the efficiency
  formulas of `ChargedHadronTrackingEfficiency` and `MuonEfficiency`;
  calorimeter layers and tower binning from `ECal,HCal`, ...). They only
  affect the detector, not the objects shown, and are found in the card by
  default (the calorimeters are those producing the towers).

The display can also be created from ROOT, which gives access to it from the
prompt:

```
root -l examples/EventDisplay7.C'("cards/delphes_card_CMS.tcl","delphes_output.root")'
```

The display opens in a web browser: a 3D view, R-Phi and Rho-Z projections,
an eta-phi map of the calorimeter ("Lego" view) and the particle list. The toolbar
buttons navigate through the events. From the ROOT prompt:

```
delphesDisplay7->GotoEvent(42);
delphesDisplay7->NextEvent();
delphesDisplay7->PreviousEvent();
```

### Showing and hiding objects

The tree on the left shows "Collections", with one entry per branch: its checkbox shows or hides the branch in all views. Generated
particles, generator-level jets and missing ET start hidden. Each branch
lists its objects ("jet 0: pT 149.0 GeV, eta -1.48, phi 2.20", ...), with a
checkbox for each one; hovering an entry highlights the object in the views.
The first entry of each branch ("JetItems", ...) is the item editor of EVE7,
which can also change the colour of each object. Expanded branches stay
expanded when another event is loaded.

Below the collections, "Detector" lists the detector volumes (tracker, ECAL
and HCAL barrel and endcaps, muon system, ...): their checkboxes show or
hide each volume, or the whole detector, in the 3D, R-Phi and Rho-Z views.

### Particle list

The "Table" view, below the tree on the left, lists the objects of each
branch (choose the branch in the drop-down list); its button shows it in the
whole window. Selecting a row highlights the object in all views, and
picking an object in a view selects its row. "Edit Collection Columns" adds
columns from C++ expressions on the object `i`, e.g. `i.BTag` for a jet.
Hovering an object in a view shows the first columns as a tooltip.

### Dark mode

The "Dark" button in the toolbar switches the interface to a dark theme,
with a black background in the 3D, R-Phi and Rho-Z views, a dark calorimeter
view and a dark summary page. The browser remembers the choice. If the
OpenUI5 of ROOT has no dark theme (e.g. the one bundled with ROOT 6.32), only
the views and the summary page turn dark.

### Screenshots

The "Screenshot" button of the toolbar saves the open views (3D, R-Phi,
Rho-Z, Lego) as PNG files in a zip archive. A maximized view has a camera
button that saves it as a PNG file. The file names contain the sample, the
event and the time, e.g. `delphes_output_event12_20261128-171825_RPhi.png`.
They go to the download folder of the browser.

### Help

Help > User Guide opens a short guide of the display (navigation, views and
mouse controls, calorimeter view, showing and hiding, particle list, summary
page, dark mode, screenshots); it is in `DelphesEventPage7.inc` and should
follow this README. Help > Contact shows how to reach the Delphes support:
the issue tracker on GitHub, https://github.com/delphes/delphes/issues.

### Summary page

The "Summary" button opens a second page with, for each branch, the
multiplicity, pT, eta and phi of the objects of the current event. "Fill from
sample" reads all events and adds the sample distributions (all, leading and
subleading objects, per event) for comparison; the current event then has
its own axis, on the right. The page also navigates
through the events (buttons, event number, left/right arrow keys).

```
delphesDisplay7->ShowSummary();  // open the page
delphesDisplay7->FillSummary();  // fill the sample distributions now
```

With `root --web=server`, the address of the page is printed when it is
opened.

## Tests

`tests/display7` holds the tests of the display (pytest, with the CMake
build installed, e.g. in `install/`):

```
LD_LIBRARY_PATH=$PWD/install/lib python -m pytest tests/display7
```

- `test_cli.py`: options and error messages of `DelphesEventDisplay`;
- `test_geometry.py`: detector read from the card (`Delphes3DGeometry`,
  calorimeters found in the cards);
- `test_display_model.py`: the display created in the test process, checked
  through its EVE scenes against the Delphes tree (collections and their
  entries, navigation, showing and hiding, the JSON of the calorimeter view,
  dark mode);
- `test_cards_smoke.py`: the program starts with the cards of `cards/`;
- `test_web_ui.py`: the web interface in a headless Chromium (Playwright:
  `pip install playwright; playwright install chromium`), from the tree to
  the screenshots, the help, the summary page and "Quit".

The sample is made from `tests/data/test.hepmc2` with the CMS card. The tests
are skipped when the display is not built (no ROOT EVE7) or, for
`test_web_ui.py`, without Playwright.

## Differences with the classic display

- Missing transverse energy is a dashed line whose length is proportional to
  MET (capped at the tracker radius); EVE7 has no arrow primitive.
- The calorimeter view ("Lego") is an eta-phi map drawn by JSROOT, as the 2D
  lego of the classic display: on the grid of the calorimeter cells (the
  coarsest binning of the calorimeters that produced the towers, read from
  the card), a red (ECAL) and a blue (HCAL) box per cell, with an area
  proportional to the energy on a common scale (a large deposit can cover
  several small cells); a circle of the jet radius (`ParameterR` of the jet
  finder) around each jet; a dashed line at the phi of the missing ET. It
  follows the checkboxes of the "Collections" tree. Hovering a cell shows its
  ECAL and HCAL energies, hovering a circle or the MET line the object.
- The calorimeter and muon endcaps are not drawn in the R-Phi projection.
- The HTML summary tables are replaced by the "Table" view, linked to the
  other views, and the summary plots by the summary page.

## Implementation notes

- `DelphesEventNavigator7` is the element whose methods the toolbar buttons
  call; the EVE7 server runs them with the scenes open for changes. Calls from
  the ROOT prompt go through `DelphesEventDisplay7::GotoEvent`, which takes
  `REveManager::ChangeGuard`.
- The `TClass` of every displayed type is built in the main thread before
  `REveManager::Show()`. Otherwise the web server threads build them when a
  browser connects, which runs the interpreter in a thread with a small stack
  and crashes.
- The detector is not projected by EVE7 in the 2D views: its projection
  rebuilds outlines from the tessellated mesh, which fails for the composite
  (boolean) shapes of `Delphes3DGeometry`. The volumes are axially symmetric,
  so their R-Z cross-sections are computed by casting radial rays through the
  TGeo shapes, and drawn as filled polygons (Rho-Z) and rings (R-Phi).
- The collections (`DelphesCollection7`) and their per-object entries
  (`DelphesCollectionItem7`) turn the checkboxes of the tree into the
  visibility of the drawn elements and of their projections. The entries are
  destroyed with `Destroy()` at each event: `RemoveElement()` reports the
  parent's id as removed, which breaks the web client.
- The web interface is the standard EVE7 page with a customized left panel
  (`DelphesEventPage7.inc`, set as the default page of the EVE window): before
  the views are created, it loads the libraries of the EVE7 UI5 component and
  patches its controllers. `Summary` shows the "Collections" scene and the
  "Detector" element only (the rest of the EVE world is not used) and restores the expanded branches after
  each rebuild; `Main` puts the tree in a vertical splitter and the "Table"
  view below it, leaving the main area and the right column to the graphical
  views. `Lego` draws its canvas anew at each update (`JSROOT.redraw`
  matches the primitives of a canvas by position, which drops objects when
  their number changes), and gets a "Back" button when maximized. The page
  also adds the "Dark" button: it switches the UI5 theme (`sap_fiori_3` or
  `sap_fiori_3_dark`) and calls `DelphesEventNavigator7::SetDarkMode`, which
  sets the black background of the GL viewers, redraws the calorimeter view
  in dark colours and sends the mode to the summary page. EVE7 calls
  `updateViewerAttributes` on the controllers of a changed viewer, which the
  Lego controller lacks: the error stopped the other updates, so the page
  skips such controllers. The screenshots are taken in the page: a GL view
  is rendered and its WebGL canvas read in the same task (the drawing buffer
  is not preserved), over its background colour; the Lego canvas is exported
  by JSROOT; the zip archive is written by a small store-only encoder. The
  sample name comes from the title of the navigator element. If the patch
  fails, the standard layout is shown.
- In the calorimeter view, everything below the legend is drawn inside the
  JSROOT frame, which handles the tooltips: the grid, the boxes and the
  tooltip cells are `TH2Poly` bins (grid and boxes with zero content and the
  `0` option, so that they have no tooltip), jets and MET are `TGraph`s.
  Primitives such as `TBox` are drawn above the frame and would catch the
  mouse events; the `notooltip` option disables the tooltips of the whole
  canvas. The page avoids
  `fetch()`, which fails with the `rootscheme://` URLs of the Qt6 browser.
- The detector list ("Detector" scene) is made of `DelphesToggle7` elements,
  whose checkboxes call the display: each volume (the nodes sharing a TGeo
  volume) controls its 3D shape and its 2D cross-sections.
- The particle list uses `REveDataCollection` and `REveTableProxyBuilder`,
  one collection per branch, pointing to the objects of the current entry. A
  selection deviator maps picked objects to (collection, row), and the rows
  back to the drawn objects and their projections.
- The summary page is an `RWebWindow` served by the same server, with its
  HTML embedded in the library (`DelphesSummaryPage7.inc`). It is updated
  from the main thread by a ROOT timer, and fills the sample with its own
  tree reader, in short slices so that the display stays responsive. The page
  draws the histograms with JSROOT and sets their style.
- `Delphes3DGeometry` (pure TGeo) is shared with `display/` and compiled into
  both libraries.
