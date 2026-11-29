R"DELPHESPAGE(<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Delphes event display</title>
<!--jsroot_importmap-->
<style>
html { height: 100%; }
body { min-height: 100%; margin: 0; overflow: hidden; }
#EveDiv { position: absolute; left: 0; top: 0; bottom: 0; right: 0; padding: 1; }
/* the table cells of EVE7 (eve.css) are black or light gray in any theme */
html.delphesDark .eveTableCellFiltered { color: #fafafa; }
html.delphesDark .eveTableCellUnfiltered { color: #8c8c8c; }
</style>
</head>
<body>
<div id="EveDiv"></div>
</body>
<script type="module">
// The standard EVE7 page (ui5/eve7/index.html), with a customized left panel:
// - the tree only shows the "Collections" scene (the branches and their
//   objects) and the detector volumes ("Detector" scene) instead of the whole
//   EVE world, and keeps the expanded branches expanded when a new event is
//   loaded;
// - the "Table" view (particle list) is placed below the tree, which leaves
//   the main area and the right column to the graphical views;
// - the "Lego" view (calorimeter eta-phi map) is drawn anew at each update:
//   JSROOT.redraw matches the primitives of a canvas by position, which
//   drops objects when their number changes from one event to the next;
//   maximized, it gets a "Back" button like the other views;
// - a "Dark" toggle button in the toolbar switches the UI5 theme and asks the
//   display for dark views (DelphesEventNavigator7::SetDarkMode); the choice
//   is remembered by the browser. A failing viewer update (e.g. a controller
//   without updateViewerAttributes) no longer stops the other ones;
// - screenshots: the "Screenshot" button of the toolbar saves the open views
//   (3D, RPhi, RhoZ, Lego) as PNG files in a zip archive, and a camera button
//   saves a maximized view as a PNG file. The names contain the sample, the
//   event and the time;
// - Help > User Guide opens a guide of the display, Help > Contact points to
//   the Delphes support (GitHub issue tracker).

import { source_dir } from 'jsroot/core';
import { connectWebWindow } from 'jsroot/webwindow';
import { initEVE } from 'rootui5sys/eve7/eve.mjs';

// OpenUI5 1.118 replaced the core functions loading libraries and applying
// themes by modules (ROOT 6.32 has OpenUI5 1.98)
function ui5AtLeast(minor) {
  const [major, min] = (sap.ui.version || '1.0').split('.').map(Number);
  return major > 1 || min >= minor;
}

function findScene(elements, name) {
  for (const el of elements || []) {
    if (el.fName == name && el._typename && el._typename.indexOf('REveScene') >= 0) return el;
    const found = findScene(el.childs, name);
    if (found) return found;
  }
  return null;
}

function customizeTree(Summary) {
  const proto = Summary.prototype;

  const createModel = proto.createModel;
  proto.createModel = function() {
    const collections = findScene(this.mgr.childs, 'Collections');
    if (!collections) return createModel.call(this);
    // the detector volumes, next to the collections
    const detector = findScene(this.mgr.childs, 'Detector')?.childs?.[0];
    this.summaryElements = {};
    this.expandLevel = 1;
    return this.createSummaryModel([], detector ? [collections, detector] : [collections], '/');
  };

  const endChanges = proto.endChanges;
  proto.endChanges = function() {
    if (!this.rebuild) return endChanges.call(this);
    const tree = this.getView().byId('tree');
    const nameOf = item => {
      const ctx = item.getBindingContext('treeModel');
      return ctx ? ctx.getProperty('fName') : undefined;
    };
    const expanded = new Set();
    for (const item of tree.getItems())
      if (item.getExpanded && item.getExpanded() && item.getLevel() > 0) expanded.add(nameOf(item));
    endChanges.call(this);
    // expanding an item inserts its children: look again after each one
    for (let again = true; again && expanded.size;) {
      again = false;
      const items = tree.getItems();
      for (let k = 0; k < items.length; ++k) {
        const name = nameOf(items[k]);
        if (expanded.has(name) && !items[k].getExpanded()) {
          expanded.delete(name);
          tree.expand(k);
          again = true;
          break;
        }
      }
    }
  };
}

function customizeLayout(Main, Splitter, SplitterLayoutData) {
  const proto = Main.prototype;

  // left panel, before the first rendering: a vertical splitter holding the tree
  const onInit = proto.onInit;
  proto.onInit = function() {
    onInit.apply(this, arguments);
    const primary = this.primarySplitter;
    const summary = this.byId('Summary');
    const left = new Splitter({ orientation: 'Vertical', height: '100%' });
    left.setLayoutData(summary.getLayoutData().clone());
    primary.removeContentArea(summary);
    summary.setLayoutData(new SplitterLayoutData({ size: 'auto' }));
    left.addContentArea(summary);
    primary.insertContentArea(left, 0);
    this.leftSplitter = left;
  };

  // the table goes below the tree
  const makeEveViewController = proto.makeEveViewController;
  proto.makeEveViewController = function(elem) {
    if (elem.fName !== 'Table' || !elem.fRnrSelf || !this.leftSplitter) return makeEveViewController.call(this, elem);
    // create the view without placing it in the main area
    elem.fRnrSelf = false;
    try { makeEveViewController.call(this, elem); } finally { elem.fRnrSelf = true; }
    const view = elem.ca;
    if (!view) return;
    // its swap and close buttons only work in the main area
    const content = view.byId('tbar').getContent();
    for (let k = 2; k < content.length; ++k) content[k].setVisible(false);
    this.leftSplitter.getContentAreas()[0].setLayoutData(new SplitterLayoutData({ size: '45%' }));
    view.setLayoutData(new SplitterLayoutData({ size: 'auto' }));
    this.leftSplitter.addContentArea(view);
  };
}

function customizeLego(Lego) {
  const proto = Lego.prototype;
  const drawFresh = function() {
    if (!this.controllerIsMapped() || !this.canvas_json) return;
    const dom = this.byId('legoPlotPlace')?.getDomRef();
    if (!dom) return;
    EVE.JSR.cleanup(dom);
    this.jst_ptr = 1;
    EVE.JSR.draw(dom, this.canvas_json).then(painter => { this.canv_painter = painter?.getCanvPainter?.(); });
  };
  proto.drawHist = drawFresh;
  // the Lego view of older EVE7 versions (ROOT 6.32) has placeholder contents
  const setupManagerAndViewType = proto.setupManagerAndViewType;
  proto.setupManagerAndViewType = function() {
    setupManagerAndViewType.apply(this, arguments);
    this.byId('titleLabel')?.setText('Lego');
    this.byId('legoX')?.setVisible(false);
    this.byId('legoPanel')?.getHeaderToolbar()?.setVisible(false);
  };
  // maximized: replace the buttons by "Back", as for the other views
  const onViewObjectMatched = proto.onViewObjectMatched;
  proto.onViewObjectMatched = function() {
    onViewObjectMatched.apply(this, arguments);
    this.mgr?.controllers?.[0]?.setToolbarExpandedAction?.(this);
  };
  proto.endChanges = function() {
    if (!this.controllerIsMapped()) return;
    this.canvas_json = EVE.JSR.parse(atob(this.eve_lego.fTitle));
    drawFresh.call(this);
  };
}

function customizeTheme(Main, ToggleButton) {
  const key = 'delphes-display7-dark';
  const stored = () => {
    try {
      const value = localStorage.getItem(key);
      return value === null ? null : value === '1';
    } catch (e) { return null; }
  };
  const store = dark => { try { localStorage.setItem(key, dark ? '1' : '0'); } catch (e) {} };
  // the dark UI5 theme is not in all OpenUI5 versions of ROOT (e.g. the one
  // bundled with 6.32): then dark mode only applies to the views; the probe loads the theme
  // stylesheet without applying it (media "not all")
  let darkTheme = null;
  const hasDarkTheme = () => darkTheme ??= new Promise(resolve => {
    const link = document.createElement('link');
    link.rel = 'stylesheet';
    link.media = 'not all';
    link.href = sap.ui.require.toUrl('sap/ui/core/themes/sap_fiori_3_dark/library.css');
    link.onload = () => { link.remove(); resolve(true); };
    link.onerror = () => { link.remove(); resolve(false); };
    document.head.appendChild(link);
  });
  const applyTheme = dark => hasDarkTheme().then(available => {
    const on = dark && available;
    const theme = on ? 'sap_fiori_3_dark' : 'sap_fiori_3';
    document.documentElement.classList.toggle('delphesDark', on);
    if (ui5AtLeast(118)) sap.ui.require(['sap/ui/core/Theming'], Theming => Theming.setTheme(theme));
    else sap.ui.getCore().applyTheme(theme);
  });

  const proto = Main.prototype;
  const onEveManagerInit = proto.onEveManagerInit;
  proto.onEveManagerInit = function() {
    onEveManagerInit.apply(this, arguments);
    if (this.delphesDarkButton) return;
    const nav = (this.mgr.commands || []).find(c => c.elementclass === 'DelphesEventNavigator7');
    if (!nav) return;
    // state of the server (a new page) or the choice of the user (a new session)
    const server = this.mgr.FindViewers().some(v => v.BlackBg);
    const dark = stored() ?? server;
    const setDark = (on, toServer) => {
      applyTheme(on);
      store(on);
      button.setPressed(on);
      if (toServer) this.mgr.SendMIR(`SetDarkMode(${on})`, nav.elementid, nav.elementclass);
    };
    const button = new ToggleButton({
      icon: 'sap-icon://palette', text: 'Dark', tooltip: 'Dark mode', type: 'Transparent', pressed: dark,
      press: event => setDark(event.getSource().getPressed(), true)
    });
    this.byId('otb1').insertContentRight(button, 0);
    this.delphesDarkButton = button;
    setDark(dark, dark !== server);
  };
}

function customizeManager(EveManager) {
  const proto = EveManager.prototype;
  const update = proto.UT_EveViewerUpdate;
  proto.UT_EveViewerUpdate = function(el) {
    if (el.hasOwnProperty('pendInstance') || !el.changeBit) return update.call(this, el);
    for (const ctrl of this.controllers) {
      if (ctrl.eveViewerId === undefined || ctrl.eveViewerId != el.fElementId || typeof ctrl.updateViewerAttributes !== 'function')
        continue;
      try {
        ctrl.updateViewerAttributes();
      } catch (err) {
        console.error('Delphes: update of viewer', el.fName, 'failed:', err);
      }
    }
  };
}

// --- screenshots ---

const viewKinds = { 'Default Viewer': '3D', 'RPhi View': 'RPhi', 'RhoZ View': 'RhoZ', 'Lego': 'Lego' };

// "<sample>_event<n>_<yyyymmdd-hhmmss>", from the navigator element
function screenshotBase(mgr) {
  const nav = (mgr.commands || []).find(c => c.elementclass === 'DelphesEventNavigator7'),
        el = nav ? mgr.GetElement(nav.elementid) : null,
        sample = (el?.fTitle || 'delphes').replace(/[^A-Za-z0-9._-]+/g, '_'),
        event = /Event (\d+)/.exec(el?.fName || '')?.[1] ?? 'unknown',
        d = new Date(), p = n => String(n).padStart(2, '0'),
        time = `${d.getFullYear()}${p(d.getMonth() + 1)}${p(d.getDate())}-${p(d.getHours())}${p(d.getMinutes())}${p(d.getSeconds())}`;
  return `${sample}_event${event}_${time}`;
}

function base64ToBytes(b64) {
  const bin = atob(b64), bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; ++i) bytes[i] = bin.charCodeAt(i);
  return bytes;
}

// PNG image of a view (GL or Lego controller), as bytes, or null
async function captureView(ctrl) {
  const gl = ctrl?.viewer;
  if (gl?.canvas?.canvasDOM && gl.renderer) {
    // a WebGL canvas can only be read right after rendering, in the same task;
    // its background is transparent: draw it over the background colour
    gl.render();
    const src = gl.canvas.canvasDOM, out = document.createElement('canvas');
    out.width = src.width;
    out.height = src.height;
    const ctx = out.getContext('2d');
    ctx.fillStyle = '#' + (gl.bgCol?.getHexString?.() ?? 'ffffff');
    ctx.fillRect(0, 0, out.width, out.height);
    ctx.drawImage(src, 0, 0);
    return base64ToBytes(out.toDataURL('image/png').split(',')[1]);
  }
  if (ctrl?.canv_painter) {
    const url = await ctrl.canv_painter.produceImage(true, 'png');
    return url ? base64ToBytes(url.split(',')[1]) : null;
  }
  return null;
}

// zip archive (stored, PNG files are already compressed)
const crcTable = (() => {
  const t = new Uint32Array(256);
  for (let n = 0; n < 256; ++n) {
    let c = n;
    for (let k = 0; k < 8; ++k) c = (c & 1) ? 0xEDB88320 ^ (c >>> 1) : c >>> 1;
    t[n] = c >>> 0;
  }
  return t;
})();
function crc32(bytes) {
  let c = 0xFFFFFFFF;
  for (let i = 0; i < bytes.length; ++i) c = crcTable[(c ^ bytes[i]) & 0xFF] ^ (c >>> 8);
  return (c ^ 0xFFFFFFFF) >>> 0;
}
function makeZip(files) {
  const d = new Date(),
        time = (d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1),
        date = ((d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate(),
        parts = [], central = [];
  let offset = 0;
  const header = (size, fill) => { const b = new Uint8Array(size); fill(new DataView(b.buffer)); return b; };
  for (const f of files) {
    const name = new TextEncoder().encode(f.name), crc = crc32(f.data), size = f.data.length;
    parts.push(header(30, v => {
      v.setUint32(0, 0x04034b50, true); v.setUint16(4, 20, true); v.setUint16(10, time, true); v.setUint16(12, date, true);
      v.setUint32(14, crc, true); v.setUint32(18, size, true); v.setUint32(22, size, true); v.setUint16(26, name.length, true);
    }), name, f.data);
    central.push(header(46, v => {
      v.setUint32(0, 0x02014b50, true); v.setUint16(4, 20, true); v.setUint16(6, 20, true); v.setUint16(12, time, true);
      v.setUint16(14, date, true); v.setUint32(16, crc, true); v.setUint32(20, size, true); v.setUint32(24, size, true);
      v.setUint16(28, name.length, true); v.setUint32(42, offset, true);
    }), name);
    offset += 30 + name.length + size;
  }
  const centralSize = central.reduce((n, b) => n + b.length, 0);
  const end = header(22, v => {
    v.setUint32(0, 0x06054b50, true); v.setUint16(8, files.length, true); v.setUint16(10, files.length, true);
    v.setUint32(12, centralSize, true); v.setUint32(16, offset, true);
  });
  return new Blob([...parts, ...central, end], { type: 'application/zip' });
}

function download(blob, name) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = name;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 2000);
}

function customizeScreenshots(Main, Button) {
  const proto = Main.prototype;

  // main window: all open views in a zip archive
  const onEveManagerInit = proto.onEveManagerInit;
  proto.onEveManagerInit = function() {
    onEveManagerInit.apply(this, arguments);
    if (this.delphesScreenshotButton || !(this.mgr.commands || []).length) return;
    const button = new Button({
      icon: 'sap-icon://camera', text: 'Screenshot', tooltip: 'Save the views as PNG files (zip archive)', type: 'Transparent',
      press: async () => {
        const base = screenshotBase(this.mgr), files = [];
        for (const viewer of this.mgr.FindViewers()) {
          const kind = viewKinds[viewer.fName];
          if (!kind || !viewer.ca || !viewer.subscribed || viewer.ca.bIsDestroyed) continue;
          try {
            const data = await captureView(viewer.ca.getController());
            if (data) files.push({ name: `${base}_${kind}.png`, data });
          } catch (err) {
            console.error('Delphes: screenshot of', viewer.fName, 'failed:', err);
          }
        }
        if (files.length) download(makeZip(files), `${base}.zip`);
      }
    });
    this.byId('otb1').insertContentRight(button, 0);
    this.delphesScreenshotButton = button;
  };

  // maximized view: that view as a PNG file
  const setToolbarExpandedAction = proto.setToolbarExpandedAction;
  proto.setToolbarExpandedAction = function(va) {
    setToolbarExpandedAction.apply(this, arguments);
    const kind = viewKinds[this.mgr.GetElement(va.eveViewerId)?.fName];
    if (!kind) return;
    va.byId('tbar').insertContent(new Button({
      icon: 'sap-icon://camera', tooltip: 'Save this view as a PNG file', type: 'Transparent',
      press: async () => {
        const data = await captureView(va);
        if (data) download(new Blob([data], { type: 'image/png' }), `${screenshotBase(this.mgr)}_${kind}.png`);
      }
    }), 1);
  };
}

// --- help menu ---

const kIssues = 'https://github.com/delphes/delphes/issues';

// the user guide (keep in sync with display7/README.md)
const kGuide = `
<h3>Delphes event display</h3>
<p>The display shows the events of a Delphes output file in the detector described by the card:
a 3D view in the centre, the R-Phi and Rho-Z projections and the calorimeter view on the right,
the collections and the particle list on the left.</p>

<h4>Navigating</h4>
<ul>
<li><strong>Previous event</strong>, <strong>Next event</strong>, <strong>First event</strong>, <strong>Last event</strong>: move through the file.</li>
<li><strong>Summary</strong>: opens the summary page (see below).</li>
<li><strong>Quit</strong>: stops ROOT.</li>
<li>From the ROOT prompt: <code>delphesDisplay7-&gt;GotoEvent(42);</code></li>
</ul>

<h4>Views</h4>
<ul>
<li>Each view has three buttons: show it alone in the window (<strong>Back</strong> returns to all views),
swap it with the main view, and close it. A closed view is reopened from the <strong>Views</strong> menu.</li>
<li>Mouse: drag with the left button to rotate the 3D view (with Shift: faster, with Ctrl: slower);
drag with the right button to pan; scroll or drag with the middle button to zoom; double-click to reset the camera.</li>
<li>Click an object to select it (its row is selected in the particle list); hover over it to highlight it and
see its properties. A right click without moving opens a menu.</li>
<li>Keys <code>t</code>, <code>e</code> and <code>r</code>: thicker, thinner and original lines.</li>
</ul>

<h4>Calorimeter view</h4>
<ul>
<li>A map in pseudorapidity and azimuth, on the grid of the calorimeter cells. Each cell has a red (ECAL) and a
blue (HCAL) box whose area is proportional to the energy, on a common scale: a large deposit can cover several cells.</li>
<li>Circles of the jet radius R around the jets, and a dashed line at the azimuth of the missing transverse energy.</li>
<li>Hover over a cell to see its ECAL and HCAL energies, or over a circle or the line to see the object.</li>
</ul>

<h4>Showing and hiding</h4>
<ul>
<li><strong>Collections</strong>: one checkbox per branch, to show or hide it in all views. The generated particles,
jets and missing energy are hidden at first.</li>
<li>Expand a branch to list its objects, each with its own checkbox; hover over an entry to highlight the object.
The pen button opens an editor, e.g. to change colours.</li>
<li><strong>Detector</strong>: one checkbox per detector volume, and one for the whole detector.</li>
</ul>

<h4>Particle list</h4>
<ul>
<li>Below the collections: choose the branch in the drop-down list. Selecting a row highlights the object in the
views, and selecting an object in a view selects its row.</li>
<li><strong>Edit Collection Columns</strong> adds columns from C++ expressions on the object <code>i</code>,
e.g. <code>i.BTag</code> for a jet.</li>
</ul>

<h4>Summary page</h4>
<ul>
<li>Choose a collection to see its multiplicity, transverse momentum, pseudorapidity and azimuth. The points
show the current event, on the right axis.</li>
<li><strong>Fill from sample</strong> reads the whole file and adds the distributions of all, leading and
subleading objects per event.</li>
<li>The arrow keys move to the previous and next events.</li>
</ul>

<h4>Dark mode and screenshots</h4>
<ul>
<li><strong>Dark</strong>: dark theme and backgrounds; the browser remembers the choice.</li>
<li><strong>Screenshot</strong>: saves the open views as PNG files in a zip archive. A view shown alone has a camera
button to save it as a PNG file. The names contain the sample, the event and the time; the files go to the
download folder of the browser.</li>
</ul>

<h4>About</h4>
<p>Delphes: <a href="https://delphes.github.io" target="_blank">https://delphes.github.io</a>.
Support: <strong>Help &gt; Contact</strong>. If you use Delphes, please cite JHEP 02 (2014) 057
(arXiv:1307.6346).</p>
`;

function customizeHelp(Main, Dialog, FormattedText, Button) {
  const proto = Main.prototype;
  // User Guide: the guide above (the EVE7 default opens a generic EVE page)
  proto.showUserURL = function() {
    const dialog = new Dialog({
      title: 'User guide', contentWidth: '44rem', contentHeight: '75%', resizable: true, draggable: true,
      content: new FormattedText({ htmlText: kGuide }).addStyleClass('sapUiSmallMargin'),
      endButton: new Button({ text: 'Close', press: () => dialog.close() }),
      afterClose: () => dialog.destroy()
    });
    dialog.open();
  };

  // Contact: the support of Delphes goes through its GitHub issue tracker
  proto.showHelp = function() {
    const dialog = new Dialog({
      title: 'Delphes support', contentWidth: '32rem',
      content: new FormattedText({

        htmlText: '<p>Questions, bug reports and suggestions about Delphes, including this event display, ' +
          'go to the Delphes issue tracker on GitHub, followed by the Delphes core team ' +
          '(CP3, Universit&eacute; catholique de Louvain):</p>' +
          `<p><a href="${kIssues}" target="_blank">${kIssues}</a></p>` +
          '<p>Please mention the versions of Delphes and ROOT, the detector card and, if possible, ' +
          'how to reproduce the problem.</p>'
      }).addStyleClass('sapUiSmallMargin'),
      beginButton: new Button({ text: 'Open the issue tracker', type: 'Emphasized',
                                press: () => { window.open(kIssues, '_blank'); dialog.close(); } }),
      endButton: new Button({ text: 'Close', press: () => dialog.close() }),
      afterClose: () => dialog.destroy()
    });
    dialog.open();
  };
}

// (initEVE takes the JSROOT directory up to ROOT 6.34, and ignores it later)
initEVE(source_dir).then(() => connectWebWindow({
  ui5: true,
  openui5libs: 'sap.ui.core'
})).then(handle => {
  const urlParams = new URLSearchParams(window.location.search);
  const single = urlParams.get('Single');
  const manifest = (single && single.length >= 0) ? 'rootui5sys/eve7/manifest-mini.json' : true;

  // load the libraries of the EVE7 component, then its controllers
  // (to customize it before the component creates its views)
  const require = modules => new Promise((resolve, reject) => sap.ui.require(modules, (...m) => resolve(m), reject));
  // (no fetch(): it fails with the rootscheme:// URLs of the Qt6 browser)
  const loadLibrary = name => ui5AtLeast(118) ? require(['sap/ui/core/Lib']).then(([Lib]) => Lib.load({ name }))
                                               : sap.ui.getCore().loadLibrary(name, { async: true });
  require(['sap/ui/core/Manifest']).then(([Manifest]) =>
    Manifest.load({ manifestUrl: sap.ui.require.toUrl('rootui5/eve7/manifest.json'), async: true }).then(m =>
      Promise.all(Object.keys(m.getEntry('/sap.ui5/dependencies/libs')).map(loadLibrary))))
  .then(() => require(['rootui5/eve7/controller/Summary.controller', 'rootui5/eve7/controller/Main.controller',
                       'rootui5/eve7/controller/Lego.controller',
                       'rootui5/eve7/lib/EveManager',
                       'sap/ui/layout/Splitter', 'sap/ui/layout/SplitterLayoutData', 'sap/m/ToggleButton', 'sap/m/Button',
                       'sap/m/Dialog', 'sap/m/FormattedText']))
  .then(([Summary, Main, Lego, EveManager, Splitter, SplitterLayoutData, ToggleButton, Button, Dialog, FormattedText]) => {
    customizeManager(EveManager);
    customizeTree(Summary);
    customizeLayout(Main, Splitter, SplitterLayoutData);
    customizeLego(Lego);
    customizeTheme(Main, ToggleButton);
    customizeScreenshots(Main, Button);
    customizeHelp(Main, Dialog, FormattedText, Button);
  })
  .catch(err => console.error('Delphes: web interface not customized:', err))
  .then(() => require(['sap/ui/core/ComponentContainer']))
  .then(([ComponentContainer]) => {
    new ComponentContainer({
      name: 'rootui5.eve7',
      manifest: manifest,
      async: true,
      settings: { componentData: { conn_handle: handle, sgv_undock: single } },
      height: '100%'
    }).placeAt('EveDiv');
  });
});
</script>
</html>
)DELPHESPAGE"
