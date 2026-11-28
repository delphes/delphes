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
//   without updateViewerAttributes) no longer stops the other ones.

import { connectWebWindow } from 'jsroot/webwindow';
import { initEVE } from 'rootui5sys/eve7/eve.mjs';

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
  const applyTheme = dark => {
    const theme = dark ? 'sap_fiori_3_dark' : 'sap_fiori_3';
    sap.ui.require(['sap/ui/core/Theming'], Theming => Theming.setTheme(theme), () => sap.ui.getCore().applyTheme(theme));
  };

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

initEVE().then(() => connectWebWindow({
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
  require(['sap/ui/core/Lib', 'sap/ui/core/Manifest']).then(([Lib, Manifest]) =>
    Manifest.load({ manifestUrl: sap.ui.require.toUrl('rootui5/eve7/manifest.json'), async: true }).then(m =>
      Promise.all(Object.keys(m.getEntry('/sap.ui5/dependencies/libs')).map(name => Lib.load({ name })))))
  .then(() => require(['rootui5/eve7/controller/Summary.controller', 'rootui5/eve7/controller/Main.controller',
                       'rootui5/eve7/controller/Lego.controller',
                       'rootui5/eve7/lib/EveManager',
                       'sap/ui/layout/Splitter', 'sap/ui/layout/SplitterLayoutData', 'sap/m/ToggleButton']))
  .then(([Summary, Main, Lego, EveManager, Splitter, SplitterLayoutData, ToggleButton]) => {
    customizeManager(EveManager);
    customizeTree(Summary);
    customizeLayout(Main, Splitter, SplitterLayoutData);
    customizeLego(Lego);
    customizeTheme(Main, ToggleButton);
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
