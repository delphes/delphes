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
// The standard EVE7 page (ui5/eve7/index.html), with a customized tree panel
// on the left: it only shows the "Collections" scene (the branches and their
// objects) instead of the whole EVE world, and keeps the expanded branches
// expanded when a new event is loaded.

import { connectWebWindow } from 'jsroot/webwindow';
import { initEVE } from 'rootui5sys/eve7/eve.mjs';

function findCollections(elements) {
  for (const el of elements || []) {
    if (el.fName == 'Collections' && el._typename && el._typename.indexOf('REveScene') >= 0) return el;
    const found = findCollections(el.childs);
    if (found) return found;
  }
  return null;
}

function customizeTree(Summary) {
  const proto = Summary.prototype;

  const createModel = proto.createModel;
  proto.createModel = function() {
    const scene = findCollections(this.mgr.childs);
    if (!scene) return createModel.call(this);
    this.summaryElements = {};
    this.expandLevel = 1;
    return this.createSummaryModel([], [scene], '/');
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

initEVE().then(() => connectWebWindow({
  ui5: true,
  openui5libs: 'sap.ui.core'
})).then(handle => {
  const urlParams = new URLSearchParams(window.location.search);
  const single = urlParams.get('Single');
  const manifest = (single && single.length >= 0) ? 'rootui5sys/eve7/manifest-mini.json' : true;

  // load the libraries of the EVE7 component, then its tree controller
  // (to customize it before the component creates its views)
  const require = modules => new Promise((resolve, reject) => sap.ui.require(modules, (...m) => resolve(m), reject));
  // (no fetch(): it fails with the rootscheme:// URLs of the Qt6 browser)
  require(['sap/ui/core/Lib', 'sap/ui/core/Manifest']).then(([Lib, Manifest]) =>
    Manifest.load({ manifestUrl: sap.ui.require.toUrl('rootui5/eve7/manifest.json'), async: true }).then(m =>
      Promise.all(Object.keys(m.getEntry('/sap.ui5/dependencies/libs')).map(name => Lib.load({ name })))))
  .then(() => require(['rootui5/eve7/controller/Summary.controller']))
  .then(([Summary]) => customizeTree(Summary))
  .catch(err => console.error('Delphes: tree panel not customized:', err))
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
