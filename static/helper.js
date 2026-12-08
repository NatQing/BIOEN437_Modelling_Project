// A helper thread: a second Python (Pyodide) engine that advances batches of runs for the main worker.
// It keeps no results; it receives run states and returns the new states with the events it produced.
importScripts("https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js");

const V = self.location.search || "";
const FILES = ["__init__", "errors", "ratelaw", "model", "parser", "gillespie", "batch"];
let batch = null, py = null;

const ready = (async () => {
  py = await loadPyodide();
  await py.loadPackage("numpy");
  py.FS.mkdirTree("/home/pyodide/app");
  for (const f of FILES) {
    const resp = await fetch(new URL(`../app/${f}.py${V}`, self.location), { cache: "no-cache" });
    if (!resp.ok) throw new Error(`Could not load app/${f}.py (HTTP ${resp.status})`);
    py.FS.writeFile(`/home/pyodide/app/${f}.py`, await resp.text());
  }
  py.runPython("import sys; sys.path.insert(0, '/home/pyodide')");
  batch = py.pyimport("app.batch");
  postMessage({ type: "ready" });
})();

onmessage = async (e) => {
  const m = e.data;
  try {
    await ready;
    if (m.cmd === "model") {
      batch.set_model(m.text, m.bare);
    } else if (m.cmd === "batch") {
      const t0 = performance.now();
      const res = batch.run_batch(m.tasks, m.t_end, m.seconds);
      const [meta, blob] = res.toJs();
      res.destroy();
      const heap = py._module.HEAPU8.byteLength;
      postMessage({ type: "batch", meta, blob, busy: performance.now() - t0, heap }, [blob.buffer]);
    }
  } catch (err) {
    postMessage({ type: "batch", error: String(err), meta: "[]", blob: new Uint8Array(0), busy: 0 });
  }
};
