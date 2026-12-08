// Runs Python (Pyodide) off the main thread so the page stays responsive.
importScripts("https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js");

// Cache-busting: GitHub Pages lets browsers cache files for ~10 minutes, which can mix old Python with new JS.
const V = self.location.search || "";
const FILES = ["__init__", "errors", "ratelaw", "model", "parser", "gillespie", "grid", "export", "plotting",
               "examples", "validation", "service"];
let service = null;

const ready = (async () => {
  const pyodide = await loadPyodide();
  await pyodide.loadPackage(["numpy", "matplotlib"]);
  try { await pyodide.loadPackage("seaborn"); } catch (e) { /* optional: only changes plot style */ }
  pyodide.FS.mkdirTree("/home/pyodide/app");
  for (const f of FILES) {
    const resp = await fetch(new URL(`../app/${f}.py${V}`, self.location), { cache: "no-cache" });
    if (!resp.ok) throw new Error(`Could not load app/${f}.py (HTTP ${resp.status})`);
    pyodide.FS.writeFile(`/home/pyodide/app/${f}.py`, await resp.text());
  }
  pyodide.runPython("import sys; sys.path.insert(0, '/home/pyodide')");
  service = pyodide.pyimport("app.service");
  postMessage({ type: "ready" });
})();

onmessage = async (e) => {
  const { id, fn, args } = e.data;
  try {
    await ready;
    let result;
    if (fn === "validation") {
      const ref = await fetch(new URL(`../reference/tellurium_reference.json${V}`, self.location), { cache: "no-cache" });
      result = service.run_validation(ref.ok ? await ref.text() : "");
    } else if (fn === "run_ensemble") {
      const [text, T, dt, N, seed, species, overlay, size, bare] = args;
      const progress = (done, total) => postMessage({ type: "progress", id, done, total });
      result = service.run_ensemble_json(text, T, dt, N, seed, species, overlay, progress, size, bare);
    } else {
      result = service[fn](...args);
    }
    postMessage({ type: "result", id, result });
  } catch (err) {
    postMessage({ type: "result", id, result: JSON.stringify({ ok: false, error: String(err) }) });
  }
};
