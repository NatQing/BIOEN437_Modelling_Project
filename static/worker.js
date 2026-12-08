// Runs Python (Pyodide) off the main thread so the page stays responsive.
importScripts("https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js");

// Cache-busting: GitHub Pages lets browsers cache files for ~10 minutes, which can mix old Python with new JS.
const V = self.location.search || "";
const FILES = ["__init__", "errors", "ratelaw", "model", "parser", "gillespie", "grid", "export", "plotting",
               "examples", "validation", "session", "service"];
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

// Pause / stop: a job runs in short slices (service.advance_job) and yields to this event loop between
// slices, so control messages from the page are seen within about a tenth of a second.
let ctl = { paused: false, stop: false, wake: null };
function wake() { if (ctl.wake) { const w = ctl.wake; ctl.wake = null; w(); } }

async function runJob(id, args) {
  const [kind, text, T, dt, N, seed, bare, species, overlay, size] = args;
  ctl = { paused: false, stop: false, wake: null };
  const start = JSON.parse(service.start_job(kind, text, T, dt, N, seed, bare));
  if (!start.ok) return postMessage({ type: "result", id, result: JSON.stringify(start) });
  let finished = start.done;
  while (!finished && !ctl.stop) {
    if (ctl.paused) {
      postMessage({ type: "preview", id, result: service.render(kind, T, dt, N, species, overlay, size) });
      await new Promise((r) => { ctl.wake = r; });
      continue;
    }
    const p = JSON.parse(service.advance_job(0.1));
    if (!p.ok) return postMessage({ type: "result", id, result: JSON.stringify(p) });
    postMessage({ type: "progress", id, ...p });
    finished = p.done;
    await new Promise((r) => setTimeout(r, 0));
  }
  const out = JSON.parse(service.render(kind, T, dt, N, species, overlay, size));
  postMessage({ type: "result", id, result: JSON.stringify({
    ...out, reused: start.reused, cached_runs: start.cached_runs, stopped: ctl.stop && !finished }) });
}

onmessage = async (e) => {
  const { id, fn, args, control } = e.data;
  if (control) {
    if (control === "pause") ctl.paused = true;
    else if (control === "resume") { ctl.paused = false; wake(); }
    else if (control === "stop") { ctl.stop = true; ctl.paused = false; wake(); }
    return;
  }
  try {
    await ready;
    if (fn === "run_job") return await runJob(id, args);
    let result;
    if (fn === "validation") {
      const ref = await fetch(new URL(`../reference/tellurium_reference.json${V}`, self.location), { cache: "no-cache" });
      result = service.run_validation(ref.ok ? await ref.text() : "");
    } else {
      result = service[fn](...args);
    }
    postMessage({ type: "result", id, result });
  } catch (err) {
    postMessage({ type: "result", id, result: JSON.stringify({ ok: false, error: String(err) }) });
  }
};
