// Runs Python (Pyodide) off the main thread so the page stays responsive.
importScripts("https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js");

// Cache-busting: GitHub Pages lets browsers cache files for ~10 minutes, which can mix old Python with new JS.
const V = self.location.search || "";
const FILES = ["__init__", "errors", "ratelaw", "model", "parser", "gillespie", "grid", "export", "plotting",
               "examples", "validation", "session", "service"];
let service = null;
let py = null;

// Load monitor: the share of wall-clock time this worker spends running Python (one CPU core at most).
let busyMs = 0, lastTick = performance.now();
function timed(f) { const t = performance.now(); try { return f(); } finally { busyMs += performance.now() - t; } }

const ready = (async () => {
  const pyodide = await loadPyodide();
  py = pyodide;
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

// ---------- helper threads ----------
// Extra Python engines (static/helper.js, Web Workers started by this worker). The runs of an ensemble are
// independent, so helpers take batches of runs, advance them and send back the new state and events. This
// worker stores everything and also computes, so the results are the same for any number of threads.
const BATCH_SECONDS = 0.25;
let pool = [];                 // {w, ready, idle, model, k, heap}
let helperBusyMs = 0;
let jobHelpers = null;         // per-job state, see runJob
let poolTimer = null;

function setPool(n) {
  while (pool.length > n) pool.pop().w.terminate();
  while (pool.length < n) {
    const h = { w: new Worker(new URL(`helper.js${V}`, self.location)), ready: false, idle: false, model: null, k: 2, heap: 0 };
    h.w.onmessage = (e) => onHelper(h, e.data);
    h.w.onerror = () => { pool = pool.filter((x) => x !== h); };
    pool.push(h);
  }
}
function scheduleRelease() {   // free the helpers' memory after two idle minutes
  clearTimeout(poolTimer);
  poolTimer = setTimeout(() => { if (!jobHelpers) setPool(0); }, 120000);
}

function onHelper(h, m) {
  if (m.type === "ready") { h.ready = true; h.idle = true; if (jobHelpers) dispatch(h); return; }
  const job = jobHelpers;
  h.idle = true;
  helperBusyMs += m.busy || 0;
  if (m.heap) h.heap = m.heap;
  if (!job) return;
  job.inflight--;
  if (m.error) job.error = job.error || m.error;
  else {
    const out = JSON.parse(timed(() => service.apply_helper(m.meta, m.blob)));
    if (!out.ok) job.error = job.error || out.error;
    const meta = JSON.parse(m.meta);
    const finished = meta.filter((r) => r.state && (r.state.t_done === null || r.state.t_done >= job.tEnd)).length;
    const secs = (performance.now() - h.sent) / 1000;
    h.k = Math.max(1, Math.min(400, Math.ceil(BATCH_SECONDS * 0.8 / Math.max(1e-4, secs / Math.max(1, finished)))));
    if (finished === 0) h.k = 1;
  }
  if (job.wake) { const w = job.wake; job.wake = null; w(); }
  dispatch(h);
}

function dispatch(h) {
  const job = jobHelpers;
  if (!job || !job.on || ctl.paused || ctl.stop || job.error || !h.ready || !h.idle) return;
  if (h.model !== job.modelKey) { h.w.postMessage({ cmd: "model", text: job.text, bare: job.bare }); h.model = job.modelKey; }
  const tasks = timed(() => service.take_tasks(h.k));
  if (tasks === "[]") return;
  h.idle = false; h.sent = performance.now(); job.inflight++;
  h.w.postMessage({ cmd: "batch", tasks, t_end: job.tEnd, seconds: BATCH_SECONDS });
}

async function drain(job) {
  while (job.inflight > 0) await new Promise((r) => { job.wake = r; });
}

async function runJob(id, args) {
  const [kind, text, T, dt, N, seed, bare, species, overlay, size, threads, view] = args;
  ctl = { paused: false, stop: false, wake: null };
  const start = JSON.parse(timed(() => service.start_job(kind, text, T, dt, N, seed, bare)));
  if (!start.ok) return postMessage({ type: "result", id, result: JSON.stringify(start) });
  const job = { on: false, inflight: 0, wake: null, error: null, tEnd: start.t_end, text, bare, modelKey: `${seed}|${bare}|${text}` };
  const useHelpers = kind === "ensemble" && Number(threads) > 1 && start.n > 1;
  jobHelpers = job;
  const t0 = performance.now();
  let finished = start.done, failure = null;
  try {
    while (!finished && !ctl.stop && !job.error) {
      if (ctl.paused) {
        await drain(job);
        postMessage({ type: "preview", id, result: timed(() => service.render(kind, T, dt, N, species, overlay, size, view)) });
        await new Promise((r) => { ctl.wake = r; });
        pool.forEach(dispatch);
        continue;
      }
      if (useHelpers && !job.on && performance.now() - t0 > 400) {   // long job: bring the helpers in
        setPool(Number(threads) - 1);
        job.on = true;
        pool.forEach(dispatch);
      }
      const p = JSON.parse(timed(() => service.advance_job(job.on ? 0.03 : 0.1)));
      if (!p.ok) { failure = p.error; break; }
      postMessage({ type: "progress", id, ...p });
      finished = p.done;
      await new Promise((r) => setTimeout(r, p.done ? 0 : 1));
    }
    await drain(job);        // helpers always finish their batch (a fraction of a second) before we look at results
  } finally {
    jobHelpers = null;
    if (pool.length) scheduleRelease();
  }
  failure = failure || job.error;
  if (failure) return postMessage({ type: "result", id, result: JSON.stringify({ ok: false, error: failure }) });
  finished = finished || JSON.parse(timed(() => service.job_done()));
  const out = JSON.parse(timed(() => service.render(kind, T, dt, N, species, overlay, size, view)));
  postMessage({ type: "result", id, result: JSON.stringify({
    ...out, reused: start.reused, cached_runs: start.cached_runs, stopped: ctl.stop && !finished,
    threads: job.on ? pool.length + 1 : 1 }) });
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
      const refText = ref.ok ? await ref.text() : "";
      result = timed(() => service.run_validation(refText));
    } else {
      result = timed(() => service[fn](...args));
    }
    postMessage({ type: "result", id, result });
  } catch (err) {
    postMessage({ type: "result", id, result: JSON.stringify({ ok: false, error: String(err) }) });
  }
};

// Report load and memory to the page twice a second.
setInterval(() => {
  const now = performance.now();
  const cpu = (busyMs + helperBusyMs) / Math.max(1, now - lastTick);   // cores in use (1 = one full core)
  busyMs = 0; helperBusyMs = 0; lastTick = now;
  let heap = null, stored = null;
  try { heap = py ? py._module.HEAPU8.byteLength : null; } catch (e) { /* not available */ }
  try { stored = service ? JSON.parse(service.memory_stats()) : null; } catch (e) { /* not ready */ }
  const helpers = pool.filter((h) => h.ready);
  if (heap !== null) heap += helpers.reduce((sum, h) => sum + h.heap, 0);
  postMessage({ type: "stats", cpu, heap, stored, threads: 1 + helpers.length });
}, 500);
