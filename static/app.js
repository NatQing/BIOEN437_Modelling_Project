const $ = (id) => document.getElementById(id);
const VERSION = "20261209b";   // bump when files change so browsers do not mix old and new files
const worker = new Worker(`static/worker.js?v=${VERSION}`);
let nextId = 1;
const pending = new Map();       // call id -> { resolve, onProgress, onPreview }
let lastCsv = null, lastCsvName = "results.csv";
let busy = false, pythonReady = false;
let hasResult = false;           // Python holds stored runs we can re-plot without simulating
let stale = false;               // the model text changed since those runs were made
let lastKind = "ensemble";

// ---------- talking to the Python worker ----------
function showStats(m) {
  const pct = Math.round(100 * m.cpu);                       // 100% = one full core
  $("stat-cpu").querySelector("b").textContent = `${pct}%`;
  const bar = $("stat-cpu").querySelector("i");
  bar.style.width = `${Math.min(100, 100 * m.cpu / Math.max(1, Math.min(CORES, m.threads || 1)))}%`;
  const mb = (bytes) => (bytes / 1048576).toFixed(bytes < 10485760 ? 1 : 0);
  const cores = navigator.hardwareConcurrency;
  $("stat-cpu").title = "Simulation load: time spent computing, summed over the simulation threads (100% = one CPU core)." +
    (cores ? ` This device has ${cores} logical cores; ${m.threads || 1} simulation thread${(m.threads || 1) > 1 ? "s are" : " is"} running.` : "");
  if (m.heap) {
    $("stat-ram").querySelector("b").textContent = `${mb(m.heap)} MB`;
    const parts = [`Python engine (WebAssembly) memory: ${mb(m.heap)} MB. It grows with use and is not returned until the page is closed.`];
    if (m.stored && m.stored.stored_events) parts.push(`Stored runs: ${mb(m.stored.stored_bytes)} MB (${m.stored.stored_events.toLocaleString()} events).`);
    if (performance.memory) parts.push(`Page JavaScript heap: ${mb(performance.memory.usedJSHeapSize)} MB.`);
    if (navigator.deviceMemory) parts.push(`Device memory: about ${navigator.deviceMemory} GB.`);
    $("stat-ram").title = parts.join(" ");
  }
}

worker.onmessage = (e) => {
  const m = e.data;
  if (m.type === "stats") return showStats(m);
  if (m.type === "ready") {
    pythonReady = true;
    $("status").textContent = "Ready";
    setButtons(true);
  } else if (m.type === "progress") {
    const h = pending.get(m.id);
    if (h && h.onProgress) h.onProgress(m);
  } else if (m.type === "preview") {
    const h = pending.get(m.id);
    if (h && h.onPreview) h.onPreview(JSON.parse(m.result));
  } else if (m.type === "result") {
    const h = pending.get(m.id);
    pending.delete(m.id);
    h.resolve(JSON.parse(m.result));
  }
};
worker.onerror = (e) => { $("status").textContent = "Python failed to load"; showError(e.message || "Worker error"); };

function call(fn, args, handlers = {}) {
  return new Promise((resolve) => {
    const id = nextId++;
    pending.set(id, { resolve, ...handlers });
    worker.postMessage({ id, fn, args });
  });
}

function setButtons(on) {
  for (const id of ["run-once", "run-ens", "export", "validate", "new-seed"]) $(id).disabled = !on;
  $("dl-csv").disabled = !on || lastCsv === null;
}

function showError(msg) {
  $("error").hidden = !msg;
  $("error").textContent = msg || "";
}

function download(name, text, type = "text/csv") {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type }));
  a.download = name;
  a.click();
  URL.revokeObjectURL(a.href);
}

// ---------- plot-variable tree: one checkbox per reaction, expandable list of its variables ----------
const selected = new Map();   // species -> checked?
const closedRx = new Set();   // reactions the user collapsed (all are expanded by default)
let reactions = [], allSpecies = [], boundary = new Set(), colors = {};

function renderTree() {
  const tree = $("tree");
  tree.innerHTML = "";
  updateCount();
  if (!reactions.length) {
    tree.innerHTML = '<p class="hint">Variables appear here once the model is valid.</p>';
    return;
  }
  const speciesLabel = (sp) => {
    const label = document.createElement("label");
    const box = document.createElement("input");
    box.type = "checkbox"; box.dataset.sp = sp;
    box.onchange = () => { selected.set(sp, box.checked); syncChecks(); scheduleReplot(); };
    const sw = document.createElement("span");
    sw.className = "swatch"; sw.style.background = colors[sp] || "transparent";
    sw.title = "Colour of this variable in the plot";
    label.append(box, sw, document.createTextNode(sp));
    if (boundary.has(sp)) { const t = document.createElement("span"); t.className = "tag"; t.textContent = "const"; label.append(t); }
    return label;
  };

  for (const r of reactions) {
    const d = document.createElement("details");
    d.dataset.rx = r.name;
    d.open = !closedRx.has(r.name);
    d.ontoggle = () => (d.open ? closedRx.delete(r.name) : closedRx.add(r.name));
    const sum = document.createElement("summary");
    const box = document.createElement("input");
    box.type = "checkbox"; box.className = "rx-cb";
    box.title = "Show or hide all variables of this reaction";
    box.onchange = () => { for (const sp of r.species) selected.set(sp, box.checked); syncChecks(); scheduleReplot(); };
    const name = document.createElement("span"); name.className = "rx-name"; name.textContent = r.name;
    const text = document.createElement("span"); text.className = "rx-text"; text.textContent = r.text; text.title = r.text;
    sum.append(box, name, text);
    const list = document.createElement("div"); list.className = "sp-list";
    for (const sp of r.species) list.append(speciesLabel(sp));
    d.append(sum, list);
    tree.append(d);
  }
  const inRx = new Set(reactions.flatMap((r) => r.species));
  const others = allSpecies.filter((s) => !inRx.has(s));
  if (others.length) {      // declared species that appear in no reaction, e.g. an inhibitor used in a rate law
    const d = document.createElement("details");
    d.dataset.rx = "(other)";
    d.open = !closedRx.has("(other)");
    d.ontoggle = () => (d.open ? closedRx.delete("(other)") : closedRx.add("(other)"));
    const sum = document.createElement("summary");
    const name = document.createElement("span"); name.className = "rx-name"; name.textContent = "Other variables";
    sum.append(name);
    const list = document.createElement("div"); list.className = "sp-list";
    for (const sp of others) list.append(speciesLabel(sp));
    d.append(sum, list);
    tree.append(d);
  }
  syncChecks();
}

function updateCount() {
  const nr = reactions.length, nv = allSpecies.length;
  const shown = allSpecies.filter((s) => selected.get(s)).length;
  $("tree-count").textContent = nr || nv
    ? `${nr} reaction${nr === 1 ? "" : "s"} · ${nv} variable${nv === 1 ? "" : "s"} (${shown} shown)` : "";
}

function syncChecks() {
  updateCount();
  for (const box of document.querySelectorAll("#tree input[data-sp]")) box.checked = !!selected.get(box.dataset.sp);
  for (const d of document.querySelectorAll("#tree details")) {
    const cb = d.querySelector(".rx-cb");
    if (!cb) continue;
    const r = reactions.find((x) => x.name === d.dataset.rx);
    const n = r.species.filter((s) => selected.get(s)).length;
    cb.checked = n === r.species.length;
    cb.indeterminate = n > 0 && n < r.species.length;
  }
}

function setAll(on) { for (const s of allSpecies) selected.set(s, on); syncChecks(); scheduleReplot(); }
$("sel-all").onclick = () => setAll(true);
$("sel-none").onclick = () => setAll(false);

const selectedSpecies = () => allSpecies.filter((s) => selected.get(s));

// ---------- model editing ----------
let checkTimer = null, checkToken = 0;
const bareRate = () => $("bare").value;
function markStale() {
  if (hasResult && !stale) { stale = true; $("info").textContent = "Model changed: press Run to simulate it (the plot shows the previous model)."; }
}
function checkModelSoon() { markStale(); clearTimeout(checkTimer); checkTimer = setTimeout(checkModel, 400); }

async function checkModel() {
  const token = ++checkToken;
  const r = await call("check_model", [$("model").value, bareRate()]);
  if (token !== checkToken) return;
  showError(r.ok ? "" : r.error);
  if (!r.ok) return;
  reactions = r.reactions;
  allSpecies = r.species;
  boundary = new Set(r.boundary);
  colors = r.colors || {};
  for (const s of allSpecies) if (!selected.has(s)) selected.set(s, !boundary.has(s));   // constants start unchecked
  renderTree();
}

let examples = [];
async function loadExamples() {
  try {
    examples = await (await fetch(`examples/index.json?v=${VERSION}`, { cache: "no-cache" })).json();
  } catch (e) { examples = []; }
  for (const ex of examples) $("example").add(new Option(ex.name, ex.file));
  if (examples.length) await loadExample(examples[0]);
}

async function loadExample(ex) {
  const resp = await fetch(`examples/${ex.file}?v=${VERSION}`, { cache: "no-cache" });
  if (!resp.ok) return showError(`Could not load example ${ex.file}`);
  $("model").value = await resp.text();
  $("tend").value = ex.T; $("dt").value = ex.dt; $("nruns").value = ex.N;
  selected.clear(); closedRx.clear();
  checkModel();
}

$("example").onchange = () => loadExample(examples.find((e) => e.file === $("example").value));
$("model").oninput = checkModelSoon;
$("bare").onchange = () => { markStale(); checkModel(); };
$("upload").onchange = async (e) => {
  const f = e.target.files[0];
  if (!f) return;
  $("model").value = await f.text();
  selected.clear(); closedRx.clear();
  checkModel();
  e.target.value = "";
};

// ---------- running ----------
function plotSize() {
  const o = $("output");
  return [Math.max(360, o.clientWidth - 4), Math.max(260, o.clientHeight - 4)];
}

function showImage(r) {
  $("output").innerHTML = "";
  const img = new Image();
  img.className = "plot";
  img.src = "data:image/png;base64," + r.png;
  img.alt = "Simulation plot";
  $("output").append(img);
}

function needSpecies() {
  if (selectedSpecies().length) return false;
  showError("Select at least one variable to plot (see “Plot variables”).");
  return true;
}

const viewArgs = (kind) => [kind, $("tend").value, $("dt").value, $("nruns").value, selectedSpecies(),
                            $("overlay").checked, plotSize(), zoomWindow()];

// ---------- zoom: a time window over the plot (a re-plot from the stored runs, no simulation) ----------
const zlo = $("zoom-lo"), zhi = $("zoom-hi");
function zoomWindow() {   // [from, to] in time units, or null for everything
  const T = Number($("tend").value);
  if (zoomExact && zoomExact[1] <= T && !(zoomExact[0] <= 0 && zoomExact[1] >= T)) return zoomExact;
  const a = Number(zlo.value) / 1000, b = Number(zhi.value) / 1000;
  if (!(T > 0) || (a <= 0 && b >= 1)) return null;
  return [a * T, b * T];
}
const zfrom = $("zoom-from"), zto = $("zoom-to");
const fmt = (x) => String(+x.toPrecision(6));
function zoomText() {            // show the window in the number boxes (not while one is being typed in)
  const T = Number($("tend").value);
  const w = zoomWindow() || [0, T];
  if (document.activeElement !== zfrom) zfrom.value = fmt(w[0]);
  if (document.activeElement !== zto) zto.value = T > 0 ? fmt(w[1]) : "";
  zfrom.max = zto.max = T > 0 ? T : "";
}
// typed time points -> slider positions (the window is kept inside 0..end time, start before end)
function fromTyped() {
  const T = Number($("tend").value);
  if (!(T > 0)) return;
  let a = zfrom.value === "" ? 0 : Number(zfrom.value), b = zto.value === "" ? T : Number(zto.value);
  if (!Number.isFinite(a) || !Number.isFinite(b)) return;
  a = Math.max(0, Math.min(a, T)); b = Math.max(0, Math.min(b, T));
  if (!(b > a)) return;          // wait until the pair makes sense
  zlo.value = Math.round(1000 * a / T); zhi.value = Math.round(1000 * b / T);
  // keep exactly what was typed rather than the slider's rounding
  zoomExact = [a, b];
  clearTimeout(replotTimer);
  replotTimer = setTimeout(replot, 400);
}
let zoomExact = null;           // exact typed window; cleared as soon as a slider moves
for (const el of [zfrom, zto]) {
  el.oninput = fromTyped;
  el.onchange = () => { el.blur(); zoomText(); };
}
function onZoom(which) {
  zoomExact = null;
  const gap = 5;   // keep the handles at least 0.5% apart
  if (which === "lo" && Number(zlo.value) > Number(zhi.value) - gap) zlo.value = Number(zhi.value) - gap;
  if (which === "hi" && Number(zhi.value) < Number(zlo.value) + gap) zhi.value = Number(zlo.value) + gap;
  zoomText();
  clearTimeout(replotTimer);
  replotTimer = setTimeout(replot, 120);
}
zlo.oninput = () => onZoom("lo");
zhi.oninput = () => onZoom("hi");
$("zoom-reset").onclick = () => { zoomExact = null; zlo.value = 0; zhi.value = 1000; zoomText(); scheduleReplot(); };
$("tend").addEventListener("input", zoomText);

function setRunning(on) {
  busy = on;
  for (const el of [zlo, zhi, zfrom, zto, $("zoom-reset")]) el.disabled = on;
  setButtons(!on && pythonReady);
  $("runctl").hidden = !on;
  $("pause").textContent = "Pause";
  $("progress").hidden = !on;
  if (on) $("progress").value = 0;
}

function showResult(r, kind) {
  showError("");
  lastCsv = r.csv; lastCsvName = kind === "single" ? "single_run.csv" : "ensemble.csv";
  showImage(r);
  $("dl-csv").disabled = false;
  $("zoom").hidden = false; zoomText();
  $("seed").placeholder = `random (using ${r.seed})`;
}

// Threads: Auto uses all but one logical core (the page itself needs one), at most 8. Total includes the main worker.
const CORES = navigator.hardwareConcurrency || 2;
const AUTO_THREADS = Math.max(1, Math.min(8, CORES - 1));
(function fillThreads() {
  const sel = $("threads");
  const opts = [["auto", `Auto (${AUTO_THREADS})`], ["1", "1 (single thread)"]];
  for (let n = 2; n <= Math.min(16, CORES); n *= 2) opts.push([String(n), String(n)]);
  sel.innerHTML = opts.map(([v, t]) => `<option value="${v}">${t}</option>`).join("");
  const saved = localStorage.getItem("threads");
  if (saved && [...sel.options].some((o) => o.value === saved)) sel.value = saved;
  sel.onchange = () => localStorage.setItem("threads", sel.value);
})();
function threadCount() { const v = $("threads").value; return v === "auto" ? AUTO_THREADS : Number(v); }

async function runJob(kind) {
  if (busy || needSpecies()) return;
  if (kind === "ensemble" && Number($("nruns").value) > 2000 &&
      !confirm(`${Number($("nruns").value).toLocaleString()} runs may take a while in the browser. Continue?`)) return;
  setRunning(true);
  $("info").textContent = "Running…";
  const args = [kind, $("model").value, $("tend").value, $("dt").value, $("nruns").value, $("seed").value,
                $("bare").value, selectedSpecies(), $("overlay").checked, plotSize(), threadCount(), zoomWindow()];
  const r = await call("run_job", args, {
    onProgress: (m) => {
      $("progress").value = 100 * m.frac;
      $("info").textContent = kind === "single" ? `Simulating… ${Math.round(100 * m.frac)}%`
                                                : `Run ${Math.min(m.runs_done + 1, m.n)} of ${m.n}`;
    },
    onPreview: (p) => {
      if (!p.ok) return;
      showImage(p);
      $("info").textContent = `Paused. ${p.info}. Resume to keep going or Stop to keep this.`;
    },
  });
  setRunning(false);
  if (!r.ok) {
    showError(r.error);
    $("info").textContent = r.needs_run ? "Stopped before any run finished." : "";
    return;
  }
  hasResult = true; stale = false; lastKind = kind;
  showResult(r, kind);
  let msg = `Seed ${r.seed}. ${r.info}.`;
  if (r.cached_runs > 0) msg += ` Reused ${r.cached_runs} stored run${r.cached_runs > 1 ? "s" : ""}.`;
  if (r.threads > 1) msg += ` Simulated on ${r.threads} threads.`;
  if (r.stopped) msg += " Stopped early: press Run again to continue from here.";
  $("info").textContent = msg;
}

$("run-once").onclick = () => runJob("single");
$("run-ens").onclick = () => runJob("ensemble");
$("pause").onclick = () => {
  const pausing = $("pause").textContent === "Pause";
  worker.postMessage({ control: pausing ? "pause" : "resume" });
  $("pause").textContent = pausing ? "Resume" : "Pause";
  if (!pausing) $("info").textContent = "Running…";
};
$("stop").onclick = () => worker.postMessage({ control: "stop" });

$("new-seed").onclick = async () => {
  $("seed").value = "";
  $("seed").placeholder = "random";
  await call("clear_session", []);
  hasResult = false; stale = false;
  $("info").textContent = "Stored runs cleared: the next run uses a new random seed.";
};

// Re-plot from the stored runs when options change (no simulation). Needing more simulation is only
// reported; pressing Run then computes just the missing part.
let replotTimer = null;
function scheduleReplot() { clearTimeout(replotTimer); replotTimer = setTimeout(replot, 250); }

async function replot() {
  if (!hasResult || busy || stale || !pythonReady) return;
  const kind = lastKind;
  const r = await call("render", viewArgs(kind));
  if (busy) return;
  if (!r.ok) {
    $("info").textContent = r.needs_run
      ? `The stored runs stop before this end time. Press ${kind === "single" ? "Run once" : "Run ensemble"} to extend them.`
      : r.error;
    return;
  }
  showResult(r, kind);
  let msg = `Seed ${r.seed}. ${r.info}.`;
  if (r.needs_run) msg += ` Press ${kind === "single" ? "Run once" : "Run ensemble"} to compute the rest (stored runs are reused).`;
  $("info").textContent = msg;
}
for (const id of ["tend", "dt", "nruns"]) $(id).oninput = scheduleReplot;
$("overlay").onchange = scheduleReplot;

// ---------- wrapping long lines in the model box ----------
function setWrap(on) {
  $("model").wrap = on ? "soft" : "off";
  $("wrap").checked = on;
  try { localStorage.setItem("wrapModel", on ? "1" : "0"); } catch (e) { /* storage may be unavailable */ }
}
$("wrap").onchange = () => setWrap($("wrap").checked);
try { setWrap(localStorage.getItem("wrapModel") === "1"); } catch (e) { setWrap(false); }

$("dl-csv").onclick = () => lastCsv && download(lastCsvName, lastCsv);

async function withBusy(fn) {
  if (busy) return;
  setRunning(true); $("runctl").hidden = true; $("progress").hidden = true;
  try { await fn(); } finally { setRunning(false); }
}

$("export").onclick = () => withBusy(async () => {
  const r = await call("export_antimony", [$("model").value, bareRate()]);
  if (!r.ok) return showError(r.error);
  showError("");
  download("model.ant", r.text, "text/plain");
});

$("validate").onclick = () => withBusy(async () => {
  $("info").textContent = "Running validation tests… (about 10 seconds)";
  const results = await call("validation", []);
  $("info").textContent = "Validation finished. Your stored runs are kept: change any option or press Run to see a plot again.";
  $("output").innerHTML = "";
  for (const t of results) {
    const div = document.createElement("div");
    div.className = "test";
    const head = document.createElement("div");
    head.innerHTML = `<span class="${t.passed ? "pass" : "fail"}">${t.passed ? "PASS" : "FAIL"}</span> `;
    head.append(t.name);
    const detail = document.createElement("div");
    detail.className = "hint"; detail.textContent = t.detail;
    div.append(head, detail);
    if (t.png) { const img = new Image(); img.src = "data:image/png;base64," + t.png; div.append(img); }
    $("output").append(div);
  }
});

setButtons(false);
loadExamples();
