const $ = (id) => document.getElementById(id);
const VERSION = "20261208b";   // bump when files change so browsers do not mix old and new files
const worker = new Worker(`static/worker.js?v=${VERSION}`);
let nextId = 1;
const pending = new Map();
let lastCsv = null, lastCsvName = "results.csv";
let busy = false, pythonReady = false;

// ---------- talking to the Python worker ----------
worker.onmessage = (e) => {
  const m = e.data;
  if (m.type === "ready") {
    pythonReady = true;
    $("status").textContent = "Ready";
    setButtons(true);
  } else if (m.type === "progress") {
    $("progress").hidden = false;
    $("progress").value = (100 * m.done) / m.total;
    $("info").textContent = `Run ${m.done} of ${m.total}`;
  } else if (m.type === "result") {
    const resolve = pending.get(m.id);
    pending.delete(m.id);
    resolve(JSON.parse(m.result));
  }
};
worker.onerror = (e) => { $("status").textContent = "Python failed to load"; showError(e.message || "Worker error"); };

function call(fn, args) {
  return new Promise((resolve) => {
    const id = nextId++;
    pending.set(id, resolve);
    worker.postMessage({ id, fn, args });
  });
}

function setButtons(on) {
  for (const id of ["run-once", "run-ens", "export", "validate"]) $(id).disabled = !on;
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
const openRx = new Set();     // reaction names whose list is expanded
let reactions = [], allSpecies = [], boundary = new Set();

function renderTree() {
  const tree = $("tree");
  tree.innerHTML = "";
  if (!reactions.length) {
    tree.innerHTML = '<p class="hint">Variables appear here once the model is valid.</p>';
    return;
  }
  const speciesLabel = (sp) => {
    const label = document.createElement("label");
    const box = document.createElement("input");
    box.type = "checkbox"; box.dataset.sp = sp;
    box.onchange = () => { selected.set(sp, box.checked); syncChecks(); };
    label.append(box, document.createTextNode(sp));
    if (boundary.has(sp)) { const t = document.createElement("span"); t.className = "tag"; t.textContent = "const"; label.append(t); }
    return label;
  };

  for (const r of reactions) {
    const d = document.createElement("details");
    d.dataset.rx = r.name;
    d.open = openRx.has(r.name);
    d.ontoggle = () => (d.open ? openRx.add(r.name) : openRx.delete(r.name));
    const sum = document.createElement("summary");
    const box = document.createElement("input");
    box.type = "checkbox"; box.className = "rx-cb";
    box.title = "Show or hide all variables of this reaction";
    box.onchange = () => { for (const sp of r.species) selected.set(sp, box.checked); syncChecks(); };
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
    d.open = openRx.has("(other)");
    d.ontoggle = () => (d.open ? openRx.add("(other)") : openRx.delete("(other)"));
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

function syncChecks() {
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

function setAll(on) { for (const s of allSpecies) selected.set(s, on); syncChecks(); }
$("sel-all").onclick = () => setAll(true);
$("sel-none").onclick = () => setAll(false);

const selectedSpecies = () => allSpecies.filter((s) => selected.get(s));

// ---------- model editing ----------
let checkTimer = null, checkToken = 0;
const bareRate = () => $("bare").value;
function checkModelSoon() { clearTimeout(checkTimer); checkTimer = setTimeout(checkModel, 400); }

async function checkModel() {
  const token = ++checkToken;
  const r = await call("check_model", [$("model").value, bareRate()]);
  if (token !== checkToken) return;
  showError(r.ok ? "" : r.error);
  if (!r.ok) return;
  reactions = r.reactions;
  allSpecies = r.species;
  boundary = new Set(r.boundary);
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
  selected.clear(); openRx.clear();
  checkModel();
}

$("example").onchange = () => loadExample(examples.find((e) => e.file === $("example").value));
$("model").oninput = checkModelSoon;
$("bare").onchange = checkModel;
$("upload").onchange = async (e) => {
  const f = e.target.files[0];
  if (!f) return;
  $("model").value = await f.text();
  selected.clear(); openRx.clear();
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

async function withBusy(fn) {
  if (busy) return;
  busy = true; setButtons(false);
  $("progress").hidden = true; $("progress").value = 0;
  try { await fn(); } finally { busy = false; setButtons(pythonReady); $("progress").hidden = true; }
}

function finish(r, csvName) {
  if (!r.ok) { showError(r.error); $("info").textContent = ""; return; }
  showError("");
  lastCsv = r.csv; lastCsvName = csvName;
  showImage(r);
  $("seed").placeholder = `random (used ${r.seed})`;
  $("info").textContent = `Seed used: ${r.seed}. ${r.info}.`;
}

function needSpecies() {
  if (selectedSpecies().length) return false;
  showError("Select at least one variable to plot (see “Plot variables”).");
  return true;
}

$("run-once").onclick = () => withBusy(async () => {
  if (needSpecies()) return;
  $("info").textContent = "Running…";
  finish(await call("run_once", [$("model").value, $("tend").value, $("seed").value, selectedSpecies(),
    plotSize(), bareRate()]), "single_run.csv");
});

$("run-ens").onclick = () => withBusy(async () => {
  if (needSpecies()) return;
  const n = Number($("nruns").value);
  if (n > 2000 && !confirm(`${n.toLocaleString()} runs may take a while in the browser. Continue?`)) return;
  $("info").textContent = "Running…";
  finish(await call("run_ensemble", [$("model").value, $("tend").value, $("dt").value, $("nruns").value,
    $("seed").value, selectedSpecies(), $("overlay").checked, plotSize(), bareRate()]), "ensemble.csv");
});

$("dl-csv").onclick = () => lastCsv && download(lastCsvName, lastCsv);

$("export").onclick = () => withBusy(async () => {
  const r = await call("export_antimony", [$("model").value, bareRate()]);
  if (!r.ok) return showError(r.error);
  showError("");
  download("model.ant", r.text, "text/plain");
});

$("validate").onclick = () => withBusy(async () => {
  $("info").textContent = "Running validation tests… (about 10 seconds)";
  const results = await call("validation", []);
  $("info").textContent = "";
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
