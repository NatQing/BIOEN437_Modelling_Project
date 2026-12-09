# Stochastic Simulation Platform for Biologists (BIOEN437)

A static website that simulates mass-action reaction models with the Gillespie direct method.
Python runs in the browser (Pyodide, in a Web Worker); nothing is installed and no server is used.

## Features

**Simulation**
- Gillespie direct method written from scratch (only NumPy's random generator and `log` come from libraries).
- Any number of reactant molecules per reaction; mass-action or general rate laws (Michaelis-Menten, Hill, ...).
- **Run once** (single trajectory, step plot) or **Run ensemble** (N runs: mean ± 1 SD, optional overlaid runs).
- Seed control (blank = random; the seed used is shown), a **New** button to start a fresh experiment.
- Runs are limited to 1,000,000 events each and 10,000 runs; clear errors are shown beyond that.

**Editing models**
- Model text box with line-numbered parse errors, a **Wrap** toggle (remembered), example menu, file upload.
- Antimony compatible: models copied from Tellurium run as written (see below); **Export Antimony** writes the
  model back out with explicit rates.
- Bare rate constant option: mass action (spec) or exactly *k* (Tellurium).

**Results**
- **Plot variables** panel: one checkbox per reaction (expand to see its species), All/None, the total number of reactions and variables (and how many are shown), a fixed colour per
  species (the same colour whatever else is selected). The legend is dropped when more than 20 variables are plotted.
- **Zoom** slider under the plot (two handles, two boxes for typing exact start and end times, Reset): show any time window; the y axis refits to it. It is a
  re-plot from the stored runs (no simulation); the CSV always holds the whole run.
- **Hover read-out**: move the mouse over the plot to see the time point and each plotted variable's value there
  (ensemble: mean ± SD at the nearest grid point; single run: the count at that time).
- **Click to pin a time point**: a dashed marker with a dot per variable, and a panel with the time and a scrollable
  list of every plotted variable's value (the hover box shows the first 14). Click elsewhere to move it; ✕ or Esc removes it.
- **Resizable model box**: drag the right edge of the model panel to widen it (double-click to reset); the plot gets
  the remaining space and is redrawn at its new size. The width is remembered.
- Plot size follows the window; **Download CSV** (single run: event table; ensemble: grid with mean, SD and runs).
- Changing options re-plots from stored runs without re-simulating; N or end time can be extended or reduced
  (see Stored runs below).

**Running**
- Python runs in Web Workers, so the page stays responsive; a progress bar shows runs finished.
- **Pause** (look at the runs so far, Resume to continue) and **Stop** (keep what is finished).
- **Threads** option for faster ensembles (below); results are identical for any thread count.
- Header monitor: CPU (simulation threads, 100% = one core) and RAM (Python engine memory; tooltip adds stored-run
  size). The browser has no real CPU/RAM API, so these measure the simulator, not the whole device.

**Validation**
- **Validation tests** button runs V1 (birth-death vs the Poisson distribution), V2 (ensemble vs Tellurium's
  saved output) and V3 (same seed gives the same result) in the page. Seeds are random on every run and are shown in
  each result; each result expands into a graph (V2: means, SDs and the difference in standard errors against
  Tellurium; V3: identical runs on top of each other, a different seed apart). A 3-standard-error test can fail by
  chance about once in a hundred runs: run it again. The `pytest` suite covers the rest.

**Layout:** three panels (editor | controls | results) on wide screens, two columns below 1200 px, one below 760 px.

Model language: [docs/SPECIFICATION.md](docs/SPECIFICATION.md) plus the extensions below.

## Antimony compatibility
Models copied from Tellurium/Antimony run as written. Supported:

| Feature | Example |
|---|---|
| Reactions with any number of reactant molecules (propensity = k × ∏ C(count, stoich)) | `3 A + B -> C; k` |
| Named / unnamed reactions, `->`, `=>`, boundary `$X` | `J1: $X -> A; k1*X` |
| Reversible reactions as a net rate (become `J1` and `J1_rev`) | `J1: A -> B; kf*A - kr*B` |
| Declarations | `species A, B`, `var species`, `const species X`, `species A = 10`, `A in comp`, `A is "name"` |
| Values and expressions | `kd = ln(2)/t_half`, `A = 2*50`, `const k = 1` |
| Assignment rules (substituted where used) | `Vmax := kcat*E0` |
| Functions | `function MM(S, V, K)  V*S/(K+S)  end` |
| Model wrapper, comments | `model m() ... end`, `#`, `//`, `/* */` |
| Rate laws: any arithmetic of species and constants, with `^ exp ln log10 sqrt abs pow min max sin ...` | Michaelis-Menten `Vmax*S/(Km+S)`, Hill `a/(1+(R/K)^n)` |

**Bare rate constants.** In the specification a rate that is just `k1` means mass action (k1 × reactants). In
Tellurium it means exactly k1. The *Bare rate constant* option switches between the two; explicit rates
(`k1*A*B`, `Vmax*S/(Km+S)`) read the same either way, and the Antimony export is always explicit.

**Units.** Rates are in molecules per time, so for Michaelis-Menten `Vmax` is in molecules/time and `Km` in
molecules. Species that appear only in rate laws (e.g. an inhibitor) must be declared with `species`/`const species`.

Not supported (the page reports the line): events, rate rules `x' = ...`, units, imports/submodels,
compartment volumes other than 1, `log(x)` (use `ln` or `log10`).

## Stored runs, replotting, pause and stop
The page keeps the simulated runs of the current experiment (as event vectors: times plus reaction index, about
10 bytes per event), so changing options does not re-simulate:

| You change | What happens |
|---|---|
| Overlay, plotted variables, grid spacing, a smaller N, a smaller end time | Instant re-plot from the stored runs |
| A larger N or a larger end time | Press Run: only the missing runs / the extra time are simulated, starting from the stored state |
| Model text, bare-rate option, or a different seed | A new experiment; stored runs are discarded |

Each run has its own random stream (seed + run number), and the checkpoint keeps the waiting time already drawn
for the next event, so an extended or truncated experiment is **identical** to a fresh one with the same seed
(tested). A blank seed continues the current experiment; **New** clears it and picks a new random seed.
**Pause** shows the runs finished so far and **Resume** continues; **Stop** keeps them. Run again with the same
seed to continue from there. A stopped single run is valid up to the time it reached.
Limit: 20 million stored events (a clear error is shown beyond that).

## Threads

The **Threads** option (default *Auto*: all logical cores but one, at most 8) speeds up ensembles. The runs of an
ensemble are independent, so extra Web Workers (`static/helper.js`, each a small Pyodide + NumPy engine) take batches
of runs, advance them for about a quarter of a second and hand back the new state and the events they produced.
The main worker stores everything and also simulates. Helpers start only when a job lasts more than ~0.4 s and are
released after two idle minutes.

Results do not depend on the thread count: run *i* only ever uses the random stream of `(seed, i)`, and a run's
state (counts, time, the drawn waiting time, generator state) moves between workers exactly. `tests/test_threads.py`
checks bit-identical events for 1, 3 and 7 simulated workers with random batch sizes and time budgets, plus extending
N and the end time. Pause and Stop wait for the in-flight batches (a fraction of a second). The CPU meter adds up
all threads (100% = one core). Measured in headless Chromium on 4 cores: 2500 runs of the Lotka-Volterra sample,
61.7 s on 1 thread vs 26.4 s on 4, identical CSV. The simulation loop itself also got faster (propensities are
updated only for reactions affected by the one that fired).

## Samples
`examples/*.ant`, listed in `examples/index.json` and shown in the page's example menu: spec example, birth-death,
enzyme kinetics, Michaelis-Menten (rate law; with a function, inhibitor and reversible step), Lotka-Volterra,
SIR, Brusselator, Schlögl, bursty gene expression, toggle switch (Hill).

## Layout
- `index.html`, `static/` – page (`app.js`), main worker (`worker.js`), helper threads (`helper.js`), styles
- `examples/` – sample Antimony models
- `app/` – `parser`, `model`, `ratelaw`, `gillespie` (resumable runs), `session` (stored runs), `batch` (helper-thread work), `grid`, `export`, `plotting`, plus `validation` and `service` (browser glue)
- `tests/` – pytest suite (unit tests, V1–V3)
- `reference/` – `generate_reference.py` and the saved Tellurium output used by V2
- `docs/` – specification

## Run locally
```bash
pip install numpy matplotlib seaborn pytest tellurium
pytest -q
python -m http.server 8000   # then open http://localhost:8000
```

## Regenerate the Tellurium reference (V2)
```bash
python reference/generate_reference.py
```

## Deploy
Settings → Pages → Source: **GitHub Actions**. `.github/workflows/pages.yml` publishes on every push to `main`;
`ci.yml` runs pytest.
