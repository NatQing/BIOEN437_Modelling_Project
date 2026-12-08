# Stochastic Simulation Platform for Biologists (BIOEN437)

A static website that simulates mass-action reaction models with the Gillespie direct method.
Python runs in the browser (Pyodide, in a Web Worker); nothing is installed and no server is used.

**Features:** model text box with line-numbered errors, example models, file upload, single run (step plot),
ensemble (mean ± 1 SD, optional overlaid runs), seed control, CSV download, Antimony export, and the
V1–V3 validation tests runnable in the page.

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
- `index.html`, `static/` – page, worker, styles
- `examples/` – sample Antimony models
- `app/` – `parser`, `model`, `ratelaw`, `gillespie`, `grid`, `export`, `plotting`, plus `validation` and `service` (browser glue)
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
