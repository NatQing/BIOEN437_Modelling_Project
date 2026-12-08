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
