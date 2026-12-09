"""JSON-friendly entry points called from the browser (Pyodide) worker."""
import base64
import json

from .export import ensemble_csv, single_run_csv, to_antimony
from .errors import SimulationError
from .parser import ParseError, parse_model
import numpy as np

from .plotting import fig_to_png, plot_ensemble, plot_geometry, plot_single, species_colors
from .session import Session
from . import validation

MAX_RUNS = 10_000
MAX_CELLS = 40_000_000   # runs x species x grid points


def _png(fig):
    return base64.b64encode(fig_to_png(fig)).decode("ascii")


def _fail(message, line=None):
    return json.dumps({"ok": False, "error": message, "line": line})


def _side_text(side):
    return " + ".join((f"{n} {s}" if n > 1 else s) for s, n in side.items()) or "∅"


def check_model(text, bare_rate="mass_action"):
    try:
        m = parse_model(text, bare_rate)
    except ParseError as e:
        return _fail(str(e), e.line)
    reactions = []
    for r in m.reactions:
        involved = list(dict.fromkeys(list(r.reactants) + list(r.products)))
        reactions.append({"name": r.name, "text": f"{_side_text(r.reactants)} → {_side_text(r.products)}",
                          "species": involved})
    return json.dumps({"ok": True, "species": m.species, "boundary": sorted(m.boundary),
                       "colors": species_colors(m.species), "reactions": reactions})


def _size(size):
    """Plot size in pixels from the page (a JS array or None), clamped to a sensible range."""
    if size is None:
        return None
    if hasattr(size, "to_py"):
        size = size.to_py()
    w, h = float(size[0]), float(size[1])
    return (min(max(w, 360), 2000), min(max(h, 240), 1400))


def _seed_or_none(seed):
    """Seed typed by the user: None/"" means 'continue the current experiment (or pick a random seed)'."""
    if seed is None or seed == "":
        return None
    seed = int(float(seed))
    if seed < 0:
        raise ValueError("seed must be a non-negative integer")
    return seed


def _plot_list(model, species):
    """Species to draw: the chosen ones, else every non-boundary species."""
    if hasattr(species, "to_py"):  # a JavaScript array arriving from Pyodide
        species = species.to_py()
    chosen = [s for s in (species or []) if s in model.species]
    return chosen or [s for s in model.species if s not in model.boundary] or list(model.species)


def _options(kind, t_end, spacing, n_runs):
    """Validate the numeric options. Returns (t_end, spacing, n_runs)."""
    t_end = float(t_end)
    if not t_end > 0:
        raise ValueError("End time must be greater than 0.")
    if kind == "single":
        return t_end, t_end, 1
    spacing = float(spacing)
    if not spacing > 0 or spacing > t_end:
        raise ValueError("Grid spacing must be greater than 0 and no larger than the end time.")
    if float(n_runs) != int(float(n_runs)) or int(float(n_runs)) < 1:
        raise ValueError("N must be a whole number of at least 1.")
    n_runs = int(float(n_runs))
    if n_runs > MAX_RUNS:
        raise ValueError(f"N = {n_runs:,} is too large; the limit is {MAX_RUNS:,} runs.")
    return t_end, spacing, n_runs


# The runs of the current experiment. Kept between calls so options can change without re-simulating.
SESSION = Session()


def memory_stats():
    """Size of the stored runs (about 10 bytes per event) for the page's memory monitor."""
    return json.dumps({"stored_events": SESSION.total_events, "stored_bytes": SESSION.total_events * 10})


def clear_session():
    SESSION.reset()
    return json.dumps({"ok": True})


def start_job(kind, text, t_end, spacing, n_runs, seed, bare_rate="mass_action"):
    """Start (or continue) the simulation of `kind` ('single' or 'ensemble'). Work happens in advance_job."""
    try:
        model = parse_model(text, bare_rate)
        t_end, spacing, n_runs = _options(kind, t_end, spacing, n_runs)
        reused = SESSION.prepare(model, _seed_or_none(seed))
        SESSION.request(n_runs, t_end)
    except ParseError as e:
        return _fail(str(e), e.line)
    except ValueError as e:
        return _fail(str(e))
    cached = len(SESSION.complete_runs(n_runs, t_end))
    return json.dumps({"ok": True, "seed": SESSION.seed, "reused": reused, "cached_runs": cached,
                       "n": n_runs, "t_end": t_end, "done": SESSION.done()})


def take_tasks(k):
    """Hand up to k unfinished runs to helper threads (JSON list of {i, state})."""
    return json.dumps(SESSION.take_tasks(int(k)))


def apply_helper(meta_json, blob):
    """Store the runs a helper threw back: its metadata (JSON) and the event bytes."""
    data = blob.to_py() if hasattr(blob, "to_py") else blob
    try:
        SESSION.apply_results(json.loads(meta_json), data)
    except SimulationError as e:
        return _fail(str(e))
    return json.dumps({"ok": True})


def job_done():
    return json.dumps(SESSION.model is not None and SESSION.done())


def advance_job(seconds=0.1):
    """Simulate for about `seconds`. Returns progress; raises nothing the page cannot show."""
    try:
        done = SESSION.advance(float(seconds))
    except SimulationError as e:
        return _fail(str(e))
    return json.dumps({"ok": True, "done": done, **SESSION.progress()})


_PROBE = {}   # what the last plot shows, for the hover read-out


def _geometry(fig):
    g = plot_geometry(fig)
    return {k: ([float(x) for x in v] if isinstance(v, list) else float(v)) for k, v in g.items()}


def probe(t):
    """Values under the mouse: for an ensemble the mean and SD at the nearest grid point, for a single run the
    counts at time t. Returns {"t", "rows": [{"name", "value", "sd"?}]}."""
    p = _PROBE
    if not p:
        return json.dumps({"ok": False})
    t = float(t)
    if p["kind"] == "ensemble":
        i = int(np.argmin(np.abs(p["grid"] - t)))
        rows = [{"name": s, "value": float(p["mean"][s][i]), "sd": float(p["sd"][s][i])} for s in p["species"]]
        return json.dumps({"ok": True, "t": float(p["grid"][i]), "rows": rows})
    traj = p["traj"]
    k = max(0, int(np.searchsorted(traj.times, t, side="right")) - 1)
    rows = [{"name": s, "value": int(traj.counts[k, traj.species.index(s)])} for s in p["species"]]
    return json.dumps({"ok": True, "t": t, "rows": rows})


def _window(view, t_end):
    """(lo, hi) inside [0, t_end], or None for the whole run."""
    if view is None:
        return None
    view = list(view)
    if len(view) != 2:
        return None
    lo, hi = max(0.0, float(view[0])), min(float(t_end), float(view[1]))
    if not hi > lo or (lo <= 0 and hi >= t_end):
        return None
    return lo, hi


def render(kind, t_end, spacing, n_runs, species, overlay, size=None, view=None):
    """Plot and CSV from the stored runs, with no simulation. Uses the runs available for these options;
    `needs_run` is true when more simulation is needed to show anything (or everything) asked for.
    `view` = [t_from, t_to] zooms the plot into that time window (the CSV always has everything)."""
    if SESSION.model is None:
        return json.dumps({"ok": False, "needs_run": True, "error": "Nothing has been simulated yet."})
    try:
        t_end, spacing, n_runs = _options(kind, t_end, spacing, n_runs)
        model = SESSION.model
        chosen = _plot_list(model, species)
        window = _window(view, t_end)
        if kind == "single":
            got = SESSION.single(t_end)
            if got is None:
                return json.dumps({"ok": False, "needs_run": True, "error": "Nothing has been simulated yet."})
            traj, horizon = got
            fig = plot_single(traj, chosen, horizon, _size(size), window)
            geometry = _geometry(fig)
            _PROBE.clear()
            _PROBE.update(kind="single", traj=traj, species=chosen)
            partial = horizon < t_end
            info = f"{len(traj.times) - 1} reaction events"
            if partial:
                info += f"; simulated to t = {horizon:.4g} of {t_end:.4g}"
            return json.dumps({"ok": True, "png": _png(fig), "csv": single_run_csv(traj), "seed": SESSION.seed,
                               "info": info, "partial": partial, "needs_run": partial, "geometry": geometry})
        ens = SESSION.ensemble(n_runs, t_end, spacing)
        if ens is None:
            return json.dumps({"ok": False, "needs_run": True,
                               "error": "The stored runs do not reach this end time yet."})
        if ens.n_runs * len(model.species) * len(ens.grid) > MAX_CELLS:
            return _fail("N x grid points is too large for the browser. Reduce N or increase the grid spacing.")
        fig = plot_ensemble(ens, chosen, bool(overlay), size=_size(size), window=window)
        geometry = _geometry(fig)
        _PROBE.clear()
        _PROBE.update(kind="ensemble", grid=ens.grid, mean=ens.mean, sd=ens.sd, species=chosen)
        partial = ens.n_runs < n_runs
        info = f"{ens.n_runs} runs on {len(ens.grid)} grid points"
        if partial:
            info = f"{ens.n_runs} of {n_runs} runs on {len(ens.grid)} grid points"
        return json.dumps({"ok": True, "png": _png(fig), "csv": ensemble_csv(ens), "seed": SESSION.seed,
                           "info": info, "partial": partial, "needs_run": partial, "geometry": geometry})
    except ValueError as e:
        return _fail(str(e))


def _run_to_end(kind, text, t_end, spacing, n_runs, seed, species, overlay, progress, size, bare_rate):
    started = json.loads(start_job(kind, text, t_end, spacing, n_runs, seed, bare_rate))
    if not started["ok"]:
        return json.dumps(started)
    while True:
        step = json.loads(advance_job(0.25))
        if not step["ok"]:
            return json.dumps(step)
        if progress is not None:
            progress(step["runs_done"], step["n"])
        if step["done"]:
            break
    return render(kind, t_end, spacing, n_runs, species, overlay, size)


def run_once(text, t_end, seed, species, size=None, bare_rate="mass_action"):
    """One run from start to finish (non-interactive use and tests)."""
    return _run_to_end("single", text, t_end, t_end, 1, seed, species, False, None, size, bare_rate)


def run_ensemble_json(text, t_end, spacing, n_runs, seed, species, overlay, progress=None, size=None,
                      bare_rate="mass_action"):
    """An ensemble from start to finish (non-interactive use and tests)."""
    return _run_to_end("ensemble", text, t_end, spacing, n_runs, seed, species, overlay, progress, size,
                       bare_rate)


def export_antimony(text, bare_rate="mass_action"):
    try:
        return json.dumps({"ok": True, "text": to_antimony(parse_model(text, bare_rate))})
    except ParseError as e:
        return _fail(str(e), e.line)


def run_validation(reference_text):
    reference = json.loads(reference_text) if reference_text else None
    results = [validation.check_v1(), validation.check_v2(reference), validation.check_v3()]
    return json.dumps([
        {"name": r.name, "passed": bool(r.passed), "detail": r.detail,
         "png": _png(r.figure) if r.figure is not None else None}
        for r in results])
