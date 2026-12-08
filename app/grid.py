"""Common time grid, step-function sampling, ensemble mean and standard deviation."""
from dataclasses import dataclass

import numpy as np


def make_grid(t_end, spacing):
    """Grid times t_j = j*spacing for j = 0 .. floor(T/spacing)."""
    m = int(np.floor(t_end / spacing + 1e-9))
    return np.arange(m + 1) * spacing


def sample_on_grid(times, counts, grid):
    """Value at t_j = count after the last firing at or before t_j. Returns (len(grid), n_species)."""
    idx = np.searchsorted(times, grid, side="right") - 1
    return counts[idx]


def mean_sd(samples):
    """Mean and sample SD (ddof=1) down the run axis of an (N, M+1) array. SD is 0 when N = 1."""
    mean = samples.mean(axis=0)
    if samples.shape[0] < 2:
        return mean, np.zeros_like(mean, dtype=float)
    return mean, samples.std(axis=0, ddof=1)


@dataclass
class Ensemble:
    species: list
    grid: np.ndarray
    runs: dict    # species -> (N, M+1) array
    mean: dict    # species -> (M+1,)
    sd: dict
    n_runs: int


def run_ensemble(model, t_end, spacing, n_runs, seed, progress=None):
    """Simulate n_runs from scratch and grid them. (The web page uses Session directly so it can keep
    the runs for re-plotting, pausing and extending.)"""
    from .session import Session
    session = Session()
    session.prepare(model, seed)
    session.request(n_runs, t_end)
    last = 0
    step = max(1, n_runs // 100)
    while not session.advance(0.25):
        done = session.progress()["runs_done"]
        if progress is not None and done != last and done % step == 0:
            progress(done, n_runs)
            last = done
    if progress is not None:
        progress(n_runs, n_runs)
    return session.ensemble(n_runs, t_end, spacing)
