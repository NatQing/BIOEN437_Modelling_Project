"""The simulation 'checkpoint': keeps the runs of one experiment so that options can change without
re-simulating.

* Same seed: run i always uses its own random stream, so extending N or the end time continues the
  stored runs and gives exactly what a fresh, longer experiment would.
* Shrinking N or the end time, changing the grid spacing, the species shown or the overlay only
  re-reads the stored events.
* A different model or seed starts a new experiment.
"""
import secrets
from time import perf_counter

import numpy as np

from .export import to_antimony
from .gillespie import RunState, SimulationError, counts_at, make_run_rng, trajectory
from .grid import Ensemble, make_grid, mean_sd

MAX_CACHED_EVENTS = 20_000_000   # about 10 bytes per event
CHUNK_STEPS = 2000               # events simulated between time checks


class Session:
    def __init__(self):
        self.reset()

    def reset(self):
        self.model = None
        self.key = None
        self.seed = None
        self.compiled = None
        self.runs = []
        self.n_target = 0
        self.t_target = 0.0
        self.total_events = 0
        self._version = 0
        self._view = None
        self.inflight = set()    # runs currently being advanced by a helper thread

    # ---- starting / continuing an experiment ----
    def prepare(self, model, seed=None):
        """Use the stored runs if model and seed are unchanged, otherwise start a new experiment.
        seed=None continues the current seed (or picks a random one for a new experiment).
        Returns True when the stored runs are reused."""
        key = to_antimony(model)
        same_model = self.model is not None and key == self.key
        if same_model and (seed is None or seed == self.seed):
            return True
        self.reset()
        self.model, self.key = model, key
        self.seed = secrets.randbits(32) if seed is None else int(seed)
        self.compiled = model.compile()
        return False

    def request(self, n_runs, t_end):
        self.n_target, self.t_target = int(n_runs), float(t_end)

    # ---- doing the work, in slices so the page can pause or stop ----
    def _incomplete(self, free_only=False):
        for i in range(self.n_target):
            if free_only and i in self.inflight:
                continue
            if i >= len(self.runs) or self.runs[i].t_done < self.t_target:
                return i
        return None

    def done(self):
        return self._incomplete() is None

    def _run(self, i):
        while len(self.runs) <= i:
            self.runs.append(RunState(self.model.initial_counts(), make_run_rng(self.seed, len(self.runs))))
        return self.runs[i]

    def _check_size(self):
        if self.total_events > MAX_CACHED_EVENTS:
            raise SimulationError(
                f"More than {MAX_CACHED_EVENTS:,} reaction events are stored (too much for the browser). "
                "Reduce N or the end time.")

    def advance(self, seconds):
        """Simulate for about `seconds`, skipping runs a helper is working on.
        Returns True when the requested runs are all complete."""
        deadline = perf_counter() + seconds
        while True:
            i = self._incomplete(free_only=True)
            if i is None:
                return self.done()
            run = self._run(i)
            before = run.n_events
            finished = run.advance(self.compiled, self.t_target, CHUNK_STEPS)
            added = run.n_events - before
            if added:
                self.total_events += added
                self._version += 1
            self._check_size()
            if perf_counter() >= deadline:
                return self.done()

    # ---- handing runs to helper threads ----
    def take_tasks(self, k):
        """Up to k unfinished runs that nobody is working on, as [{i, state}]; they are marked in flight."""
        tasks = []
        i = 0
        while len(tasks) < k and i < self.n_target:
            if i not in self.inflight and (i >= len(self.runs) or self.runs[i].t_done < self.t_target):
                self.inflight.add(i)
                tasks.append({"i": i, "state": self._run(i).export_state()})
            i += 1
        return tasks

    def release(self, indices):
        self.inflight.difference_update(indices)

    def apply_results(self, meta, blob):
        """Store what a helper returned: `meta` as produced by batch.run_batch, `blob` its event bytes.
        Raises SimulationError if a run failed."""
        n_total = sum(m["n"] for m in meta)
        times = np.frombuffer(blob, dtype=np.float64, count=n_total)
        rxn = np.frombuffer(blob, dtype=np.uint16, count=n_total, offset=8 * n_total)
        pos = 0
        error = None
        for m in meta:
            self.inflight.discard(m["i"])
            if "error" in m:
                error = error or m["error"]
                continue
            run = self.runs[m["i"]]
            n = m["n"]
            run.apply_delta(m["state"], times[pos:pos + n].copy(), rxn[pos:pos + n].copy())
            pos += n
            self.total_events += n
            if n:
                self._version += 1
        if error:
            raise SimulationError(error)
        self._check_size()

    def progress(self):
        complete = sum(1 for i in range(self.n_target) if i < len(self.runs) and self.runs[i].t_done >= self.t_target)
        frac = complete
        if complete < self.n_target and complete < len(self.runs):
            run = self.runs[complete]
            frac += min(1.0, run.t / self.t_target) if self.t_target > 0 else 0
        return {"runs_done": complete, "n": self.n_target, "frac": frac / max(1, self.n_target)}

    # ---- reading results from the stored runs ----
    def complete_runs(self, n_runs, t_end):
        return [r for r in self.runs[:n_runs] if r.t_done >= t_end]

    def ensemble(self, n_runs, t_end, spacing):
        """Gridded Ensemble from the stored runs that are complete to t_end (None if there are none)."""
        runs = self.complete_runs(n_runs, t_end)
        if not runs:
            return None
        key = (len(runs), min(n_runs, len(self.runs)), float(t_end), float(spacing), self._version)
        if self._view is not None and self._view[0] == key:
            return self._view[1]
        model = self.model
        grid = make_grid(t_end, spacing)
        arr = np.zeros((len(runs), len(model.species), len(grid)), dtype=np.int32)
        for i, run in enumerate(runs):
            times, rxn = run.events()
            arr[i] = counts_at(model, times, rxn, grid).T
        samples, mean, sd = {}, {}, {}
        for s_idx, s in enumerate(model.species):
            samples[s] = arr[:, s_idx, :]
            mean[s], sd[s] = mean_sd(samples[s])
        ens = Ensemble(list(model.species), grid, samples, mean, sd, len(runs))
        self._view = (key, ens)
        return ens

    def single(self, t_end):
        """Run 0 up to t_end, or up to the time it has reached. Returns (Trajectory, horizon) or None."""
        if not self.runs:
            return None
        run = self.runs[0]
        horizon = min(t_end, run.t_done)
        times, rxn = run.events()
        k = int(np.searchsorted(times, horizon, side="right"))
        return trajectory(self.model, times[:k], rxn[:k]), horizon
