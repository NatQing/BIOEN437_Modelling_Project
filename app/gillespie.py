"""Gillespie direct method, written from scratch.
Only the uniform random generator (NumPy) and log come from libraries.

The simulation is resumable. A `RunState` is a checkpoint: current counts, time of the last event,
the waiting time already drawn for the next event, and the random generator. Calling `advance` again
with a later end time continues exactly where it stopped, so the result is identical to one long run.
Events are stored as two vectors (event times, reaction index); counts are rebuilt from them.
"""
from dataclasses import dataclass
from math import inf, log

import numpy as np

from .errors import SimulationError  # noqa: F401  (re-exported)

MAX_EVENTS_PER_RUN = 1_000_000
_FLUSH = 4096   # events kept in plain Python lists before moving them into NumPy arrays


@dataclass
class Trajectory:
    species: list
    times: np.ndarray    # shape (n_events + 1,), starts at 0
    counts: np.ndarray   # shape (n_events + 1, n_species), integer


def make_rng(seed):
    return np.random.default_rng(seed)


def make_run_rng(seed, run_index):
    """An independent random stream for run number `run_index` of an experiment with this seed.
    A run's numbers depend only on (seed, run_index), never on the other runs or the end time."""
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed, spawn_key=(run_index,))))


def _uniform(rng):
    """Uniform on the open interval (0, 1): redraw if the generator returns exactly 0."""
    r = rng.random()
    while r == 0.0:
        r = rng.random()
    return r


class RunState:
    """One simulation run that can be paused and continued."""

    def __init__(self, initial_counts, rng, max_events=MAX_EVENTS_PER_RUN):
        self.counts = list(initial_counts)
        self.rng = rng
        self.max_events = max_events
        self.t = 0.0             # time of the last event
        self.t_done = 0.0        # the run is fully determined up to this time (inf once nothing can happen)
        self.pending = None      # waiting time already drawn for the next event
        self.absorbed = False    # total propensity is 0: the state never changes again
        self.n_events = 0
        self._tbuf, self._rbuf = [], []
        self._tchunks, self._rchunks = [], []
        self._frozen = None

    def advance(self, compiled, t_end, max_steps=None):
        """Simulate until the next event would fall after `t_end` (returns True: the run is complete up
        to t_end) or until `max_steps` events have fired (returns False: call again to continue)."""
        rng, counts = self.rng, self.counts
        funcs, changes, affected = compiled.funcs, compiled.changes, compiled.affected
        limit = inf if max_steps is None else max_steps
        steps = 0
        if self.absorbed:
            self.t_done = inf
            return True
        a = [f(counts) for f in funcs]       # all propensities once; afterwards only those that can change
        while True:
            # step 2: sum of the propensities
            a0 = sum(a)
            # step 3: nothing can happen any more
            if a0 <= 0:
                self.absorbed = True
                self.t_done = inf
                return True
            # step 4: waiting time (kept in `pending` so a later, longer run uses the same draw)
            if self.pending is None:
                self.pending = -log(_uniform(rng)) / a0
            if self.t + self.pending > t_end:
                self.t_done = max(self.t_done, t_end)
                return True
            if steps >= limit:
                self.t_done = max(self.t_done, self.t)
                return False
            # step 5: choose the reaction
            target = _uniform(rng) * a0
            cumulative = 0.0
            chosen = None
            for j, aj in enumerate(a):
                cumulative += aj
                if cumulative >= target:
                    chosen = j
                    break
            if chosen is None:  # rounding: fall back to the last reaction that can fire
                chosen = max(j for j, aj in enumerate(a) if aj > 0)
            # step 6: apply, advance time, record
            for i, delta in changes[chosen]:
                counts[i] += delta
            for r in affected[chosen]:
                a[r] = funcs[r](counts)
            self.t += self.pending
            self.pending = None
            self._tbuf.append(self.t)
            self._rbuf.append(chosen)
            self._frozen = None
            self.n_events += 1
            steps += 1
            if len(self._tbuf) >= _FLUSH:
                self._flush()
            if self.n_events > self.max_events:
                raise SimulationError(
                    f"More than {self.max_events:,} reaction events in one run; "
                    "reduce the end time or the rates.")

    # ---- moving a run between workers (multithreading) ----
    def export_state(self):
        """Everything needed to continue this run elsewhere (not its stored events), JSON-friendly."""
        return {"counts": list(self.counts), "t": self.t, "t_done": self.t_done if self.t_done != inf else None,
                "pending": self.pending, "absorbed": self.absorbed, "n_events": self.n_events,
                "rng": self.rng.bit_generator.state}

    @classmethod
    def from_state(cls, state, max_events=MAX_EVENTS_PER_RUN):
        bg = np.random.PCG64()
        bg.state = state["rng"]
        run = cls(state["counts"], np.random.Generator(bg), max_events)
        run.t, run.pending, run.absorbed, run.n_events = state["t"], state["pending"], state["absorbed"], state["n_events"]
        run.t_done = inf if state["t_done"] is None else state["t_done"]
        return run

    def take_new_events(self):
        """(times, reaction_index) of the events recorded since this object was created or last asked."""
        t, r = self.events()
        self._tchunks, self._rchunks, self._frozen = [], [], None
        return t, r

    def apply_delta(self, state, times, rxn):
        """Adopt the state a worker reached and the events it produced while advancing this run."""
        self.counts = list(state["counts"])
        self.t, self.pending, self.absorbed, self.n_events = state["t"], state["pending"], state["absorbed"], state["n_events"]
        self.t_done = inf if state["t_done"] is None else state["t_done"]
        bg = np.random.PCG64()
        bg.state = state["rng"]
        self.rng = np.random.Generator(bg)
        if len(times):
            self._flush()
            self._tchunks.append(np.asarray(times, dtype=np.float64))
            self._rchunks.append(np.asarray(rxn, dtype=np.uint16))
            self._frozen = None

    def _flush(self):
        if self._tbuf:
            self._tchunks.append(np.array(self._tbuf, dtype=np.float64))
            self._rchunks.append(np.array(self._rbuf, dtype=np.uint16))
            self._tbuf, self._rbuf = [], []

    def events(self):
        """(times, reaction_index) vectors of every event so far (excluding t = 0)."""
        if self._frozen is None:
            self._flush()
            if self._tchunks:
                t, r = np.concatenate(self._tchunks), np.concatenate(self._rchunks)
            else:
                t, r = np.empty(0), np.empty(0, dtype=np.uint16)
            self._tchunks, self._rchunks = [t], [r]
            self._frozen = (t, r)
        return self._frozen


def counts_at(model, times, rxn, query_times):
    """Molecule counts at `query_times` (step function): initial counts plus the stoichiometry of the
    events that fired at or before each query time. Returns shape (len(query_times), n_species)."""
    nt = model.stoichiometry_matrix().T.astype(np.int64)            # (reactions, species)
    initial = np.array(model.initial_counts(), dtype=np.int64)
    cum = np.zeros((len(times) + 1, len(initial)), dtype=np.int64)
    if len(times):
        np.cumsum(nt[rxn], axis=0, out=cum[1:])
    k = np.searchsorted(times, query_times, side="right")
    return initial + cum[k]


def trajectory(model, times, rxn):
    """Full Trajectory (starting with the t = 0 row) from event vectors."""
    all_times = np.concatenate([[0.0], times])
    counts = counts_at(model, times, rxn, all_times)
    return Trajectory(list(model.species), all_times, counts)


def gillespie(model, t_end, rng, max_events=MAX_EVENTS_PER_RUN):
    """One complete run from t = 0 to t_end."""
    state = RunState(model.initial_counts(), rng, max_events)
    state.advance(model.compile(), t_end)
    times, rxn = state.events()
    return trajectory(model, times, rxn)
