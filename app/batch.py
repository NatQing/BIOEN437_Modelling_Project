"""Work done by a helper thread (a Web Worker): advance a batch of runs handed over by the main worker.

A helper keeps no results. It receives each run's state, advances it for a limited time and hands back the
new state with the events it produced, so the result never depends on which thread did the work.
"""
import json
from time import perf_counter

import numpy as np

from .errors import SimulationError
from .gillespie import RunState
from .parser import parse_model

CHUNK_STEPS = 2000
_compiled = None
_key = None


def set_model(text, bare_rate="mass_action"):
    """Parse and compile the model (once per model)."""
    global _compiled, _key
    if _key != (text, bare_rate):
        _compiled = parse_model(text, bare_rate).compile()
        _key = (text, bare_rate)


def run_batch(tasks_json, t_end, seconds):
    """Advance the runs in `tasks_json` ([{i, state}]) towards t_end for about `seconds`.
    Returns (meta_json, blob): meta lists {i, state, n} (n = number of new events, or error); blob holds the
    event times (float64) of all runs one after another, then their reaction indices (uint16)."""
    deadline = perf_counter() + float(seconds)
    meta, times, rxns = [], [], []
    for task in json.loads(tasks_json):
        entry = {"i": task["i"]}
        try:
            run = RunState.from_state(task["state"])
            finished = False
            while not finished and perf_counter() < deadline:
                finished = run.advance(_compiled, t_end, CHUNK_STEPS)
            t, r = run.take_new_events()
            entry.update(state=run.export_state(), n=len(t))
            times.append(t)
            rxns.append(r)
        except SimulationError as e:
            entry.update(error=str(e), n=0)
        meta.append(entry)
        if perf_counter() >= deadline:
            # the remaining tasks are handed back untouched
            for rest in json.loads(tasks_json)[len(meta):]:
                meta.append({"i": rest["i"], "state": rest["state"], "n": 0})
            break
    t_all = np.concatenate(times) if times else np.empty(0)
    r_all = np.concatenate(rxns) if rxns else np.empty(0, dtype=np.uint16)
    return json.dumps(meta), t_all.tobytes() + r_all.astype(np.uint16).tobytes()
