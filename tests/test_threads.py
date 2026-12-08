"""Helper-thread work gives exactly the same runs as one thread, whatever the batching."""
import json
import random

import numpy as np

from app import batch
from app.examples import BIRTH_DEATH, ENZYME
from app.parser import parse_model
from app.session import Session

LV = """
J0: prey -> 2 prey; a;
J1: prey + pred -> 2 pred; b;
J2: pred -> ; c;
a = 1; b = 0.01; c = 1; prey = 100; pred = 50;
"""


def _session(text, n, t_end, seed=5):
    s = Session()
    s.prepare(parse_model(text), seed)
    s.request(n, t_end)
    return s


def _single_thread(text, n, t_end, seed=5):
    s = _session(text, n, t_end, seed)
    while not s.advance(0.5):
        pass
    return s


def _with_helpers(text, n, t_end, workers, seed=5, rnd=None, s=None):
    """Drive a session the way the page does: helpers take batches, the main worker also computes."""
    rnd = rnd or random.Random(1)
    s = s or _session(text, n, t_end, seed)
    batch.set_model(text)
    pending = []                                   # results waiting to be applied (the 'messages')
    guard = 0
    while not s.done():
        guard += 1
        assert guard < 100000
        for _ in range(workers):
            tasks = s.take_tasks(rnd.randint(1, 5))
            if tasks:
                meta, blob = batch.run_batch(json.dumps(tasks), t_end, rnd.choice([0.0, 0.001, 0.01, 0.05]))
                pending.append((json.loads(meta), blob))
        if rnd.random() < 0.7:
            s.advance(rnd.choice([0.0, 0.002, 0.01]))
        rnd.shuffle(pending)
        while pending and rnd.random() < 0.8:
            s.apply_results(*pending.pop())
    for item in pending:
        s.apply_results(*item)
    return s


def _same(a, b, n):
    for i in range(n):
        ta, ra = a.runs[i].events()
        tb, rb = b.runs[i].events()
        assert np.array_equal(ta, tb) and np.array_equal(ra, rb), f"run {i} differs"
        assert a.runs[i].counts == b.runs[i].counts


def test_helpers_match_single_thread():
    for text, n, t_end in ((BIRTH_DEATH, 12, 5.0), (ENZYME, 10, 20.0), (LV, 6, 3.0)):
        ref = _single_thread(text, n, t_end)
        for workers, rseed in ((1, 1), (3, 2), (7, 3)):
            got = _with_helpers(text, n, t_end, workers, rnd=random.Random(rseed))
            _same(ref, got, n)
            assert got.total_events == ref.total_events


def test_helpers_extend_time_and_runs():
    text = LV
    ref = _single_thread(text, 10, 4.0)
    got = _with_helpers(text, 4, 2.0, 3)
    got.request(10, 4.0)
    _with_helpers(text, 10, 4.0, 3, s=got, rnd=random.Random(9))
    _same(ref, got, 10)


def test_ensemble_view_identical():
    ref = _single_thread(LV, 8, 3.0)
    got = _with_helpers(LV, 8, 3.0, 3)
    a, b = ref.ensemble(8, 3.0, 0.5), got.ensemble(8, 3.0, 0.5)
    for sp in a.species:
        assert np.array_equal(a.runs[sp], b.runs[sp])


def test_nothing_in_flight_after_error():
    import pytest
    from app.errors import SimulationError
    s = _session(LV, 2, 3.0)
    batch.set_model(LV)
    tasks = s.take_tasks(2)
    meta = [{"i": t["i"], "error": "boom", "n": 0} for t in tasks]
    with pytest.raises(SimulationError):
        s.apply_results(meta, b"")
    assert not s.inflight
