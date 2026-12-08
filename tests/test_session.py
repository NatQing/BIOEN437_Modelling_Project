"""The checkpoint session: extending, truncating, regridding, pausing and stopping give exactly what a fresh run gives."""
import json

import numpy as np
import pytest

from app import service
from app.errors import SimulationError
from app.examples import SPEC_EXAMPLE
from app.gillespie import RunState, gillespie, make_run_rng, trajectory
from app.grid import make_grid, run_ensemble
from app.parser import parse_model
from app.session import Session

MODEL = parse_model(SPEC_EXAMPLE)
SEED = 99


def fresh(n, t_end, spacing, seed=SEED):
    s = Session()
    s.prepare(MODEL, seed)
    s.request(n, t_end)
    while not s.advance(1):
        pass
    return s, s.ensemble(n, t_end, spacing)


def same(a, b):
    assert a.n_runs == b.n_runs and np.array_equal(a.grid, b.grid)
    for sp in a.species:
        assert np.array_equal(a.runs[sp], b.runs[sp]), sp
        assert np.array_equal(a.mean[sp], b.mean[sp]) and np.array_equal(a.sd[sp], b.sd[sp])


def test_extending_the_end_time_equals_a_fresh_longer_run():
    s, _ = fresh(20, 5, 0.5)
    s.request(20, 15)
    while not s.advance(1):
        pass
    same(s.ensemble(20, 15, 0.5), fresh(20, 15, 0.5)[1])


def test_extending_in_many_small_steps_equals_one_run():
    s = Session(); s.prepare(MODEL, SEED)
    for t in (1, 2.5, 4, 10):                       # run, "pause", grow T, repeat
        s.request(8, t)
        while not s.advance(0.0005):                # tiny time budget: many separate slices
            pass
    same(s.ensemble(8, 10, 0.5), fresh(8, 10, 0.5)[1])


def test_adding_runs_equals_a_fresh_larger_ensemble():
    s, _ = fresh(10, 6, 0.5)
    first = [id(r) for r in s.runs]
    s.request(25, 6)
    while not s.advance(1):
        pass
    assert [id(r) for r in s.runs[:10]] == first         # the first 10 runs were reused, not redone
    same(s.ensemble(25, 6, 0.5), fresh(25, 6, 0.5)[1])


def test_shrinking_runs_and_end_time_needs_no_simulation():
    s, _ = fresh(30, 12, 0.5)
    events_before = s.total_events
    same(s.ensemble(12, 12, 0.5), fresh(12, 12, 0.5)[1])      # fewer runs: the first 12
    same(s.ensemble(30, 5, 0.5), fresh(30, 5, 0.5)[1])        # shorter end time: truncation
    assert s.total_events == events_before


def test_changing_grid_spacing_needs_no_simulation_and_can_be_finer_or_coarser():
    s, _ = fresh(15, 8, 1.0)
    for spacing in (0.25, 0.5, 2.0, 8.0):
        same(s.ensemble(15, 8, spacing), fresh(15, 8, spacing)[1])


def test_prepare_reuses_same_model_and_seed_but_not_otherwise():
    s, _ = fresh(5, 3, 1)
    assert s.prepare(MODEL, SEED) is True and s.prepare(MODEL, None) is True and len(s.runs) == 5
    assert s.prepare(MODEL, SEED + 1) is False and s.runs == [] and s.seed == SEED + 1
    s.request(2, 2)
    while not s.advance(1):
        pass
    other = parse_model("-> A; k\nA = 0; k = 1")
    assert s.prepare(other, None) is False and s.runs == []


def test_stopping_midway_keeps_complete_runs_and_resuming_finishes_identically():
    s = Session(); s.prepare(MODEL, SEED); s.request(40, 10)
    while s.progress()["runs_done"] < 7:
        s.advance(0.0005)                                  # "stop" here
    partial = s.ensemble(40, 10, 0.5)
    k = s.progress()["runs_done"]
    assert 7 <= k < 40 and partial.n_runs == k             # only completed runs are used
    same(partial, fresh(k, 10, 0.5)[1])                    # and they equal a fresh k-run ensemble
    while not s.advance(1):                                # "resume"
        pass
    same(s.ensemble(40, 10, 0.5), fresh(40, 10, 0.5)[1])


def test_single_run_stopped_midway_is_valid_up_to_where_it_got():
    s = Session(); s.prepare(MODEL, SEED); s.request(1, 1000)
    s.advance(0.002)                                       # far too short to finish
    traj, horizon = s.single(1000)
    assert 0 <= horizon < 1000 and traj.times[-1] <= horizon
    full = gillespie(MODEL, horizon, make_run_rng(SEED, 0))     # the same run, simulated straight to `horizon`
    assert np.array_equal(full.times, traj.times) and np.array_equal(full.counts, traj.counts)


def test_run_state_continuation_is_bit_identical_even_with_a_pending_draw():
    compiled = MODEL.compile()
    a = RunState(MODEL.initial_counts(), make_run_rng(1, 0))
    for t in np.linspace(0.37, 9, 25):                     # end times that land between events
        a.advance(compiled, t)
    b = RunState(MODEL.initial_counts(), make_run_rng(1, 0)); b.advance(compiled, 9)
    assert np.array_equal(a.events()[0], b.events()[0]) and np.array_equal(a.events()[1], b.events()[1])
    assert a.counts == b.counts


def test_absorbing_state_is_valid_for_any_end_time():
    m = parse_model("A -> B; k\nA = 3; B = 0; k = 5")
    s = Session(); s.prepare(m, 1); s.request(3, 2)
    while not s.advance(1):
        pass
    assert all(r.absorbed and r.t_done == float("inf") for r in s.runs)
    assert s.ensemble(3, 500, 100).mean["B"][-1] == 3      # a much later end time needs no simulation


def test_counts_rebuilt_from_event_vectors_match_conservation_laws():
    m = parse_model("E + S -> ES; a\nES -> E + S; b\nES -> E + P; c\nE=5;S=30;ES=0;P=0;a=0.05;b=0.1;c=0.2")
    t = gillespie(m, 40, make_run_rng(3, 0))
    E, S, ES, P = t.counts.T
    assert np.all(E + ES == 5) and np.all(S + ES + P == 30) and np.all(t.counts >= 0)


def test_event_budget_error_is_reported():
    import app.session as session_module
    old = session_module.MAX_CACHED_EVENTS
    session_module.MAX_CACHED_EVENTS = 50
    try:
        s = Session(); s.prepare(MODEL, 1); s.request(10, 50)
        with pytest.raises(SimulationError, match="stored"):
            while not s.advance(1):
                pass
    finally:
        session_module.MAX_CACHED_EVENTS = old


def test_run_ensemble_function_still_works_and_is_reproducible():
    a = run_ensemble(MODEL, 4, 1, 6, 5)
    b = run_ensemble(MODEL, 4, 1, 6, 5)
    c = run_ensemble(MODEL, 4, 1, 6, 6)
    same(a, b)
    assert not np.array_equal(a.runs["A"], c.runs["A"])


# ---- through the service layer (what the web page calls) ----
def start(kind="ensemble", n=12, t=6, seed="42", text=SPEC_EXAMPLE, dt=0.5):
    r = json.loads(service.start_job(kind, text, t, dt, n, seed))
    assert r["ok"], r
    while not json.loads(service.advance_job(0.5))["done"]:
        pass
    return r


def view(kind="ensemble", t=6, dt=0.5, n=12, overlay=False, species=("A", "B")):
    return json.loads(service.render(kind, t, dt, n, list(species), overlay))


def test_service_replot_without_resimulating():
    service.clear_session()
    start()
    events = service.SESSION.total_events
    base = view()
    assert base["ok"] and not base["needs_run"] and base["seed"] == 42
    for kwargs in ({"overlay": True}, {"dt": 1.0}, {"t": 3}, {"n": 5}, {"species": ("C",)}):
        r = view(**kwargs)
        assert r["ok"] and not r["needs_run"], kwargs
    assert service.SESSION.total_events == events


def test_service_reports_when_more_simulation_is_needed_and_extends_on_request():
    service.clear_session()
    start(n=6, t=4)
    more_runs = view(n=10, t=4)
    assert more_runs["ok"] and more_runs["needs_run"] and "6 of 10" in more_runs["info"]
    longer = view(n=6, t=9)
    assert not longer["ok"] and longer["needs_run"]
    r = json.loads(service.start_job("ensemble", SPEC_EXAMPLE, 9, 0.5, 10, ""))     # blank seed continues
    assert r["reused"] and r["seed"] == 42 and r["cached_runs"] == 0
    while not json.loads(service.advance_job(0.5))["done"]:
        pass
    assert not view(n=10, t=9)["needs_run"]


def test_service_new_seed_or_changed_model_starts_over():
    service.clear_session()
    start(seed="42")
    assert json.loads(service.start_job("ensemble", SPEC_EXAMPLE, 6, 0.5, 12, "43"))["reused"] is False
    assert service.SESSION.seed == 43 and service.SESSION.runs == []
    start(seed="43")
    assert json.loads(service.start_job("ensemble", SPEC_EXAMPLE + "\nk4 = 3", 6, 0.5, 12, ""))["reused"] is False


def test_service_single_run_is_run_zero_of_the_ensemble():
    service.clear_session()
    start("single", seed="7", t=5)
    once = view("single", t=5)
    start("ensemble", n=4, t=5, seed="7")
    again = view("single", t=5)
    assert once["csv"] == again["csv"]


def test_service_partial_render_after_stop():
    service.clear_session()
    json.loads(service.start_job("ensemble", SPEC_EXAMPLE, 30, 1, 500, "5"))
    for _ in range(3):
        json.loads(service.advance_job(0.002))
    r = view(t=30, dt=1, n=500)
    assert r["ok"] and r["partial"] and r["needs_run"] and " of 500 runs" in r["info"]


def test_service_run_once_and_ensemble_wrappers():
    service.clear_session()
    assert json.loads(service.run_once(SPEC_EXAMPLE, 5, "42", ["A"]))["ok"]
    assert json.loads(service.run_ensemble_json(SPEC_EXAMPLE, 5, 1, 5, "42", ["A"], False))["ok"]
