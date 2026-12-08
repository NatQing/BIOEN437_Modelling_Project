"""Every sample script parses, runs, exports, and (where it uses explicit rates) behaves like Tellurium."""
import json
from pathlib import Path

import pytest

from app.export import to_antimony
from app.gillespie import gillespie, make_rng
from app.parser import parse_model

EX = Path(__file__).resolve().parent.parent / "examples"
INDEX = json.loads((EX / "index.json").read_text())
# These use only explicit rate laws, so Tellurium reads them exactly as we do (a bare `; k` would differ).
EXPLICIT = {"michaelis_menten.ant", "michaelis_menten_function.ant", "toggle_switch.ant", "mm_pathway.ant"}


def test_index_points_at_existing_files():
    assert len(INDEX) >= 8
    for e in INDEX:
        assert (EX / e["file"]).exists(), e


@pytest.mark.parametrize("entry", INDEX, ids=[e["file"] for e in INDEX])
def test_example_runs_and_exports(entry):
    text = (EX / entry["file"]).read_text()
    m = parse_model(text)
    traj = gillespie(m, entry["T"], make_rng(5))
    assert (traj.counts >= 0).all()
    again = parse_model(to_antimony(m), bare_rate="antimony")
    counts = m.initial_counts()
    assert again.propensities(counts) == pytest.approx(m.propensities(counts))


@pytest.mark.parametrize("entry", INDEX, ids=[e["file"] for e in INDEX])
def test_export_matches_tellurium_rates(entry):
    te = pytest.importorskip("tellurium")
    m = parse_model((EX / entry["file"]).read_text())
    r = te.loada(to_antimony(m))
    theirs = dict(zip(r.getReactionIds(), r.getReactionRates()))
    ours = dict(zip([x.name for x in m.reactions], m.propensities(m.initial_counts())))
    for name, a in ours.items():
        if name.endswith("_rev"):
            continue
        net = a - ours.get(name + "_rev", 0.0)
        assert theirs[name] == pytest.approx(net), name


@pytest.mark.parametrize("file", sorted(EXPLICIT))
def test_pasted_antimony_matches_tellurium_directly(file):
    """Copy-and-paste: the original Antimony text (functions, rules, reversible arrows) in Tellurium
    gives the same rates as our parser reads from it."""
    te = pytest.importorskip("tellurium")
    text = (EX / file).read_text()
    m = parse_model(text, bare_rate="antimony")
    r = te.loada(text)
    theirs = dict(zip(r.getReactionIds(), r.getReactionRates()))
    ours = dict(zip([x.name for x in m.reactions], m.propensities(m.initial_counts())))
    for name, a in ours.items():
        if name.endswith("_rev"):
            continue
        assert theirs[name] == pytest.approx(a - ours.get(name + "_rev", 0.0)), name
