import json
from pathlib import Path

import pytest

from app import validation

REF = Path(__file__).resolve().parent.parent / "reference" / "tellurium_reference.json"


def test_v1_steady_state_spread():
    r = validation.check_v1(seed=2024)
    assert r.passed, r.detail


def test_v2_against_tellurium_reference():
    if not REF.exists():
        pytest.skip("run reference/generate_reference.py first")
    r = validation.check_v2(json.loads(REF.read_text()), seed=7)
    assert r.passed, r.detail


def test_v3_seed():
    r = validation.check_v3(seed=123)
    assert r.passed, r.detail


def test_seeds_are_random_by_default_and_reported():
    a, b = validation.check_v3(), validation.check_v3()
    assert a.passed and b.passed and a.detail != b.detail            # different seeds are quoted
    assert "seed" in validation.check_v1(n_runs=50).detail


def test_v2_and_v3_have_figures():
    assert validation.check_v3(seed=1).figure is not None
    if REF.exists():
        assert validation.check_v2(json.loads(REF.read_text()), seed=1).figure is not None
