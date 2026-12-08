"""Michaelis-Menten rate laws as propensities."""
import numpy as np
import pytest

from app.gillespie import SimulationError, gillespie, make_rng
from app.grid import run_ensemble
from app.parser import parse_model

MM = "S -> P; Vmax*S/(Km + S)\nS = 1000; P = 0; Vmax = 20; Km = 100"


def test_propensity_is_the_rate_law():
    m = parse_model(MM)
    assert m.propensities([1000, 0]) == [pytest.approx(20 * 1000 / 1100)]
    assert m.propensities([0, 50]) == [0.0]          # no substrate, nothing happens
    assert m.reactions[0].rate_ast is not None


def test_saturation_and_half_rate_at_Km():
    m = parse_model(MM)
    assert m.propensities([100, 0]) == [pytest.approx(10.0)]        # S = Km -> Vmax/2
    assert m.propensities([10**7, 0])[0] == pytest.approx(20, rel=1e-3)


def test_ensemble_mean_follows_the_michaelis_menten_ode():
    m = parse_model(MM)
    ens = run_ensemble(m, 30, 5, 300, seed=11)
    # integrate dS/dt = -Vmax*S/(Km+S) with small RK4 steps
    S, t, dt = 1000.0, 0.0, 0.001
    f = lambda s: -20 * s / (100 + s)
    ode = {0.0: S}
    for step in range(int(30 / dt)):
        k1 = f(S); k2 = f(S + dt / 2 * k1); k3 = f(S + dt / 2 * k2); k4 = f(S + dt * k3)
        S += dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if (step + 1) % int(5 / dt) == 0:
            ode[round((step + 1) * dt, 6)] = S
    for j, tj in enumerate(ens.grid):
        se = ens.sd["S"][j] / np.sqrt(300) + 1e-9
        assert abs(ens.mean["S"][j] - ode[tj]) <= 4 * se + 0.5, (tj, ens.mean["S"][j], ode[tj])
    # mass is conserved
    assert np.all(ens.runs["S"] + ens.runs["P"] == 1000)


def test_substrate_is_used_up():
    m = parse_model("S -> P; Vmax*S/(Km+S)\nS=50;P=0;Vmax=20;Km=10")
    t = gillespie(m, 1000, make_rng(3))
    assert t.counts[-1].tolist() == [0, 50]


def test_hill_rate_law_and_enzyme_model_with_catalyst():
    m = parse_model("-> X; a*K^n/(K^n + R^n)\nX -> ; d*X\nspecies R\nR=10;X=0;a=5;K=10;n=2;d=1")
    assert m.propensities([0, 10])[0] == pytest.approx(5 * 100 / (100 + 100))  # species order X, R (R declared)
    cat = parse_model("S -> P; kcat*E*S/(Km+S)\nE=4;S=100;P=0;kcat=1;Km=100\nspecies E, S, P")
    assert cat.propensities([100, 0, 4])[0] == pytest.approx(2.0)


def test_impossible_rate_values_give_clear_errors():
    m = parse_model("A -> B; k*(A-5)\nA=3;B=0;k=1")          # negative propensity at A=3
    with pytest.raises(SimulationError, match="J1"):
        gillespie(m, 10, make_rng(1))
    z = parse_model("A -> B; k/A\nA=0;B=0;k=1")              # division by zero at A=0
    with pytest.raises(SimulationError, match="J1"):
        gillespie(z, 10, make_rng(1))
