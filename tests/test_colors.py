import json

import numpy as np
import pytest

from app import service
from app.gillespie import gillespie, make_rng
from app.grid import run_ensemble
from app.parser import parse_model
from app.plotting import LEGEND_MAX, plot_ensemble, plot_single, species_colors


def chain(n):
    """A1 -> A2 -> ... -> An with n variables."""
    lines = [f"A{i} -> A{i + 1}; k" for i in range(1, n)]
    return "\n".join(lines) + "\nk = 1\n" + "; ".join(f"A{i} = {5 if i == 1 else 0}" for i in range(1, n + 1))


def test_colors_are_distinct_up_to_20_and_stable():
    names = [f"S{i}" for i in range(20)]
    c = species_colors(names)
    assert len(set(c.values())) == 20 and all(v.startswith("#") and len(v) == 7 for v in c.values())
    assert species_colors(names) == c
    assert len(set(species_colors([f"S{i}" for i in range(40)]).values())) == 40      # beyond tab20: spread hues


def test_plot_line_colors_match_the_colour_boxes_whatever_is_selected():
    m = parse_model("A -> B; k\nB -> C; k\nC -> ; k\nA=5;B=0;C=0;k=1")
    t = gillespie(m, 3, make_rng(1))
    expected = species_colors(m.species)
    import matplotlib.colors as mc
    for chosen in (["A", "B", "C"], ["C"], ["B", "C"]):
        fig = plot_single(t, chosen, 3)
        got = [mc.to_hex(l.get_color()) for l in fig.axes[0].get_lines()]
        assert got == [expected[s] for s in chosen]
    ens = run_ensemble(m, 3, 1, 5, 1)
    fig = plot_ensemble(ens, ["C", "A"], overlay=True)
    first_two = [mc.to_hex(l.get_color()) for l in fig.axes[0].get_lines() if l.get_alpha() is None]
    assert first_two == [expected["C"], expected["A"]]


@pytest.mark.parametrize("n,legend", [(LEGEND_MAX, True), (LEGEND_MAX + 1, False), (3, True)])
def test_legend_is_dropped_above_20_plotted_variables(n, legend):
    m = parse_model(chain(max(n, 2)))
    t = gillespie(m, 3, make_rng(1))
    assert (plot_single(t, m.species[:n], 3).axes[0].get_legend() is not None) == legend
    ens = run_ensemble(m, 3, 1, 3, 1)
    assert (plot_ensemble(ens, m.species[:n]).axes[0].get_legend() is not None) == legend


def test_legend_depends_on_plotted_not_total_variables():
    m = parse_model(chain(25))
    t = gillespie(m, 3, make_rng(1))
    assert plot_single(t, m.species[:5], 3).axes[0].get_legend() is not None
    assert plot_single(t, m.species, 3).axes[0].get_legend() is None


def test_service_sends_colours_for_the_page():
    r = json.loads(service.check_model("A -> B; k\nA=1;B=0;k=1"))
    assert r["colors"] == species_colors(["A", "B"])


def test_a_variables_colour_does_not_depend_on_how_many_variables_there_are():
    few = species_colors(["A", "B", "C"])
    many = species_colors([f"S{i}" for i in range(40)])
    assert [few[k] for k in "ABC"] == [many["S0"], many["S1"], many["S2"]]
    short = species_colors([f"S{i}" for i in range(12)])
    assert all(short[f"S{i}"] == many[f"S{i}"] for i in range(12))
    assert species_colors(["A", "B", "C", "D"])["C"] == few["C"]       # adding a variable later recolours nothing


def test_first_ten_are_the_standard_palette():
    import matplotlib.pyplot as plt, matplotlib.colors as mc
    names = [f"S{i}" for i in range(10)]
    assert list(species_colors(names).values()) == [mc.to_hex(plt.get_cmap("tab10")(i)[:3]) for i in range(10)]
