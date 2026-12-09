import json

from app import service
from app.examples import SPEC_EXAMPLE


def test_large_n_is_refused_gracefully():
    r = json.loads(service.run_ensemble_json(SPEC_EXAMPLE, 10, 1, 10_001, "", [], False))
    assert not r["ok"] and "limit" in r["error"]


def test_missing_values_reported_not_raised():
    r = json.loads(service.run_ensemble_json("A -> B; k\nA = 1", 10, 1, 10, "", [], False))
    assert not r["ok"] and r["error"].startswith("Line 1: no value given")


def test_bad_options():
    assert not json.loads(service.run_once(SPEC_EXAMPLE, 0, "", []))["ok"]
    assert not json.loads(service.run_ensemble_json(SPEC_EXAMPLE, 10, 0, 10, "", [], False))["ok"]
    assert not json.loads(service.run_ensemble_json(SPEC_EXAMPLE, 10, 1, 2.5, "", [], False))["ok"]


def test_run_once_and_seed_reported():
    r = json.loads(service.run_once(SPEC_EXAMPLE, 5, "42", ["A"]))
    assert r["ok"] and r["seed"] == 42 and r["csv"].startswith("time,A,B")


def test_check_model_lists_reactions_and_species_for_the_ui():
    r = json.loads(service.check_model(SPEC_EXAMPLE))
    assert r["ok"] and r["boundary"] == ["X"]
    j3 = next(x for x in r["reactions"] if x["name"] == "J3")
    assert j3["text"] == "2 A → D" and j3["species"] == ["A", "D"]
    j4 = next(x for x in r["reactions"] if x["name"] == "J4")
    assert j4["text"] == "∅ → A"


def test_bare_rate_option_is_passed_through():
    text = "A -> B; k\nA = 100; B = 0; k = 0.001"
    ma = json.loads(service.run_once(text, 50, "1", ["A"], None, "mass_action"))
    ex = json.loads(service.run_once(text, 50, "1", ["A"], None, "antimony"))
    # mass action: ~100*0.001*50 = 5 events max-ish; exactly-k: rate 0.001, almost nothing happens
    assert ma["ok"] and ex["ok"]
    assert int(ma["info"].split()[0]) >= int(ex["info"].split()[0])


def test_plot_size_is_used():
    from PIL import Image
    import base64, io
    r = json.loads(service.run_once(SPEC_EXAMPLE, 5, "1", ["A"], [880, 440]))
    img = Image.open(io.BytesIO(base64.b64decode(r["png"])))
    assert abs(img.size[0] / img.size[1] - 2.0) < 0.15


def test_memory_stats_reports_stored_runs():
    service.clear_session()
    assert json.loads(service.memory_stats()) == {"stored_events": 0, "stored_bytes": 0}
    service.run_ensemble_json(SPEC_EXAMPLE, 5, 1, 20, "3", ["A"], False)
    m = json.loads(service.memory_stats())
    assert m["stored_events"] > 0 and m["stored_bytes"] == 10 * m["stored_events"]


def test_zoom_window_changes_the_plot_not_the_data():
    import json
    from app import service
    from app.examples import BIRTH_DEATH
    out = json.loads(service.run_ensemble_json(BIRTH_DEATH, 10, 0.5, 20, 3, ["X"], False))
    assert out["ok"]
    full = json.loads(service.render("ensemble", 10, 0.5, 20, ["X"], False))
    zoom = json.loads(service.render("ensemble", 10, 0.5, 20, ["X"], False, None, [2, 4]))
    assert zoom["ok"] and zoom["png"] != full["png"]
    assert zoom["csv"] == full["csv"]                       # the CSV always has the whole run
    whole = json.loads(service.render("ensemble", 10, 0.5, 20, ["X"], False, None, [0, 10]))
    assert whole["png"] == full["png"]                      # a window covering everything is no zoom
    assert json.loads(service.render("single", 10, 0.5, 1, ["X"], False, None, [1, 3]))["ok"]


def test_window_helper():
    from app.service import _window
    assert _window(None, 10) is None and _window([0, 10], 10) is None
    assert _window([2, 4], 10) == (2, 4) and _window([-1, 50], 10) is None and _window([5, 5], 10) is None


def test_hover_probe_and_geometry():
    import json
    from app import service
    from app.examples import BIRTH_DEATH
    service.run_ensemble_json(BIRTH_DEATH, 10, 0.5, 20, 3, ["A"], False)
    r = json.loads(service.render("ensemble", 10, 0.5, 20, ["A"], False, [900, 500], [2, 6]))
    g = r["geometry"]
    assert 0 <= g["left"] < g["right"] <= 1 and 0 <= g["top"] < g["bottom"] <= 1
    assert g["xlim"] == [2.0, 6.0]
    p = json.loads(service.probe(3.3))
    assert p["t"] == 3.5 and p["rows"][0]["name"] == "A" and p["rows"][0]["sd"] >= 0
    json.loads(service.render("single", 10, 0.5, 1, ["A"], False, [900, 500]))
    p = json.loads(service.probe(4.0))
    assert p["t"] == 4.0 and isinstance(p["rows"][0]["value"], int)
